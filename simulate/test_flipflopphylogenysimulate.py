"""Regression checks for seeded methylation and bounded coalescent integration."""

from contextlib import redirect_stdout
from io import StringIO
import inspect
import json
import os
from pathlib import Path
import runpy
import tempfile
import unittest
from unittest.mock import patch
import warnings

os.environ.setdefault("MPLBACKEND", "Agg")

import numpy as np
from Bio import Phylo
from click.testing import CliRunner

import flipflopphylogenysimulate as simulator


HERE = Path(__file__).resolve().parent
NAMED_TREE = "((0:0.2,B:0.2)internal:0.3,C:0.5)named_root:0;"


def read_tree(newick=NAMED_TREE):
    return simulator.read_newick_tree(StringIO(newick))


def simulate_latent(seed=42, model="double", cells=3, **overrides):
    streams = simulator.random_streams(seed)
    arguments = dict(
        tree=read_tree(), S=cells, lam=0.2, mu=0.1, gamma=0.1,
        delta=0.05, eta=0.93, kappa=100, N=24, fissionmodel=model,
        fission_rate=10, rng=streams["methylation"],
        fission_rng=streams["fission"], observation_rng=streams["observation"],
    )
    arguments.update(overrides)
    return simulator.simulate_beta(**arguments)


class ReproducibilityTests(unittest.TestCase):
    def test_each_division_model_and_hidden_fission_reproduce(self):
        original_fission = simulator.fission_crypt
        for model in ("simple", "double", "hyper", "bud"):
            for cells in (3, 4):
                with self.subTest(model=model, cells=cells):
                    with patch.object(simulator, "fission_crypt", wraps=original_fission) as fissions:
                        first = simulate_latent(model=model, cells=cells)
                        if model != "simple":
                            # Five node calls plus at least one hidden event.
                            self.assertGreater(fissions.call_count, 5)
                    second = simulate_latent(model=model, cells=cells)
                    for left, right in zip(first.find_clades(), second.find_clades()):
                        np.testing.assert_array_equal(left.fcpgs, right.fcpgs)
                        if left is not first.root:
                            np.testing.assert_array_equal(left.betaNoisy, right.betaNoisy)

    def test_observation_settings_do_not_change_latent_states(self):
        first = simulate_latent()
        second = simulate_latent(kappa=20, delta=0.1)
        for left, right in zip(first.find_clades(), second.find_clades()):
            np.testing.assert_array_equal(left.fcpgs, right.fcpgs)
        self.assertFalse(np.array_equal(first.get_terminals()[0].betaNoisy, second.get_terminals()[0].betaNoisy))

    def test_streams_are_separate_and_zero_seed_is_reproducible(self):
        first = simulator.random_streams(0)
        second = simulator.random_streams(0)
        first["parameters"].random(100)
        first["tree"].random(100)
        first["observation"].random(100)
        np.testing.assert_array_equal(first["methylation"].random(20), second["methylation"].random(20))
        np.testing.assert_array_equal(first["fission"].random(20), second["fission"].random(20))


class FourRateTests(unittest.TestCase):
    def test_generators_match_phyfum_transition_rates(self):
        mu, gamma, nu, zeta = 0.1, 0.2, 0.4, 0.8
        founder = simulator.generate_rate_matrix(1, 3, mu, gamma, nu=nu, zeta=zeta)
        np.testing.assert_allclose(founder, [[-.2, .8, 0], [.2, -1.2, .4], [0, .4, -.4]])

        # With one U, one H and one M, each directed replacement contributes 3/2.
        states = simulator.generate_state_var(3)
        crypt = simulator.generate_rate_matrix(3, 3, mu, gamma, nu=nu, zeta=zeta)
        expected = np.zeros(len(states))
        for state, rate in {(2, 1): 1.7, (1, 2): 1.5, (0, 2): 1.9,
                            (0, 1): 2.3, (1, 0): 1.5, (2, 0): 1.9}.items():
            expected[states.index(state)] = rate
        expected[states.index((1, 1))] = -expected.sum()
        np.testing.assert_allclose(crypt[:, states.index((1, 1))], expected)
        np.testing.assert_allclose(crypt.sum(axis=0), 0, atol=1e-14)

    def test_independent_defaults_and_zero_overrides(self):
        for cells in (1, 4):
            for overrides, expected in [({}, (.1, .2)), ({"nu": 0}, (0, .2)),
                                        ({"zeta": 0}, (.1, 0))]:
                with self.subTest(cells=cells, overrides=overrides):
                    matrix = simulator.generate_rate_matrix(cells, 0, .1, .2, **overrides)
                    states = simulator.generate_state_var(cells)
                    hemi = states.index((cells, 0))
                    self.assertEqual(matrix[states.index((cells - 1, 1)), hemi], cells * expected[0])
                    self.assertEqual(matrix[states.index((cells - 1, 0)), hemi], cells * expected[1])

    def test_cli_applies_rates_from_origin_through_tips(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "input.tree"
            source.write_text("(A:1,B:2):40;")
            with patch.object(simulator, "simulate_beta", wraps=simulator.simulate_beta) as simulate:
                with self.assertWarnsRegex(UserWarning, "single-cell"):
                    result = CliRunner().invoke(simulator.main, [
                        "--tree_file", str(source), "--origin_to_lca", "39", "--nCells", "3",
                        "--nSites", "48", "--mu", "1", "--gamma", "2", "--nu", "0", "--zeta", "0",
                        "--fissionmodel", "bud", "--fission_rate", "2", "--seed", "42",
                        "--directory", directory, "--output", "trapped", "--no_tree",
                    ])
            self.assertEqual(result.exit_code, 0, result.output or repr(result.exception))
            metadata = json.loads((Path(directory) / "trapped/trappedParameters.json").read_text())
            self.assertEqual((metadata["nu"], metadata["zeta"]), (0, 0))
            # Both extremes reach H during the long founder phase. H is absorbing
            # in both phases, including after expansion and crypt divisions.
            for clade in simulate.call_args.args[0].find_clades():
                np.testing.assert_array_equal(clade.fcpgs[3], np.ones(48))

    def test_invalid_rates_fail_before_tree_generation(self):
        for flag in ("--nu", "--zeta"):
            for value in ("-1", "nan", "inf"):
                with self.subTest(flag=flag, value=value):
                    result = CliRunner().invoke(simulator.main, ["--random_tree", flag, value])
                    self.assertNotEqual(result.exit_code, 0)
                    self.assertIn(f"{flag[2:]} must be finite and nonnegative", result.output)


class FounderBranchTests(unittest.TestCase):
    def test_full_founder_stem_matches_independent_alleles(self):
        cells, sites, years = 4, 16000, 2
        mu, gamma = 0.15, 0.45
        with self.assertWarnsRegex(UserWarning, "single-cell"):
            tree = simulate_latent(tree=read_tree("(A:1,B:1):2;"), cells=cells,
                                   N=sites, origin_to_lca=years, mu=mu, gamma=gamma,
                                   model="simple")

        # Conditional on either origin state, the two alleles switch independently.
        # Their shared origin makes the endpoint a mixture of two binomials.
        equilibrium = mu / (mu + gamma)
        decay = np.exp(-(mu + gamma) * years)
        expected = np.zeros(3)
        for initial in (0, 1):
            p = equilibrium + (initial - equilibrium) * decay
            expected += 0.5 * np.array([(1 - p)**2, 2 * p * (1 - p), p**2])
        counts = tree.root.fcpgs.sum(axis=1)
        clonal_counts = counts[[0, cells, -1]]
        self.assertEqual(clonal_counts.sum(), sites)
        np.testing.assert_allclose(clonal_counts / sites, expected, atol=0.015, rtol=0)

    def test_only_crypt_segments_receive_fission(self):
        evolve = simulator.evolve_branch_with_fission
        with patch.object(simulator, "evolve_branch_with_fission", wraps=evolve) as branches:
            with self.assertWarnsRegex(UserWarning, "remaining 0.5 years"):
                tree = simulate_latent(tree=read_tree("(A:1,B:2):3.5;"), origin_to_lca=3,
                                       model="bud", fission_rate=4)
        self.assertEqual([call.args[2] for call in branches.call_args_list], [0.5, 1, 2])
        for call in branches.call_args_list:
            self.assertEqual(call.kwargs["fissionmodel"], "bud")
            self.assertEqual(call.kwargs["fission_rate"], 4)
        self.assertEqual(tree.root.branch_length, 3.5)

    def test_default_and_zero_are_identical_and_silent(self):
        def run(**kwargs):
            return simulate_latent(tree=read_tree("(A:1,B:1):2;"), **kwargs)

        with warnings.catch_warnings():
            warnings.simplefilter("error", UserWarning)
            default, zero = run(), run(origin_to_lca=0)
        for left, right in zip(default.find_clades(), zero.find_clades()):
            np.testing.assert_array_equal(left.fcpgs, right.fcpgs)
            if left is not default.root:
                np.testing.assert_array_equal(left.betaNoisy, right.betaNoisy)

    def test_invalid_founder_duration(self):
        for duration in (-1, np.nan, np.inf, 2.01):
            with self.subTest(duration=duration), self.assertRaisesRegex(ValueError, "origin_to_lca"):
                simulate_latent(tree=read_tree("(A:1,B:2):2;"), origin_to_lca=duration)


class TreeValidationTests(unittest.TestCase):
    def test_invalid_times_and_origin_to_mrca_bounds(self):
        for age in (0, -1, np.nan, np.inf):
            with self.subTest(age=age), self.assertRaisesRegex(ValueError, "time"):
                simulator.bounded_coalescent.validate_constraints(4, 10000, .3, age, "0,1")
        for bounds in ("-1,1", "2,1", "0,6", "5,5", "nan,1", "0,inf", "1", "1,2,3", "0,0"):
            with self.subTest(bounds=bounds), self.assertRaisesRegex(ValueError, "origin_to_mrca_bounds"):
                simulator.bounded_coalescent.validate_constraints(4, 10000, .3, 5, bounds)
        contract = simulator.bounded_coalescent.validate_constraints(4, 10000, .3, 5, "0,5")
        self.assertEqual(contract["crown_bounds_years"], [0, 5])

    def test_missing_stem_differs_from_zero_stem(self):
        simulator.validate_tree(read_tree())
        with self.assertRaisesRegex(ValueError, "stem"):
            simulator.validate_tree(read_tree("(A:1,B:1);"))

    def test_invalid_branch_lengths(self):
        for length in (-1, np.nan, np.inf, None):
            for root in (False, True):
                with self.subTest(length=length, root=root):
                    tree = read_tree()
                    (tree.root if root else tree.get_terminals()[0]).branch_length = length
                    with self.assertRaises(ValueError):
                        simulator.validate_tree(tree)

    def test_polytomies_unary_nodes_and_zero_crown(self):
        for newick in ("(A:1,B:1,C:1):0;", "((A:1):1,B:2):0;", "(A:0,B:0):1;"):
            with self.subTest(newick=newick), self.assertRaises(ValueError):
                simulator.validate_tree(read_tree(newick))

    def test_labels_zero_tip_and_stem_survive_simulation_and_newick(self):
        tree = simulate_latent()
        self.assertEqual(tree.root.name, "named_root")
        self.assertEqual({tip.name for tip in tree.get_terminals()}, {"0", "B", "C"})
        output = StringIO()
        Phylo.write(tree, output, "newick", format_branch_length="%.17g")
        restored = read_tree(output.getvalue())
        self.assertEqual(restored.root.name, "named_root")
        self.assertEqual(restored.root.branch_length, 0)
        self.assertEqual([(c.name, c.branch_length) for c in tree.find_clades()],
                         [(c.name, c.branch_length) for c in restored.find_clades()])
        self.assertTrue(all(hasattr(tip, "betaNoisy") for tip in tree.get_terminals()))

    def test_generated_tip_labels_do_not_collide_with_zero(self):
        tree = simulate_latent(tree=read_tree("(0:1,:1)root:0;"))
        self.assertEqual({tip.name for tip in tree.get_terminals()}, {"0", "1"})

    def test_numeric_internal_labels_are_preserved(self):
        tree = read_tree("((A:0.2,B:0.2)007:0.3,C:0.5)042:0;")
        tree = simulate_latent(tree=tree)
        self.assertEqual(tree.root.name, "042")
        self.assertEqual(tree.root.clades[0].name, "007")
        output = StringIO()
        Phylo.write(tree, output, "newick", format_branch_length="%.17g")
        restored = read_tree(output.getvalue())
        self.assertEqual(restored.root.name, "042")
        self.assertEqual(restored.root.clades[0].name, "007")


class CommandLineTests(unittest.TestCase):
    def test_imported_stem_is_split_and_recorded(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "input.tree"
            source.write_text("(A:1,B:2)root:10;")
            options = ["--tree_file", str(source), "--nSites", "12", "--seed", "0",
                       "--directory", directory, "--output", "split", "--no_tree"]
            runner = CliRunner()
            invalid = runner.invoke(simulator.main, [*options, "--origin_to_lca", "11"])
            self.assertNotEqual(invalid.exit_code, 0)
            self.assertIn("origin_to_lca", invalid.output)
            output = Path(directory) / "split"
            self.assertFalse(output.exists())
            with self.assertWarnsRegex(UserWarning, "first 3 years of the 10-year root branch"):
                result = runner.invoke(simulator.main, [*options, "--origin_to_lca", "3"])
            self.assertEqual(result.exit_code, 0, result.output or repr(result.exception))
            metadata = json.loads((output / "splitParameters.json").read_text())
            self.assertEqual((metadata["origin_to_lca"], metadata["lca_to_mrca_years"]), (3, 7))
            tree = simulator.read_newick_tree(output / "split.tree")
            self.assertEqual([(c.name, c.branch_length) for c in tree.find_clades()],
                             [("root", 10), ("A", 1), ("B", 2)])

    def test_random_parameters_tree_and_data_repeat_with_zero_seed(self):
        with tempfile.TemporaryDirectory() as directory:
            options = [
                "--random_tree", "--samples", "4", "--nSites", "12", "--nCells", "3",
                "--time", "2", "--origin_to_mrca_bounds", "0,1", "--fissionmodel", "hyper",
                "--fission_rate", "4", "--rlam", "0.1,0.3", "--rmu", "0.03,0.06",
                "--metbias", "0.8,1.2", "--rdelta", "0.04,0.06", "--reta", "0.9,0.95",
                "--rkappa", "50,100", "--directory", directory, "--output", "repeat", "--no_tree",
            ]
            runner = CliRunner()
            first = runner.invoke(simulator.main, ["--seed", "0", *options])
            self.assertEqual(first.exit_code, 0, first.output or repr(first.exception))
            output = Path(directory) / "repeat"
            extensions = (".tree", "Beta.csv", "Parameters.json")
            original = {ext: (output / f"repeat{ext}").read_bytes() for ext in extensions}
            second = runner.invoke(simulator.main, [*options, "--seed", "0"])
            self.assertEqual(second.exit_code, 0, second.output or repr(second.exception))
            self.assertEqual(original, {ext: (output / f"repeat{ext}").read_bytes() for ext in extensions})
            metadata = json.loads(original["Parameters.json"])
            self.assertEqual(metadata["seed"], 0)
            self.assertTrue(0.1 <= metadata["lam"] <= 0.3)
            self.assertEqual(metadata["gamma"], round(metadata["mu"] * metadata["metbias"], 5))
            self.assertEqual(metadata["nu"], metadata["mu"])
            self.assertEqual(metadata["zeta"], metadata["gamma"])

    def test_invalid_time_fails_before_output_creation(self):
        with tempfile.TemporaryDirectory() as directory:
            result = CliRunner().invoke(simulator.main, [
                "--random_tree", "--time", "5", "--origin_to_mrca_bounds", "4,6",
                "--directory", directory, "--output", "bad",
            ])
            self.assertNotEqual(result.exit_code, 0)
            self.assertIn("origin_to_mrca_bounds", result.output)
            self.assertFalse((Path(directory) / "bad").exists())

    def test_invalid_random_ranges(self):
        for bounds in ("2,1", "nan,1", "0,inf", "bad"):
            with self.subTest(bounds=bounds):
                result = CliRunner().invoke(simulator.main, ["--rlam", bounds])
                self.assertNotEqual(result.exit_code, 0)
                self.assertIn("Invalid value", result.output)


class BatchEntryPointTests(unittest.TestCase):
    def test_each_batch_reaches_a_small_real_simulation(self):
        class StopAfterFirstSimulation(Exception):
            pass

        original = simulator.simulate_fcpgs
        signature = inspect.signature(original)
        for script in ("final_combinations.py", "run_all_new_combinations.py", "run_all_combinations.py"):
            with self.subTest(script=script), tempfile.TemporaryDirectory() as directory:
                input_tree = Path(directory) / "input.tree"
                input_tree.write_text(NAMED_TREE)
                calls = []

                def run_small(*args, **kwargs):
                    bound = signature.bind(*args, **kwargs)
                    self.assertEqual(bound.arguments["fissionmodel"], "simple")
                    self.assertEqual(bound.arguments["fission_rate"], 0.0)
                    self.assertIsInstance(bound.arguments["samples"], int)
                    # Retain the caller's generated/imported tree path selection.
                    settings = dict(bound.arguments)
                    settings.update(N=12, S=3, samples=4, seed=42, time=2,
                                    root_limits=None, origin_to_mrca_bounds="0,1", directory=directory,
                                    tree_file=str(input_tree), no_tree=True, output="batch")
                    original(**settings)
                    calls.append(settings)
                    raise StopAfterFirstSimulation

                # Execute the real top-level loop, stopping after one tiny run.
                with patch.object(simulator, "simulate_fcpgs", side_effect=run_small):
                    with redirect_stdout(StringIO()), self.assertRaises(StopAfterFirstSimulation):
                        runpy.run_path(str(HERE / script), run_name="__main__")
                self.assertEqual(len(calls), 1)
                metadata = json.loads((Path(directory) / "batch/batchParameters.json").read_text())
                self.assertEqual(metadata["fissionmodel"], "simple")
                self.assertEqual(metadata["fission_rate"], 0.0)


if __name__ == "__main__":
    unittest.main()
