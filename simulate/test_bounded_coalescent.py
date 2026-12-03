"""Contract, failure, calibration, and integration checks for bounded trees."""

from io import StringIO
import json
from pathlib import Path
import tempfile
import unittest
import warnings

from Bio import Phylo
from click.testing import CliRunner
import numpy as np

import bounded_coalescent as backend
import flipflopphylogenysimulate as simulator


class ContractTests(unittest.TestCase):
    def test_founder_duration_and_origin_to_mrca_bounds_must_both_fit(self):
        for bounds, expected in ((None, [3, 5]), ("1,4", [3, 4]), ("3.5,4", [3.5, 4])):
            with self.subTest(bounds=bounds):
                contract = backend.validate_constraints(4, 10000, .3, 5, bounds, origin_to_lca=3)
                self.assertEqual(contract["origin_to_mrca_bounds_years"], expected)
                self.assertEqual(contract["crown_bounds_years"], [5 - expected[1], 5 - expected[0]])
        for duration in (-1, np.nan, np.inf, 4, 5):
            with self.subTest(duration=duration), self.assertRaisesRegex(ValueError, "origin_to_lca"):
                backend.validate_constraints(4, 10000, .3, 5, "1,4", origin_to_lca=duration)

    def test_default_and_explicit_origin_to_mrca_bounds(self):
        default = backend.validate_constraints(10, 10000, .3, 50)
        self.assertEqual(default["crown_bounds_years"], [0, 50])
        self.assertEqual(default["pairwise_time_scale_years"], 3000)
        explicit = backend.validate_constraints(10, 10000, .3, 50, "10,20")
        self.assertEqual(explicit["crown_bounds_years"], [30, 40])

    def test_invalid_calibration_and_tip_count(self):
        for n in (0, 1, 2.5, True):
            with self.subTest(n=n), self.assertRaisesRegex(ValueError, "samples"):
                backend.validate_constraints(n, 10000, .3, 5)
        for key in ("effective_size", "generation_time", "total_age"):
            for value in (0, -1, np.inf, np.nan):
                arguments = dict(samples=4, effective_size=10000, generation_time=.3, total_age=5)
                arguments[key] = value
                with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                    backend.validate_constraints(**arguments)
        with self.assertRaisesRegex(ValueError, "pairwise"):
            backend.validate_constraints(4, 1e308, 1e308, 5)

    def test_exact_stem_and_invalid_intervals_are_rejected(self):
        for bounds in ((0, 0), (1, 1)):
            with self.assertRaisesRegex(ValueError, "Exact stem"):
                backend.validate_constraints(4, 10000, .3, 5, bounds)
        for bounds in ((-1, 2), (2, 1), (0, 6), (0, np.inf), "1,2,3", "bad"):
            with self.subTest(bounds=bounds), self.assertRaises(ValueError):
                backend.validate_constraints(4, 10000, .3, 5, bounds)


class BackendTests(unittest.TestCase):
    def test_strong_conditioning_at_fifty_tips(self):
        tree, metadata = simulator.generate_random_tree(50, 10000, 5, 42,
                                                      generation_time=.3, origin_to_mrca_bounds="4.5,4.75")
        self.assertEqual(len(tree.get_terminals()), 50)
        self.assertTrue(.25 <= metadata["crown_height_years"] <= .5)
        self.assertTrue(4.5 <= tree.root.branch_length <= 4.75)
        np.testing.assert_allclose([tree.distance(tree.root,tip)+tree.root.branch_length
                                    for tip in tree.get_terminals()], 5, rtol=1e-12)
        self.assertEqual(metadata["backend_revision"], backend.REVISION)
        self.assertEqual(metadata["numerical_patch"], backend.NUMERICAL_PATCH)
        self.assertGreater(metadata["interval_probability"], 0)
        self.assertGreater(metadata["sampler_likelihood"], 0)

    def test_same_product_and_seed_give_identical_tree(self):
        first, a = backend.sample_tree(10, 10000, .3, 5, None, 42)
        second, b = backend.sample_tree(10, 3000, 1, 5, None, 42)
        self.assertEqual(first, second)
        self.assertEqual(a["crown_height_years"], b["crown_height_years"])
        self.assertEqual(a["pairwise_time_scale_years"], b["pairwise_time_scale_years"])
        self.assertNotEqual(a["effective_population_size"], b["effective_population_size"])

    def test_changing_population_or_generation_time_changes_times(self):
        _, first = backend.sample_tree(2, 1, 1, 5, None, 42)
        _, population = backend.sample_tree(2, 1000, 1, 5, None, 42)
        _, generation = backend.sample_tree(2, 1, 1000, 5, None, 42)
        self.assertNotAlmostEqual(first["crown_height_years"], population["crown_height_years"])
        self.assertEqual(population["crown_height_years"], generation["crown_height_years"])

    def test_attempt_budget_exhaustion_is_reported(self):
        with self.assertRaisesRegex(ValueError, "attempt budget exhausted after 1 proposals"):
            backend.sample_tree(2, 10000, .3, 1, "0,0.000000000001", 42, max_attempts=1)

    def test_missing_rscript_and_invalid_attempt_budget(self):
        with self.assertRaisesRegex(ValueError, "Rscript was not found"):
            backend.sample_tree(4, 10000, .3, 5, None, 42, rscript="/nonexistent/phyfum/Rscript")
        for attempts in (0, -1, 1.5):
            with self.subTest(attempts=attempts), self.assertRaisesRegex(ValueError, "positive integer"):
                backend.sample_tree(4, 10000, .3, 5, None, 42, max_attempts=attempts)

    def test_stem_and_precision_survive_newick(self):
        newick, metadata = backend.sample_tree(4, 10000, .3, 5, "1,2", 42)
        tree = simulator.read_newick_tree(StringIO(newick))
        output = StringIO()
        Phylo.write(tree, output, "newick", format_branch_length="%.17g")
        restored = simulator.read_newick_tree(StringIO(output.getvalue()))
        self.assertEqual(tree.root.branch_length, restored.root.branch_length)
        self.assertEqual(tree.root.branch_length, metadata["stem_duration_years"])
        self.assertEqual([(node.name,node.branch_length) for node in tree.find_clades()],
                         [(node.name,node.branch_length) for node in restored.find_clades()])


class CliTests(unittest.TestCase):
    def test_generated_stem_reserves_founder_time_within_fixed_total_age(self):
        with tempfile.TemporaryDirectory() as directory, warnings.catch_warnings():
            warnings.filterwarnings("error", message=r".*single-cell evolution", category=UserWarning)
            result = CliRunner().invoke(simulator.main, [
                "--random_tree", "--samples", "4", "--time", "10", "--origin_to_lca", "3.5",
                "--nSites", "12", "--seed", "0", "--directory", directory,
                "--output", "founder", "--no_tree",
            ])
            self.assertEqual(result.exit_code, 0, result.output or repr(result.exception))
            output = Path(directory) / "founder"
            metadata = json.loads((output / "founderParameters.json").read_text())
            tree = simulator.read_newick_tree(output / "founder.tree")
            self.assertEqual(metadata["coalescent"]["origin_to_mrca_bounds_years"], [3.5, 10])
            self.assertEqual(metadata["origin_to_lca"], 3.5)
            self.assertGreaterEqual(metadata["lca_to_mrca_years"], 0)
            self.assertAlmostEqual(tree.root.branch_length, 3.5 + metadata["lca_to_mrca_years"])
            for tip in tree.get_terminals():
                self.assertAlmostEqual(tree.root.branch_length + tree.distance(tree.root, tip), 10)

    def test_legacy_option_gives_explicit_migration_message(self):
        result = CliRunner().invoke(simulator.main, ["--random_tree", "--root_limits", "0,1"])
        self.assertNotEqual(result.exit_code, 0)
        self.assertIn("uniform stem draw", result.output)
        self.assertIn("--origin_to_mrca_bounds", result.output)

    def test_full_default_bounds_simulation_records_calibration(self):
        with tempfile.TemporaryDirectory() as directory:
            result = CliRunner().invoke(simulator.main, ["--random_tree", "--nSites", "12", "--nCells", "3",
                "--samples", "4", "--time", "5", "--seed", "0", "--directory", directory,
                "--output", "bounded", "--no_tree"])
            self.assertEqual(result.exit_code, 0, result.output or repr(result.exception))
            metadata = json.loads((Path(directory)/"bounded/boundedParameters.json").read_text())
            coalescent = metadata["coalescent"]
            self.assertEqual(coalescent["population_convention"], "haploid")
            self.assertEqual(coalescent["pairwise_time_scale_years"], 3000)
            self.assertEqual(coalescent["origin_to_mrca_bounds_years"], [0,5])
            self.assertEqual(coalescent["r_seed"], metadata["tree_seed"])
            self.assertEqual(coalescent["bounded_draw_proposals"], 1)
            self.assertEqual(coalescent["total_age_years"], 5)


if __name__ == "__main__":
    unittest.main()
