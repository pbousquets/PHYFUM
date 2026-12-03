"""Neoplasm generator/CLI wiring, validation and compatibility checks."""

from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
import xml.etree.ElementTree as ET

from click.testing import CliRunner
from createXML import createXML
from methylationBetas2xml import main


class NeoplasmXMLTest(unittest.TestCase):
    def generate(self, mle=False, neoplasm=True, **kwargs):
        generator = createXML(age=0.1, neoplasm=neoplasm, **kwargs)
        generator.addSamples(SimpleNamespace(
            sample_names=["A", "B", "C"], samples=["0.1,0.5", "0.2,0.6", "0.3,0.7"]))
        generator.buildDoc("test", iterations=100, sampling=10, screenSampling=10,
                           mle=mle, mle_iterations=10, mle_sampling=1)
        return ET.fromstring(str(generator))

    def test_timing_priors_operators_and_rate_sharing(self):
        for coordinate in ("height", "branch", "fraction"):
            for four_rates in (False, True):
                with self.subTest(coordinate=coordinate, four_rates=four_rates):
                    root = self.generate(prior_coordinate=coordinate, four_rates=four_rates)
                    timing = root.find("neoplasmTiming")
                    self.assertEqual(timing.get("priorCoordinate"), coordinate)
                    self.assertEqual(timing.find("afalignment").get("idref"), "alignment")
                    self.assertEqual(float(root.find("coalescentSimulator").get("height")), 0.05)
                    founder = root.find("flipflopNeoplasmCenancestorFrequency")
                    self.assertEqual([float(v) for v in founder.find("frequencies/parameter").get("value").split()],
                                     [0.5, 0, 0.5])
                    for rate in ("mu", "gamma", "nu", "zeta"):
                        node = founder.find(rate + "/parameter")
                        if rate in ("nu", "zeta") and not four_rates:
                            self.assertIsNone(node)
                        else:
                            self.assertEqual(node.get("idref"), "flipflop." + rate)
                    likelihood = root.find("cenancestorTreeLikelihood")
                    self.assertIsNone(likelihood.get("heightRules"))
                    self.assertIsNone(likelihood.find("cenancestorHeight"))
                    self.assertIsNone(likelihood.find("cenancestorBranch"))
                    prior = root.find("mcmc/posterior/prior")
                    self.assertEqual(len(prior.findall("neoplasmTiming")), 1)
                    target = {"height": "luca_height", "branch": "luca_branch",
                              "fraction": "lca.fraction"}[coordinate]
                    uniform = prior.find("uniformPrior")
                    self.assertEqual(uniform[0].get("idref"), target)
                    self.assertEqual(float(uniform.get("upper")), 1 if coordinate == "fraction" else 0.1)
                    moves = root.find("operators")
                    local = moves.find("randomWalkOperator")
                    self.assertEqual(local.find("parameter").get("idref"), "lca.fraction")
                    self.assertEqual(local.get("autoOptimize"), "false")
                    self.assertIsNotNone(moves.find("uniformOperator/parameter[@idref='lca.fraction']"))
                    self.assertIsNotNone(moves.find("neoplasmTreeScale/neoplasmTiming"))
                    self.assertEqual(moves.findall(".//neoplasmTimingParameter"), [])
                    logs = root.find("mcmc/log[@id='filelog']")
                    for identifier in ("luca_height", "luca_branch", "founder.duration", "lca.fraction"):
                        self.assertTrue(any(n.get("idref") == identifier for n in logs))
                    # Strict BEAST parsing requires idrefs to use the defining tag.
                    definitions = {n.get("id"): n.tag for n in root.iter() if n.get("id")}
                    self.assertEqual(len(definitions), sum(n.get("id") is not None for n in root.iter()))
                    for node in root.iter():
                        if node.get("idref"):
                            self.assertEqual(node.tag, definitions[node.get("idref")])

    def test_shared_xml_conventions(self):
        for cells in (2, 3, 5):
            for four_rates in (False, True):
                regular = self.generate(neoplasm=False, stemCells=cells, four_rates=four_rates)
                neoplasm = self.generate(stemCells=cells, four_rates=four_rates)
                for root, model_name, expected in (
                        (regular, "flipflopCenancestorFrequency",
                         [0.5] + [0.0] * ((cells + 1) * (cells + 2) // 2 - 2) + [0.5]),
                        (neoplasm, "flipflopNeoplasmCenancestorFrequency", [0.5, 0, 0.5])):
                    model = root.find(model_name)
                    self.assertIsNone(model.get("methylatedProportion"))
                    actual = [float(v) for v in model.find("frequencies/parameter").get("value").split()]
                    self.assertEqual(actual, expected)
                    definitions = {n.get("id"): n.tag for n in root.iter() if n.get("id")}
                    for node in root.iter():
                        if node.get("idref"):
                            self.assertEqual(node.tag, definitions[node.get("idref")])
                # Shared model components and ordinary tree proposals use identical XML.
                for root in (regular, neoplasm):
                    for node in root.iter():
                        node.text = (node.text or "").strip()
                        node.tail = ""
                for path in ("treeModel", "flipflopModel", "siteModel", "AFsequenceErrorModel",
                             "coalescentLikelihood", "operators/subtreeSlide", "operators/narrowExchange",
                             "operators/wideExchange", "operators/wilsonBalding", "operators/upDownOperator"):
                    self.assertEqual(ET.tostring(regular.find(path)), ET.tostring(neoplasm.find(path)))

    def test_fraction_endpoints_and_origin_override(self):
        for q in (0, 1):
            root = self.generate(lca_fraction=q, origin_frequencies=(0.2, 0.3, 0.5))
            self.assertEqual(float(root.find("neoplasmTiming/lcaFraction/parameter").get("value")), q)
            frequencies = root.find("flipflopNeoplasmCenancestorFrequency/frequencies/parameter")
            self.assertEqual(frequencies.get("value"), "0.2 0.3 0.5")

    def test_mle_reuses_complete_prior(self):
        root = self.generate(mle=True, four_rates=True)
        self.assertEqual(root.find("marginalLikelihoodEstimator/pathLikelihood/destination/prior").get("idref"), "prior")
        self.assertEqual(len(root.findall("mcmc/posterior/prior/neoplasmTiming")), 1)
        for rate in ("nu", "zeta"):
            self.assertIsNotNone(root.find("mcmc/posterior/prior/halfNormalPrior/parameter[@idref='flipflop.%s']" % rate))

    def test_invalid_configuration(self):
        cases = [
            {"age": 0}, {"age": -1}, {"age": float("nan")}, {"age": float("inf")},
            {"lca_fraction": -0.1}, {"lca_fraction": 1.1}, {"lca_fraction": float("nan")},
            {"prior_coordinate": "invalid"}, {"mrca_sampling": True},
            {"origin_frequencies": (0.5, 0.5)}, {"origin_frequencies": (0, 0, 0)},
            {"origin_frequencies": (-0.1, 0.1, 1)}, {"origin_frequencies": (float("nan"), 0, 1)}
        ]
        for overrides in cases:
            with self.subTest(overrides=overrides), self.assertRaises(ValueError):
                createXML(**dict({"age": 45, "neoplasm": True}, **overrides))
        for option in ({"lca_fraction": 0.5}, {"prior_coordinate": "height"},
                       {"origin_frequencies": (0.5, 0, 0.5)}):
            with self.assertRaises(ValueError):
                createXML(age=45, **option)

    def test_cli_options_and_errors(self):
        sample = str(Path(__file__).with_name("test.csv"))
        runner = CliRunner()
        with TemporaryDirectory() as directory:
            output = str(Path(directory) / "neoplasm")
            args = ["--input", sample, "--age", "0.1", "--output", output, "--neoplasm",
                    "--four-rates", "--nu", "0.04", "--zeta", "0.08",
                    "--prior-coordinate", "fraction", "--lca-fraction", "0.3",
                    "--origin-frequencies", "0.2", "0.3", "0.5"]
            result = runner.invoke(main, args)
            self.assertEqual(result.exit_code, 0, result.output)
            root = ET.parse(output + ".xml").getroot()
            self.assertEqual(root.find("neoplasmTiming").get("priorCoordinate"), "fraction")
            self.assertEqual(root.find("neoplasmTiming/lcaFraction/parameter").get("value"), "0.3")
            self.assertEqual(root.find("flipflopModel/nu/parameter").get("value"), "0.04")
            self.assertEqual(root.find("flipflopModel/zeta/parameter").get("value"), "0.08")
            for options in (["--prior-coordinate", "height"],
                            ["--lca-fraction", "0.4"],
                            ["--origin-frequencies", "0.5", "0", "0.5"],
                            ["--neoplasm", "--mrca-sampling"],
                            ["--neoplasm", "--origin-frequencies", "0", "0", "0"]):
                invalid_output = str(Path(directory) / "invalid")
                result = runner.invoke(main, ["--input", sample, "--age", "45",
                                               "--output", invalid_output] + options)
                self.assertEqual(result.exit_code, 2, result.output)
                self.assertFalse(Path(invalid_output + ".xml").exists())


if __name__ == "__main__":
    unittest.main()
