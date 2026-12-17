"""Regression tests for converting generated and release-example neoplasm XML."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
import xml.etree.ElementTree as ET

from convert_to_original_model import convert_tree
from createXML import createXML


SCRIPT = Path(__file__).with_name("convert_to_original_model.py")
EXAMPLE = Path(__file__).resolve().parents[2] / "examples/release/flipflop/sim1Neoplasm.xml"


class ConvertOriginalModelTest(unittest.TestCase):
    def test_generated_models(self):
        for coordinate in ("height", "branch", "fraction"):
            for four_rates in (False, True):
                with self.subTest(coordinate=coordinate, four_rates=four_rates):
                    generator = createXML(
                        age=45.5, stemCells=4, neoplasm=True, prior_coordinate=coordinate,
                        four_rates=four_rates, origin_frequencies=(0.2, 0.3, 0.5),
                        sample_ages={"A": 28, "B": 45.5, "C": 37})
                    generator.addSamples(SimpleNamespace(
                        sample_names=["A", "B", "C"], samples=["0.1,0.5", "0.2,0.6", "0.3,0.7"]))
                    generator.buildDoc("test", mle=True, mle_ps=True, mle_ss=True, hme=True,
                                       mle_iterations=10, mle_sampling=1)
                    root = ET.fromstring(str(generator))
                    # An older taxon outside the analyzed alignment must not set the height.
                    other = ET.SubElement(root, "taxon", id="unused")
                    ET.SubElement(other, "date", value="99", units="years", direction="forwards")
                    shared_paths = ("taxa", "afalignment", "flipflopModel", "AFsequenceErrorModel",
                                    "coalescentSimulator", "operators/upDownOperator")
                    shared_xml = [ET.tostring(root.find(path)) for path in shared_paths]

                    convert_tree(ET.ElementTree(root))

                    self.assertEqual([ET.tostring(root.find(path)) for path in shared_paths], shared_xml)
                    likelihood = root.find("cenancestorTreeLikelihood")
                    self.assertEqual(likelihood.get("heightRules"), "true")
                    self.assertEqual(likelihood.find("cenancestorHeight/parameter").get("value"), "45.5")
                    self.assertEqual(likelihood.find("cenancestorBranch/parameter").get("value"), "14.0")
                    prior = root.find("mcmc/posterior/prior")
                    stem_prior, = prior.findall("uniformPrior")
                    self.assertEqual(stem_prior.attrib, {"lower": "0.0", "upper": "45.5"})
                    self.assertEqual(stem_prior.find("parameter").get("idref"), "lca.branch")
                    self.assertEqual(prior.find("coalescentLikelihood").get("idref"), "coalescent")

                    frequency = root.find("flipflopCenancestorFrequency/frequencies/parameter")
                    weights = [float(value) for value in frequency.get("value").split()]
                    self.assertEqual(len(weights), 15)
                    self.assertEqual({i: value for i, value in enumerate(weights) if value},
                                     {0: 0.2, 4: 0.3, 14: 0.5})
                    definitions = {node.get("id"): node.tag for node in root.iter() if node.get("id")}
                    for node in root.iter():
                        self.assertNotIn("neoplasm", node.tag.lower())
                        if node.get("idref"):
                            self.assertEqual(node.tag, definitions[node.get("idref")])
                    log = root.find("mcmc/log[@fileName]")
                    self.assertEqual(log.get("fileName"), "test_original.log")
                    self.assertEqual([p.get("idref") for p in log if p.get("idref", "").startswith("lca.")],
                                     ["lca.height", "lca.branch"])
                    self.assertEqual(root.find("mcmc").get("operatorAnalysis"), "test_original.ops")
                    self.assertEqual(root.find("mcmc/logTree").get("fileName"), "test_original.trees")
                    mle_log = root.find("marginalLikelihoodEstimator/log").get("fileName")
                    self.assertEqual(mle_log, "test.MLE_original.log")
                    for tag in ("pathSamplingAnalysis", "steppingStoneSamplingAnalysis"):
                        self.assertEqual(root.find(tag).get("fileName"), mle_log)
                    self.assertEqual(root.find("harmonicMeanAnalysis").get("fileName"), log.get("fileName"))

    def test_release_example_cli(self):
        with TemporaryDirectory() as directory:
            source = Path(directory) / "neoplasm.xml"
            original = EXAMPLE.read_bytes()
            source.write_bytes(original)

            def run(*args):
                return subprocess.run([sys.executable, str(SCRIPT), str(source), *map(str, args)],
                                      stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)

            result = run()
            self.assertEqual(result.returncode, 0, result.stderr)
            output = source.with_name("neoplasm_original.xml")
            root = ET.parse(output).getroot()
            self.assertEqual(root.find("coalescentSimulator").get("height"), "22.5")
            fixed_height = root.find("cenancestorTreeLikelihood/cenancestorHeight/parameter")
            self.assertEqual(fixed_height.get("value"), "45.0")
            self.assertIn("Generate a random starting tree", output.read_text())
            converted = output.read_bytes()
            self.assertNotEqual(run().returncode, 0)
            self.assertEqual(output.read_bytes(), converted)
            self.assertNotEqual(run(source).returncode, 0)
            self.assertEqual(source.read_bytes(), original)
            chosen = Path(directory) / "chosen.xml"
            result = run(chosen, "--suffix", "_comparison")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(ET.parse(chosen).find("mcmc/log[@fileName]").get("fileName"),
                             "sim1Neoplasm_comparison.log")

    def test_invalid_sampling_dates(self):
        for attributes in ({"value": "nan"}, {"direction": "backwards"}, {"units": "days"}):
            with self.subTest(attributes=attributes):
                tree = ET.parse(EXAMPLE)
                tree.find("taxa/taxon/date").attrib.update(attributes)
                with self.assertRaisesRegex(ValueError, "Sample 'A'.*age in years"):
                    convert_tree(tree)


if __name__ == "__main__":
    unittest.main()
