"""Regression tests for conversion of existing fixed-origin analyses."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
import xml.etree.ElementTree as ET

from click.testing import CliRunner

from convert_to_no_lca import convert_tree
from methylationBetas2xml import main


SCRIPT = Path(__file__).with_name("convert_to_no_lca.py")
EXAMPLES = SCRIPT.resolve().parents[2] / "examples/release/flipflop"


def structure(node):
    """Ignore formatting and attribute order, but compare all values and children."""
    return node.tag, node.attrib, (node.text or "").strip(), [structure(c) for c in node]


class ConvertNoLCATest(unittest.TestCase):
    def test_matches_native_generator(self):
        with TemporaryDirectory() as directory:
            for options in ([], ["--four-rates", "--nu", "0.04", "--zeta", "0.08",
                                 "--mle", "--mle-steps", "2", "--mle-ps", "--mle-ss", "--hme"]):
                docs = []
                for prefix, mode in (("run", "--mrca-sampling"), ("run_noLCA", "--noLCA")):
                    path = Path(directory) / prefix
                    result = CliRunner().invoke(main, [
                        "--input", str(SCRIPT.with_name("test.csv")), "--age", "45",
                        "--output", str(path), mode, *options])
                    self.assertEqual(result.exit_code, 0, result.output)
                    docs.append(ET.parse(path.with_suffix(".xml")))
                convert_tree(docs[0], "_noLCA")
                # Like convert_to_four_rates, suffix the last stem, including .MLE.
                for node in docs[1].iter():
                    if node.get("fileName", "").endswith("_noLCA.MLE.log"):
                        node.set("fileName", node.get("fileName").replace("_noLCA.MLE.log", ".MLE_noLCA.log"))
                self.assertEqual(*[structure(doc.getroot()) for doc in docs])

    def test_frequency_logging(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "run"
            for flags in (["--noLCA"], ["--age", "45"]):
                result = CliRunner().invoke(main, [
                    "--input", str(SCRIPT.with_name("test.csv")), "--output", str(path),
                    "--log-frequencies", "--mle", *flags])
                self.assertEqual(result.exit_code, 0, result.output)
                tree = ET.parse(path.with_suffix(".xml"))
                if "--age" in flags:
                    convert_tree(tree, "_alt", log_frequencies=True)
                stats = tree.findall(".//statistic[@name='equilibriumFrequencies']")
                self.assertEqual(len(stats), 1)
                self.assertIn(stats[0], tree.find("mcmc/log[@fileName]"))
                self.assertEqual(stats[0].find("flipflopModel").get("idref"),
                                 tree.find("flipflopModel").get("id"))

    def test_external_origin_and_custom_ids(self):
        tree = ET.parse(EXAMPLES / "sim1AbsoluteTrueSplitFission.xml")
        root = tree.getroot()
        stem = root.find("cenancestorTreeLikelihood/cenancestorBranch")
        parameter = stem.find("parameter")
        stem.remove(parameter)
        root.insert(0, parameter)
        ET.SubElement(stem, "parameter", idref=parameter.get("id"))
        for node in root.iter():
            for attr in ("id", "idref"):
                if node.get(attr) in ("luca_branch", "constant.popSize", "treeLikelihood", "flipflopSubstitutionModel"):
                    node.set(attr, "custom." + node.get(attr))
        convert_tree(tree, "_alt", log_frequencies=True)
        self.assertEqual(root.find("mcmc/log/statistic/flipflopModel").get("idref"),
                         "custom.flipflopSubstitutionModel")
        self.assertEqual(root.find("flipflopTreeLikelihood").get("divisionModel"), "split")
        self.assertEqual(root.find("treeModel/newick").get("idref"), "startingTree")
        self.assertIsNotNone(root.find(".//logNormalPrior/parameter[@idref='custom.constant.popSize']"))
        self.assertNotIn("custom.luca_branch", ET.tostring(root, encoding="unicode"))

    def test_rejects_unsafe_inputs(self):
        for problem in ("frequencies", "mixed", "dangling", "already converted"):
            tree = ET.parse(EXAMPLES / "sim1Absolute.xml")
            root = tree.getroot()
            if problem == "frequencies":
                ET.SubElement(root.find("flipflopModel"), "frequencies")
            elif problem == "mixed":
                ET.SubElement(root.find("operators/upDownOperator/up"), "parameter", idref="luca_height")
            elif problem == "dangling":
                ET.SubElement(root, "parameter", idref="luca_branch")
            else:
                convert_tree(tree, "_alt")
            with self.subTest(problem=problem), self.assertRaises(ValueError):
                convert_tree(tree, "_alt")

    def test_cli_outputs(self):
        with TemporaryDirectory() as directory:
            source = Path(directory) / "input.xml"
            original = (EXAMPLES / "sim1AbsoluteNoCoalCenancestorMethylation.xml").read_bytes()
            source.write_bytes(original)
            command = [sys.executable, str(SCRIPT), str(source)]
            subprocess.run(command, check=True, stdout=subprocess.PIPE)
            output = source.with_name("input_noLCA.xml")
            result = output.read_bytes()
            self.assertNotIn(b"equilibriumFrequencies", result)
            self.assertIn(b"<!--", result)
            self.assertNotIn(b"cenancestor.methylatedProportion", result)
            self.assertIn(b"_noLCA.log", result)
            for args in ([], [str(source)], ["--suffix", "../unsafe"]):
                self.assertEqual(subprocess.run(command + args, stderr=subprocess.PIPE).returncode, 2)
            self.assertEqual(source.read_bytes(), original)
            self.assertEqual(output.read_bytes(), result)
            custom = source.with_name("custom.xml")
            subprocess.run(command + [str(custom), "--suffix", "_alt", "--log-frequencies"], check=True, stdout=subprocess.PIPE)
            self.assertIn(b"_alt.log", custom.read_bytes())
            self.assertIn(b"equilibriumFrequencies", custom.read_bytes())
