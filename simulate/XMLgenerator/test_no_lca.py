"""Check the CLI and template for the stationary MRCA model."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import xml.etree.ElementTree as ET

from click.testing import CliRunner

from createXML import createXML
from methylationBetas2xml import main


class NoLCATest(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.prefix = Path(directory.name) / "analysis"

    def invoke(self, *args):
        return CliRunner().invoke(main, [
            "--input", str(Path(__file__).with_name("test.csv")),
            "--output", str(self.prefix), *args])

    def test_equilibrium_xml(self):
        for four in (False, True):
            for mle in (False, True):
                args = ["--noLCA"]
                if four:
                    args.extend(["--four-rates", "--nu", "0.04", "--zeta", "0.08"])
                if mle:
                    args.extend(["--mle", "--mle-steps", "2"])
                result = self.invoke(*args)
                self.assertEqual(result.exit_code, 0, result.output)
                xml = self.prefix.with_suffix(".xml").read_text()
                root = ET.fromstring(xml)
                for prohibited in ("cenancestor", "luca_", "heightRules", "frequencies",
                                   "randomWalkOperator", "oneOnXPrior"):
                    self.assertNotIn(prohibited.lower(), xml.lower())
                likelihood = root.find("flipflopTreeLikelihood")
                self.assertEqual(likelihood.get("divisionModel"), "identity")
                self.assertEqual(likelihood.find("strictClockBranchRates").get("idref"), "branchRates")
                self.assertEqual(root.find("mcmc/posterior/likelihood/flipflopTreeLikelihood")
                                 .get("idref"), likelihood.get("id"))
                self.assertIsNotNone(root.find(".//log/parameter[@idref='treeModel.rootHeight']"))
                self.assertEqual(root.find("flipflopModel/nu") is not None, four)
                self.assertEqual(root.find("flipflopModel/zeta") is not None, four)
                prior = root.find("mcmc/posterior/prior")
                priors = prior.findall("./*/parameter[@idref='constant.popSize']/..")
                self.assertEqual([p.tag for p in priors], ["logNormalPrior"])
                self.assertEqual(priors[0].attrib, dict(mean="100", stdev="2.148", meanInRealSpace="true"))
                self.assertEqual(prior.find("gammaPrior/parameter[@idref='alignment.stemCells']") is not None, mle)
                self.assertEqual(root.find("marginalLikelihoodEstimator") is not None, mle)
                if mle:
                    self.assertEqual(root.find("marginalLikelihoodEstimator").get("pathSteps"), "2")
                ids = [node.get("id") for node in root.iter() if "id" in node.attrib]
                self.assertEqual(len(ids), len(set(ids)))
                for node in root.iter():
                    if "idref" in node.attrib:
                        self.assertIn(node.get("idref"), ids)

    def test_age_changes_only_dates(self):
        docs = []
        for age in ([], ["--age", "45"]):
            result = self.invoke("--noLCA", *age)
            self.assertEqual(result.exit_code, 0, result.output)
            root = ET.parse(self.prefix.with_suffix(".xml")).getroot()
            for taxon in root.findall("taxa/taxon"):
                date = taxon.find("date")
                self.assertEqual(float(date.get("value")), 45 if age else 0)
                taxon.remove(date)
            docs.append(ET.tostring(root))
        self.assertEqual(*docs)

    def test_conflicting_options(self):
        self.assertIn("--age is required", self.invoke().output)
        self.assertIn("requires a fixed LCA", self.invoke("--noLCA", "--mrca-sampling").output)
        with self.assertRaises(ValueError):
            createXML()
        with self.assertRaises(ValueError):
            createXML(age=45, no_lca=True, mrca_sampling=True)
