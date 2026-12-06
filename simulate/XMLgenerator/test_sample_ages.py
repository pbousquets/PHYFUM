"""CLI regression tests for sample ages supplied in a CSV."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import xml.etree.ElementTree as ET

from click.testing import CliRunner
from methylationBetas2xml import main


class SampleAgesTest(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.workdir = Path(directory.name)
        self.betas = self.workdir / "betas.csv"
        self.betas.write_text("A,B\n0.1,0.7\n")
        self.ages = self.workdir / "ages.csv"
        self.xml = self.workdir / "test.xml"
        self.runner = CliRunner()

    def generate(self, *options):
        return self.runner.invoke(main, ["--input", str(self.betas), "--output",
                                         str(self.xml.with_suffix("")), *options])

    def test_ages_follow_beta_columns_in_both_models(self):
        self.betas.write_text('CpG,"sample,A",B\ncg1,0.1,0.7\n')
        self.ages.write_text('Age,Unused,SampleName\n900,extra,OUTSIDE\n,extra,UNUSED\n45.5,,B\n10,,"sample,A"\n',
                             encoding="utf-8-sig")
        for options in ([], ["--neoplasm"]):
            with self.subTest(options=options):
                result = self.generate("--stripRownames", "--ages-file", str(self.ages), *options)
                self.assertEqual(result.exit_code, 0, result.output)
                root = ET.parse(self.xml).getroot()
                taxa = [(taxon.get("id"), taxon.find("date").attrib) for taxon in root.findall("taxa/taxon")]
                self.assertEqual(taxa, [
                    ("sample,A", {"value": "10.0", "units": "years", "direction": "forwards"}),
                    ("B", {"value": "45.5", "units": "years", "direction": "forwards"}),
                ])
                self.assertEqual(float(root.find("coalescentSimulator").get("height")), 40.5)
                if not options:
                    self.assertEqual(root.find(".//cenancestorHeight/parameter").get("value"), "45.5")

    def test_headerless_csv_uses_first_two_columns(self):
        self.ages.write_text("B,38.5,ignored\nA,20,ignored\n")
        result = self.generate("--ages-file", str(self.ages))
        self.assertEqual(result.exit_code, 0, result.output)
        root = ET.parse(self.xml).getroot()
        self.assertEqual([date.get("value") for date in root.findall("taxa/taxon/date")], ["20.0", "38.5"])

    def test_invalid_age_metadata_produces_no_xml(self):
        for data, message in (
            ("SampleName,Age\nA,45\nC,30\n", "Missing ages for beta samples 'B'."),
            ("SampleName,Age\nA,45\nA,30\n", "Duplicate sample name 'A'"),
            ("SampleName,Age\nA,45\nB,NaN\n", "finite positive number of years"),
            ("SampleName,Age\nA,45\nB,\n", "finite positive number of years"),
            ("SampleName,Age\nA,-45\nB,30\n", "finite positive number of years"),
            ("Sample,Age\nA,45\nB,30\n", "exactly one SampleName column and one Age column"),
        ):
            with self.subTest(data=data):
                self.ages.write_text(data)
                result = self.generate("--ages-file", str(self.ages))
                self.assertEqual(result.exit_code, 2, result.output)
                self.assertIn(message, result.output)
                self.assertFalse(self.xml.exists())

    def test_rejects_duplicate_beta_column_names(self):
        self.betas.write_text("A,A\n0.1,0.7\n")
        self.ages.write_text("SampleName,Age\nA,45\nA.1,30\n")
        result = self.generate("--ages-file", str(self.ages))
        self.assertEqual(result.exit_code, 2, result.output)
        self.assertIn("Beta sample columns must have unique, nonempty names", result.output)
        self.assertFalse(self.xml.exists())

    def test_requires_exactly_one_age_source(self):
        self.ages.write_text("SampleName,Age\nA,45\n")
        for options in ([], ["--age", "45", "--ages-file", str(self.ages)]):
            result = self.generate(*options)
            self.assertEqual(result.exit_code, 2, result.output)
            self.assertIn("Specify exactly one of --age and --ages-file.", result.output)
