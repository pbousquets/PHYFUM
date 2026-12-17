#!/usr/bin/env python3
"""Convert generated neoplasm XML to the original fixed-LCA PHYFUM model.

The LCA height is the oldest alignment sample's age. The original frequency
model receives the clonal niche distribution implied by the input origin weights.
Requires Python 3.6 or later and uses only the standard library.
"""

import argparse
import math
from pathlib import Path
import xml.etree.ElementTree as ET

from add_mrca_sampling import CommentPreservingTreeBuilder, suffixed_name


FOUNDER_MODEL = "flipflopNeoplasmCenancestorFrequency"
ORIGINAL_FREQUENCY_MODEL = "flipflopCenancestorFrequency"


def index_ids(root):
    definitions = {}
    for element in root.iter():
        identifier = element.get("id")
        if identifier is not None:
            if identifier in definitions:
                raise ValueError(f"Duplicate XML ID: {identifier}")
            definitions[identifier] = element
    return definitions


def required_child(parent, path):
    matches = parent.findall(path)
    if len(matches) != 1:
        raise ValueError(f"Expected one {path} in <{parent.tag}>")
    return matches[0]


def resolve(element, definitions):
    reference = element.get("idref")
    if reference is None:
        return element
    if reference not in definitions:
        raise ValueError(f"Unresolved XML reference: {reference}")
    return definitions[reference]


def sample_ages(alignment, definitions):
    ages = []
    for sequence in alignment.findall("afsequence"):
        taxon = resolve(required_child(sequence, "taxon"), definitions)
        date = required_child(taxon, "date")
        try:
            age = float(date.get("value", "nan"))
        except ValueError:
            age = math.nan
        if (not math.isfinite(age) or age <= 0 or date.get("direction") != "forwards"
                or date.get("units") != "years" or "origin" in date.attrib):
            raise ValueError(f"Sample {taxon.get('id')!r} must have a finite positive forwards age in years")
        ages.append(age)
    if not ages:
        raise ValueError("The alignment must contain samples with ages")
    return ages


def clonal_niche_frequencies(origin, stem_cells):
    """Use the same U, H and M state indices as the zero-duration founder model."""
    if not stem_cells.is_integer() or stem_cells < 1:
        raise ValueError("stemCells must be a fixed positive integer")
    weights = [float(value) for value in origin.get("value", "").split()]
    if (len(weights) != 3 or any(not math.isfinite(weight) or weight < 0 for weight in weights)
            or not math.isclose(sum(weights), 1.0, rel_tol=0.0, abs_tol=1e-8)):
        raise ValueError("Expected three explicit origin frequencies (U, H, M) summing to one")
    cells = int(stem_cells)
    frequencies = [0.0] * ((cells + 1) * (cells + 2) // 2)
    frequencies[0], frequencies[cells], frequencies[-1] = weights
    return " ".join(str(value) for value in frequencies)


def remove_child(parent, child):
    """Keep the indentation from the line after the removed element."""
    position = list(parent).index(child)
    if position == 0:
        parent.text = child.tail
    else:
        parent[position - 1].tail = child.tail
    parent.remove(child)


def append_child(parent, child):
    if len(parent):
        child.tail = parent[-1].tail
        parent[-1].tail = parent.text
    parent.append(child)


def remove_timing_entries(container, timing_ids):
    for entry in list(container):
        references = {node.attrib["idref"] for node in entry.iter() if "idref" in node.attrib}
        if references & timing_ids:
            if references - timing_ids:
                raise ValueError(f"Cannot convert a {entry.tag} that mixes timing and other parameters")
            remove_child(container, entry)


def convert_tree(tree, suffix="_original"):
    """Convert a single generated neoplasm analysis in place."""
    if not suffix or "/" in suffix or "\\" in suffix:
        raise ValueError("--suffix must be nonempty and cannot contain path separators")
    root = tree.getroot()
    definitions = index_ids(root)
    timing = required_child(root, "neoplasmTiming[@id]")
    founder = required_child(root, FOUNDER_MODEL + "[@id]")
    likelihood = required_child(root, "cenancestorTreeLikelihood[@id]")
    founder_ref = required_child(likelihood, FOUNDER_MODEL)
    alignment_ref = required_child(founder, "afalignment")
    alignment = resolve(alignment_ref, definitions)
    tree_model = resolve(required_child(likelihood, "treeModel"), definitions)
    if (resolve(founder_ref, definitions) is not founder
            or resolve(required_child(founder, "neoplasmTiming"), definitions) is not timing
            or resolve(required_child(timing, "treeModel"), definitions) is not tree_model
            or resolve(required_child(likelihood, "afalignment"), definitions) is not alignment):
        raise ValueError("Expected a single shared alignment, tree and neoplasm timing configuration")
    if ("heightRules" in likelihood.attrib or likelihood.find("cenancestorHeight") is not None
            or likelihood.find("cenancestorBranch") is not None):
        raise ValueError("The neoplasm likelihood must obtain its heights from neoplasmTiming")

    ages = sample_ages(alignment, definitions)
    height = max(ages)
    youngest_age = min(ages)
    oldest_tip = height - youngest_age
    starting_tree = resolve(required_child(tree_model, "coalescentSimulator"), definitions)
    starting_root = float(starting_tree.get("height", "nan"))
    if not oldest_tip < starting_root < height:
        # The release example omits the initial height. Use the generator's midpoint.
        starting_root = height - youngest_age * 0.5
        if not oldest_tip < starting_root < height:
            raise ValueError("Sample ages must leave room for the starting root below the fixed LCA")
        starting_tree.set("height", str(starting_root))

    frequency_wrapper = required_child(founder, "frequencies")
    origin = required_child(frequency_wrapper, "parameter")
    if (origin.get("idref") is not None or "methylatedProportion" in founder.attrib
            or founder.find("methylatedProportion") is not None):
        raise ValueError("Expected the generator's inline origin-frequency vector")
    cells = resolve(required_child(alignment, "stemCells/parameter"), definitions)
    frequencies = clonal_niche_frequencies(origin, float(cells.get("value", "nan")))
    origin.attrib = {"id": "cenancestor.frequencies", "value": frequencies}
    for child in list(founder):
        if child is not alignment_ref and child is not frequency_wrapper:
            remove_child(founder, child)
    founder.tag = ORIGINAL_FREQUENCY_MODEL
    founder_ref.tag = ORIGINAL_FREQUENCY_MODEL

    # Reuse accessor IDs so existing height and stem log columns keep their names.
    accessors = root.findall("neoplasmTimingParameter[@id]")
    height_id = required_child(root, "neoplasmTimingParameter[@id][@quantity='height']").attrib["id"]
    branch_id = required_child(root, "neoplasmTimingParameter[@id][@quantity='branch']").attrib["id"]
    retained_ids = {height_id, branch_id}
    timing_ids = set(index_ids(timing)) | {accessor.attrib["id"] for accessor in accessors}

    schedule = required_child(root, "operators[@id]")
    prior = required_child(root, "mcmc/posterior/prior")
    remove_timing_entries(schedule, timing_ids)
    remove_timing_entries(prior, timing_ids)
    for log in root.iter("log"):
        remove_timing_entries(log, timing_ids - retained_ids)
    for child in [timing] + accessors:
        remove_child(root, child)

    for parent, prefixes in (
            (root, ("H is inferred once",)),
            (schedule, ("LCA allocation and joint", "Local LCA allocation",
                        "Disable unbounded window adaptation", "Ordinary tree moves keep q fixed")),
            (prior, ("Timing support and coordinate Jacobian", "Include the support/Jacobian ONCE"))):
        for child in list(parent):
            if child.tag is ET.Comment and child.text.lstrip().startswith(prefixes):
                remove_child(parent, child)

    likelihood.set("heightRules", "true")
    height_wrapper = ET.Element("cenancestorHeight")
    ET.SubElement(height_wrapper, "parameter", id=height_id, value=str(height))
    append_child(likelihood, height_wrapper)
    branch_wrapper = ET.Element("cenancestorBranch")
    ET.SubElement(branch_wrapper, "parameter", id=branch_id, value=str(height - starting_root),
                  lower="0.0", upper=str(height))
    append_child(likelihood, branch_wrapper)

    # The current regular generator puts a broad uniform prior on the derived stem.
    stem_prior = ET.Element("uniformPrior", lower="0.0", upper=str(height))
    ET.SubElement(stem_prior, "parameter", idref=branch_id)
    append_child(prior, stem_prior)

    definitions = index_ids(root)
    for element in root.iter():
        reference = element.get("idref")
        if element.tag == "neoplasmTimingParameter" and reference in retained_ids:
            element.tag = "parameter"
        if element.tag in (FOUNDER_MODEL, "neoplasmTiming", "neoplasmTimingParameter", "neoplasmTreeScale"):
            raise ValueError(f"Unexpected remaining neoplasm element: {element.tag}")
        resolve(element, definitions)
        # Rename generated analysis files together with their MLE readers.
        if element.tag in ("log", "logTree", "pathSamplingAnalysis", "steppingStoneSamplingAnalysis",
                           "harmonicMeanAnalysis") and element.get("fileName"):
            element.set("fileName", suffixed_name(element.get("fileName"), suffix))
        if element.tag == "mcmc" and element.get("operatorAnalysis"):
            element.set("operatorAnalysis", suffixed_name(element.get("operatorAnalysis"), suffix))
    return tree


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_xml", type=Path, help="Generated PHYFUM neoplasm XML")
    parser.add_argument("output_xml", type=Path, nargs="?",
                        help="Exact output XML path (default: input path with suffix)")
    parser.add_argument("--suffix", default="_original",
                        help="Suffix before the XML and analysis file extensions (default: _original)")
    args = parser.parse_args(argv)
    try:
        tree = ET.parse(str(args.input_xml), parser=ET.XMLParser(target=CommentPreservingTreeBuilder()))
        convert_tree(tree, args.suffix)
        output = args.output_xml or Path(suffixed_name(str(args.input_xml), args.suffix))
        if output.resolve() == args.input_xml.resolve():
            raise ValueError("Output XML must differ from the input XML")
        with output.open("xb") as stream:
            tree.write(stream, encoding="utf-8", xml_declaration=True)
        print(output)
    except (OSError, ValueError, ET.ParseError) as error:
        parser.exit(2, f"error: {error}\n")


if __name__ == "__main__":
    main()
