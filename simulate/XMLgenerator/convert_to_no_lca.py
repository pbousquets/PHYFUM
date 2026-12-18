#!/usr/bin/env python3
"""Convert a fixed-LCA PHYFUM XML to the stationary MRCA model (--noLCA).

Retain sampling dates, substitution rates and division model. Remove the origin
branch and its prior, and replace a 1/N population prior with the generator's
lognormal. All analysis filenames receive the same suffix as the default XML.
Uses only Python's standard library.
"""

import argparse
from pathlib import Path
import xml.etree.ElementTree as ET


class CommentPreservingTreeBuilder(ET.TreeBuilder):
    """Keep comments on Python versions predating TreeBuilder(insert_comments=...)."""

    def __init__(self):
        super().__init__()
        self.depth = 0

    def start(self, tag, attrs):
        self.depth += 1
        return super().start(tag, attrs)

    def end(self, tag):
        element = super().end(tag)
        self.depth -= 1
        return element

    def comment(self, text):
        # ElementTree serializes a single root, so retain comments inside it only.
        if self.depth:
            super().start(ET.Comment, {})
            super().data(text)
            super().end(ET.Comment)


def suffixed_name(name, suffix):
    """Insert the suffix before the final extension, preserving the directory."""
    path = Path(name)
    return str(path.with_name(path.stem + suffix + path.suffix))


def convert_tree(tree, suffix, log_frequencies=False):
    """Convert a parsed tree in place; reject unsupported or incomplete inputs."""
    if not suffix or "/" in suffix or "\\" in suffix:
        raise ValueError("--suffix must be nonempty and cannot contain path separators")
    root = tree.getroot()
    ids = {}
    for element in root.iter():
        identifier = element.get("id")
        if identifier:
            if identifier in ids:
                raise ValueError("Duplicate XML ID: " + identifier)
            ids[identifier] = element

    def definition(tag):
        matches = [e for e in root.iter(tag) if not e.get("idref")]
        if len(matches) != 1:
            raise ValueError("Expected exactly one defined " + tag)
        return matches[0]

    def resolve(node, *tags):
        if node is not None and node.get("idref"):
            node = ids.get(node.get("idref"))
        if node is None or node.tag not in tags:
            raise ValueError("Expected a definition or reference to " + " or ".join(tags))
        return node

    likelihood = definition("cenancestorTreeLikelihood")
    model = definition("flipflopModel")
    if model.find("frequencies") is not None:
        raise ValueError("Explicit flipflopModel frequencies are incompatible with --noLCA")
    clock = resolve(likelihood.find("strictClockCenancestorBranchRates"),
                    "strictClockCenancestorBranchRates")
    tree_model = resolve(likelihood.find("treeModel"), "treeModel")
    height = resolve(tree_model.find("rootHeight/parameter"), "parameter")
    population = resolve(definition("constantSize").find("populationSize/parameter"), "parameter")
    if not height.get("id") or not population.get("id"):
        raise ValueError("Expected identified root height and population size parameters")

    # Follow actual IDs, including parameters defined outside the likelihood.
    parents = {child: parent for parent in root.iter() for child in parent}
    origin_ids = set()

    def discard(node):
        origin_ids.update(e.get("id") for e in node.iter() if e.get("id"))
        parents[node].remove(node)

    frequency = likelihood.find("cenancestorFrequency")
    if frequency is None:
        frequency = likelihood.find("flipflopCenancestorFrequency")
    weights = resolve(frequency, "flipflopCenancestorFrequency",
                      "flipflopCenancestorFrequencyProportion")
    for parameter in weights.iter("parameter"):
        if parameter.get("idref"):
            discard(resolve(parameter, "parameter"))
    discard(weights)
    if frequency is not weights:
        discard(frequency)
    for tag in ("cenancestorHeight", "cenancestorBranch"):
        wrapper = likelihood.find(tag)
        if wrapper is None:
            raise ValueError("Missing " + tag)
        parameter = wrapper.find("parameter")
        target = resolve(parameter, "parameter")
        if target is not parameter:
            discard(target)
        discard(wrapper)

    likelihood.tag = "flipflopTreeLikelihood"
    likelihood.attrib.pop("heightRules", None)
    likelihood.attrib.setdefault("divisionModel", "identity")
    clock.tag = "strictClockBranchRates"

    # Remove only single-target origin terms. Mixed terms require manual review.
    population_priors = []
    for parent in list(root.iter()):
        if parent.tag not in ("prior", "operators", "log"):
            continue
        for entry in list(parent):
            refs = [e.get("idref") for e in entry.iter() if e.get("idref")]
            if origin_ids.intersection(refs):
                if not origin_ids.issuperset(refs):
                    raise ValueError("Mixed origin and retained references in " + entry.tag)
                parent.remove(entry)
            elif (entry.tag == "randomWalkOperator" and refs == [height.get("id")]
                  and entry.get("upper") is not None):
                # The reflected MRCA proposal used the fixed origin as its ceiling.
                parent.remove(entry)
            elif parent.tag == "prior" and population.get("id") in refs:
                population_priors.append(entry)

    if len(population_priors) != 1:
        raise ValueError("Expected one population size prior")
    prior = population_priors[0]
    if prior.tag == "oneOnXPrior" and len(prior.findall("parameter")) == 1:
        prior.tag = "logNormalPrior"
        prior.attrib.update(mean="100", stdev="2.148", meanInRealSpace="true")
    elif prior.tag != "logNormalPrior":
        raise ValueError("Expected a 1/N or lognormal population size prior")

    # Legacy XML uses aliases such as <parameter idref="treeModel"/>. Strict
    # BEAST parsing requires the reference tag to match the defining element.
    remaining = {e.get("id"): e.tag for e in root.iter() if e.get("id")}
    for element in list(root.iter()):
        ref = element.get("idref")
        if ref:
            if ref not in remaining:
                raise ValueError("Unresolved XML reference: " + ref)
            element.tag = remaining[ref]
        if element.tag is ET.Comment:
            comment = element.text.strip()
            if comment == "The cenancestor treelikelihood":
                element.text = " Tree likelihood at the MRCA "
            elif comment.startswith(("Cenancestor Prior on the ", "The cenancestor frequency",
                                     "Reflected root-height move between the oldest child and the fixed LCA")):
                parents[element].remove(element)

    if log_frequencies:
        logs = root.findall("mcmc/log[@fileName]")
        if len(logs) != 1 or not model.get("id"):
            raise ValueError("--log-frequencies requires one MCMC file log and an identified flipflopModel")
        log = logs[0]
        # A fixed-LCA input generated with the option already contains this statistic.
        if log.find("statistic[@name='equilibriumFrequencies']") is None:
            statistic = ET.SubElement(log, "statistic", name="equilibriumFrequencies")
            ET.SubElement(statistic, "flipflopModel", idref=model.get("id"))

    # fileName also occurs in MLE analysis readers: update those references together
    # with their log writers, so all stages continue to use the same suffixed files.
    for element in root.iter():
        for attribute in ("fileName", "operatorAnalysis"):
            name = element.get(attribute)
            if name:
                element.set(attribute, suffixed_name(name, suffix))
    return tree


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_xml", type=Path, help="Existing fixed-LCA PHYFUM XML")
    parser.add_argument("output_xml", nargs="?", type=Path,
                        help="Exact output XML path (default: input with suffix before extension)")
    parser.add_argument("--log-frequencies", action="store_true",
                        help="Log the equilibrium probability of each niche state in the main log")
    parser.add_argument("--suffix", default="_noLCA",
                        help="Suffix for XML and analysis output filenames (default: _noLCA)")
    args = parser.parse_args(argv)
    try:
        output = args.output_xml or Path(suffixed_name(str(args.input_xml), args.suffix))
        if output.resolve() == args.input_xml.resolve():
            raise ValueError("Output XML must differ from the input XML")
        # Preserve comments, including commented alternative model configurations.
        tree = ET.parse(args.input_xml, parser=ET.XMLParser(
            target=CommentPreservingTreeBuilder()))
        convert_tree(tree, args.suffix, args.log_frequencies)
        # Exclusive creation protects existing analyses and earlier conversion results.
        with output.open("xb") as stream:
            tree.write(stream, encoding="utf-8", xml_declaration=True)
        print(output)
    except (OSError, ValueError, ET.ParseError) as error:
        parser.exit(2, "error: %s\n" % error)


if __name__ == "__main__":
    main()
