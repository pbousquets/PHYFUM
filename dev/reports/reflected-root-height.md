# Reflected MRCA-height proposal for the fixed-LCA model

- **Date:** 2026-10-09
- **Updated:** 2026-11-30
- **Branch:** dev
- **Original base:** four-rate-params_AI at 7bf5b2098

## Implementation

The XML generator can add a reflected root-height random walk in both the
original tied-rate and four-independent-rate modes. The move is off by
default. Enable it with --mrca-sampling on methylationBetas2xml.py or
mrca_sampling=True in the createXML constructor.

```bash
python3 simulate/XMLgenerator/methylationBetas2xml.py --input samples.csv \
  --age 45 --mrca-sampling --output analysis
```

Added the same operator to examples/release/flipflop/sim1AbsoluteFourRates.xml.
The original sim1Absolute.xml is unchanged.

The implementation reuses BEAST's RandomWalkOperator and parser. Java
regression tests exercise that operator in the fixed-LCA PHYFUM setting.

## XML configuration (inside `<operators>`, example with fixed LCA height 45)

```xml
<randomWalkOperator windowSize="2.5" weight="3.0"
                    boundaryCondition="reflecting" upper="45.0"
                    autoOptimize="true">
    <parameter idref="treeModel.rootHeight"/>
</randomWalkOperator>
```

The generator uses the same age for this upper limit and luca_height. There
is deliberately no explicit lower attribute: TreeModel's root parameter
supplies the current maximum of its two child heights. TreeModel preserves
the root parameter's identity when a topology edit replaces the root node,
so both the target and its lower bound continue to refer to the current root.

Only the root height changes. With H the fixed LCA height, R the root height,
and L the oldest-child height, the proposal reflects R+U[-w,w] into [L,H].
Multiple boundary crossings are reflected, not clipped or resampled. The
interval is unchanged by this root-only move, so its log Hastings correction
is zero. The existing heightRules=true likelihood derives luca_branch=H-R.
Neither luca_branch nor luca_height receives an independent operator.

The initial window is 2.5 time units (years in generated XML), the weight is
3, and automatic tuning is enabled. These are initial settings, not an
empirically optimized recommendation. The original root scaler, tree/topology
operators, rate/tree up-down move, and every prior are retained unchanged.

## Scope and assumptions

This configuration is for a fixed LCA with a valid initial tree and a
nondegenerate interval L<H. It is not a solution for a moving LCA: a literal
upper limit would not follow a sampled cenancestor height. If the fixed age
is edited manually, update both luca_height and the operator's upper limit.
The XML generator keeps them synchronized automatically.

## Adding the move to an existing XML

simulate/XMLgenerator/add_mrca_sampling.py, added on 2026-11-09, adds the
reflected move to an existing fixed-LCA PHYFUM XML. It uses only the Python
standard library and APIs available in Python 3.6.8.

Run from PHYFUM:

```bash
python3 simulate/XMLgenerator/add_mrca_sampling.py analysis.xml
python3 simulate/XMLgenerator/add_mrca_sampling.py analysis.xml --suffix _trial
python3 simulate/XMLgenerator/add_mrca_sampling.py analysis.xml chosen.xml --suffix _trial
```

The first command creates analysis_MRCASampling.xml next to the input. The
suffix also goes before the final extension in fileName and operatorAnalysis
attributes (e.g. run.log becomes run_MRCASampling.log and run.MLE.log becomes
run.MLE_MRCASampling.log). Log writers and their MLE/HME analysis readers
receive matching filenames. Directory components and the interpretation of
relative paths are preserved. An explicit second positional path is used
exactly as given, with the suffix still applied to names inside the XML.

The script finds the likelihood's root parameter and reads its fixed
cenancestorHeight, including through an idref. It uses the settings shown
above and preserves the existing operators, rates, priors, data, and XML
comments inside the document. Comment preservation uses TreeBuilder
callbacks compatible with Python 3.6.8. XML formatting and quote style can
change during serialization.

The input must define one cenancestorTreeLikelihood with heightRules=true,
one operator schedule, a positive finite scalar LCA height, and an identified
root-height parameter. The script rejects a sampled LCA, an existing root
randomWalkOperator, and an empty suffix or one containing path separators.
It creates the output exclusively to protect the input and existing files.

## Other tree proposals

The move does not add a global root bound to other operators; their existing
stem prior still rejects roots older than the fixed LCA.

## Simulation study

In the user's simulation study, adding the reflected move did not change
the observed accuracy of luca_branch estimates or overall accuracy. The
effective sample size (ESS) of luca_branch improved with the new operator.
The study found no statistically significant association between the ESS
improvement and luca_branch length. The results therefore leave open whether
the gain came from the reflected proposal itself or from proposing more
updates to the MRCA height, which determines luca_branch. A comparison with
matched total weight for root-height proposals would help distinguish these
explanations.

## Regression coverage

src/test/dr/evomodel/flipflop/TestReflectedRootHeightOperator.java:

- Strict XML parsing of the reused operator and root parameter reference.
- Reflection at both ends, including endpoint starts and many crossings;
  compared against an independent triangular-wave expression.
- Zero log Hastings correction and valid tree/root bounds.
- Live lower bounds after child-height changes.
- Root replacement by a valid topology rotation: the operator continues
  moving the new root and leaves the former root's height unchanged.
- A narrow positive interval with dated tips; tip heights remain fixed.
- Real CenancestorTreeLikelihood integration: immediate derived-stem
  updates, fixed LCA, finite likelihoods, agreement with full recomputation,
  and state restoration/acceptance.

simulate/XMLgenerator/test_reflected_root.py:

- Correct upper limit across several ages and both rate modes.
- Dynamic lower bound is not overridden.
- Window, weight, reflection, automatic tuning, and parameter reference.
- Preservation of existing operators and absence of LCA/stem operators.
- Equivalent wiring in the four-rate example.

Updated the existing example-equivalence test to allow precisely the new
root move in addition to the previously documented four-rate differences.

## Validation

Used a fresh temporary build to exclude stale classes from neoplasm_AI:

```bash
JAVA_HOME=/Library/Java/JavaVirtualMachines/jdk-18.0.1.1.jdk/Contents/Home ant \
  -Dbuild=/private/tmp/phyfum-reflected-root.cqoWx3/build compile-all junit_flipflop
```

All 18 Java tests across eight suites passed (including four new tests).
Checked the JUnit XML reports, not just Ant's build-success message.

```bash
/private/tmp/phyfum-xml-check.tyuVOj/venv/bin/python -m unittest discover \
  -s simulate/XMLgenerator -p 'test_*.py' -v
```

All six Python tests passed.

Completed three 500-step BeastMain runs with -beagle_off -seed 12345:

- CLI-generated tied-rate XML using test.csv.
- CLI-generated four-rate XML using test.csv, nu=0.04, zeta=0.08.
- A temporary shortened copy of sim1AbsoluteFourRates.xml.

All reached state 500 with finite posterior/prior/likelihood values. Each
operator report records proposals and accepted moves for the reflected root
operator. These are execution checks only, not performance comparisons.
The committed example retains its original chain length and log intervals.

Temporary builds, XMLs, and smoke-run outputs:

```text
/private/tmp/phyfum-reflected-root.cqoWx3/
```

## Converter validation

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -m unittest discover \
  -s simulate/XMLgenerator -p test_add_mrca_sampling.py -v
```

All five converter tests passed. They cover both rate-model examples,
preservation of models, priors and existing operators, custom IDs, referenced
LCA parameters, suffixes and analysis readers, CLI defaults and explicit
paths, comments, overwrite protection, duplicate moves and invalid inputs.
The six existing convert_to_four_rates.py tests also passed.

The script passed a Python 3.6 grammar check using ast.parse with
feature_version=(3,6). Tests ran under the installed Python 3 interpreter.
Python 3.6.8 was unavailable for a runtime test.

A converted copy of the earlier sim1AbsoluteFourRates.xml, before that
example included the reflected move, completed a 100-step BeastMain run with
-beagle_off -seed 12345 and finite scores. The operator report confirmed that
the reflected move was proposed and accepted. That run used the existing
compiled build and a temporary XML with a shorter chain length. Temporary
files were placed under /private/tmp/phyfum-add-mrca.2iLL0c/.
