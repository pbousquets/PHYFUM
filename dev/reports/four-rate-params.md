# PHYFUM four-rate model, XML generator, and converter

- **Date:** 2026-10-08
- **Updated:** 2026-11-25
- **Branch:** dev

## Project orientation

PHYFUM is the BEAST-based Java inference implementation. The model is in
src/dr/evomodel/substmodel/FlipFlopModel.java and its XML interface is in
src/dr/evomodelxml/substmodel/FlipFlopModelParser.java. Related code includes
the AFsequence data type, FlipFlopErrorModel observation model, frequency
models, and tests in src/test/dr/evomodel/flipflop/. The Ant build compiles
the application and tests; dr.app.beast.BeastMain is the entry point.
Application runs require -beagle_off.

simulate/ contains the Python simulator and XMLgenerator/createXML.py.
examples/release/flipflop/ contains inference configurations, including
sim1Absolute.xml. The separate flipflop repository was used only as reference.

## Changes

Compared flipflop's main and four-rate-params branches, specifically
flipflop/flipflop_model.pyx:generateRateMatrix. Implemented its changes in
PHYFUM's existing storeIntoAmat method. PHYFUM stores source states in rows;
the reference stores source states in columns, so the matrices are transposes.

For state (k,m), k counts cells with one methylated allele and m counts cells
with two methylated alleles. The modified transitions are:

```text
(k,m) -> (k-1,m+1): k * (m*lambda/(S-1) + nu)
(k,m) -> (k-1,m):   k * ((S-m-k)*lambda/(S-1) + zeta)
```

The diagonal is now:

```text
-(2*((k+m)*(S-m-k)+k*m)*lambda/(S-1)
  + k*zeta + 2*m*gamma + 2*(S-m-k)*mu + k*nu)
```

All other transition expressions retain their original rates.

The model supports independent nu and zeta variables and registers them for
parameter-change notifications and state storage/restoration. Its original
Java constructor remains available and delegates with nu=mu and zeta=gamma.

## XML behavior

lambda, mu, and gamma remain required. nu and zeta are individually optional:

```text
omitted nu   -> the same Variable object as mu
omitted zeta -> the same Variable object as gamma
```

These are shared references, not copied initial values. Consequently, MCMC
changes to mu or gamma automatically affect the corresponding omitted rate.
Explicit parameter idref sharing is also supported.

To use independent rates, add these children inside the existing flipflopModel:

```xml
<nu>
    <parameter id="flipflop.nu" value="0.1" lower="0.0"/>
</nu>
<zeta>
    <parameter id="flipflop.zeta" value="0.1" lower="0.0"/>
</zeta>
```

Add operators, priors, and log entries for these parameter IDs as appropriate
when estimating them. Supplying a parameter alone does not schedule proposals.

## Simulating with four rates

The Python simulator accepts `--nu` and `--zeta` independently. A hemimethylated cell gains its second methylated allele at rate `nu` and loses its methylated allele at rate `zeta`. Fully unmethylated and fully methylated cells enter the hemimethylated state at rates `2*mu` and `2*gamma`, respectively. The same four rates apply from origin to LCA, from LCA to MRCA, and along every crown branch.

```bash
python simulate/flipflopphylogenysimulate.py \
  --tree_file simulate/test/example.tree --origin_to_lca 3 \
  --mu 0.03 --gamma 0.07 --nu 0.04 --zeta 0.08 \
  --seed 42 --output four-rate-example
```

Omitting `nu` assigns the run’s `mu`. Omitting `zeta` assigns its `gamma`. These defaults use the values realized after `--rmu` and `--metbias`. A zero rate disables that methylation gain or loss in hemimethylated cells. The parameter JSON records all four rates. When either rate differs from its default, the automatically generated output name includes both values.

## Generating four-rate XML

From PHYFUM:

```bash
python3 simulate/XMLgenerator/methylationBetas2xml.py \
  --input samples.csv --age 45 --four-rates --output analysisFourRates
```

The four rates are mu, nu, gamma, and zeta. The cell-replacement rate lambda
remains independent. The generator uses the original tied rates by default.
In four-rate mode, nu defaults to mu's initial value and zeta to gamma's
initial value, with each defined as a separate parameter. Use --nu and --zeta
to override their initial values. These options require --four-rates. The
Python constructor accepts four_rates=True and optional nu and zeta values.

The generator templates nu on mu and zeta on gamma. Both have nonnegative
bounds, an independent scale operator with scaleFactor=0.9 and weight=0.5,
and a half-normal prior with mean=0.0 and stdev=0.05. Both join the existing
upDownOperator's rate group alongside mu, gamma and lambda, appear in the
parameter log, and receive the same priors in MLE configurations.

examples/release/flipflop/sim1AbsoluteFourRates.xml uses the same data and
chain length as sim1Absolute.xml, with independent rates and its own
sim1AbsoluteFourRates.ops/.log/.trees output names. The four-rate example
also includes the reflected MRCA-height move documented in
[reflected-root-height.md](reflected-root-height.md). In the XML generator that move is
enabled separately with --mrca-sampling.

## Converting an existing XML

simulate/XMLgenerator/convert_to_four_rates.py uses only the Python 3.6+
standard library. From PHYFUM:

```bash
python3 simulate/XMLgenerator/convert_to_four_rates.py analysis.xml
python3 simulate/XMLgenerator/convert_to_four_rates.py analysis.xml --suffix _four
python3 simulate/XMLgenerator/convert_to_four_rates.py analysis.xml chosen.xml --suffix _four
```

The first command creates analysis_4param.xml, the second analysis_four.xml,
and the third uses the exact output XML path chosen.xml. The suffix also
goes before the final extension in fileName and operatorAnalysis attributes.
Directories are preserved. This covers .ops, .log and .trees outputs, MLE
logs, and corresponding analysis readers. For example, results/run.MLE.log
becomes results/run.MLE_4param.log with the default suffix.

The converter copies each source rate's initial value, bounds, actual scale
operator and prior, including customized settings. It adds the new IDs to
joint upDownOperator groups and existing rate logs, including log columns.
It resolves source parameter idrefs, supports custom IDs, and assigns
distinct IDs to cloned operators and priors. It preserves sequence content
and XML comments inside the root. XML serialization can normalize quoting
and empty-tag spacing. Comment preservation uses TreeBuilder callbacks to
support Python versions before the insert_comments option added in 3.8.

The input should have one defined flipflopModel with the generator's scalar
rate parameter, scaleOperator and prior structure. The converter rejects
already expanded XML, missing priors or operators, ID collisions, and
nonpositive or nonfinite initial values for the scaled rates. It protects
the input and existing output files from overwrite. Suffixes must be nonempty
and cannot contain path separators.

## Validation

Used the installed JDK 18 to compile Java 8 source/target without changing
build.xml. Build command from PHYFUM:

```bash
JAVA_HOME=/Library/Java/JavaVirtualMachines/jdk-18.0.1.1.jdk/Contents/Home ant compile-all junit_flipflop
```

Compilation passed. The new TestFlipFlopFourRates suite passed all five tests:

- Hand-calculated asymmetric six-state matrix, including the explicit
  diagonal before makeValid; zero rate-row sums and stochastic transitions.
- Original constructor and tied-rate updates with normalization and
  supplied-frequency modes both enabled and disabled.
- Independent nu/zeta updates invalidate cached transition probabilities;
  stored model states restore parameters and transition probabilities.
- Strict XML parsing of all four omission/override combinations, followed
  by mu/gamma changes to check shared references and independent overrides.
- Explicit XML idref sharing without duplicate model variables.

The Ant target initially missed the empirical-frequency test because its
package declaration did not match the path-derived test name. Commit
7bf5b2098 corrected the package. All seven suites then passed (14 tests),
with zero failures or errors in the generated JUnit XML reports.

Generator tests cover default tied rates, independent rate declarations and
initial values, operators, priors, logs, CLI validation and reference
integrity. At the time of the four-rate generator change, the default output
was byte-for-byte identical to the previous version for the same inputs.
The converter's six tests cover customized settings, XML references and
unique IDs, alignment text and comments, output suffixes and MLE readers,
default and explicit CLI paths, invalid inputs and overwrite protection:

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -m unittest discover \
  -s simulate/XMLgenerator -p test_convert_to_four_rates.py -v
```

The compatibility tests ran with the installed Python. Python 3.6 and 3.7
were unavailable for direct runtime verification.

Three 150-step BeastMain smoke runs used -beagle_off -seed 12345: a generated
four-rate XML from test.csv with nu=0.04 and zeta=0.08, a shortened copy of
sim1AbsoluteFourRates.xml, and a converted copy of sim1Absolute.xml. All
reached state 150 with finite posterior, prior and likelihood. Their
operator reports included nu, zeta and the expanded joint rate/tree-time
operator. The converted run also confirmed independent rate log columns
and the _4param suffix on its .ops, .log and .trees outputs.

## SimulationStudy2 comparison

To check the four-rate implementation, we reran replicate 1 from each
condition in simulationStudy2, fitting the four-rate model to the data
simulated under the two-rate model. We compared the resulting accuracy
with the original two-rate fits on the same datasets using maxRR and wRF.

The two implementations generally agreed on both metrics, and their
accuracy scores were highly correlated across conditions. In three
conditions, the four-rate fits were substantially less accurate. Across
the comparison, the two-rate fits showed a consistent and statistically
significant accuracy advantage, with a very small overall difference.
These results describe the first replicate of each condition under
two-rate simulations.
