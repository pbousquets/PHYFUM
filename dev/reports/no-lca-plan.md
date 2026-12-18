# PHYFUM implementation and test plan for `--noLCA`

**Decision.** Use the regular BEAST `TreeLikelihood` with an overloaded constructor that accepts a `LikelihoodCore`. A new `FlipFlopTreeLikelihoodParser` will select the crypt-division rule and return a `TreeLikelihood`. The XML element `<flipflopTreeLikelihood>` will identify this mode. Existing fixed-LCA analyses will continue to use `<cenancestorTreeLikelihood>`.

Implemented from the plan for `789859657`. The [validation results](#implementation-results) distinguish tests of the new parser from the preliminary comparisons with existing BEAST classes.

Generate a contemporaneous analysis with `python simulate/XMLgenerator/methylationBetas2xml.py --input samples.csv --noLCA --output analysis`. Run the XML with the updated PHYFUM build and `-beagle_off`. To change division from identity, set `divisionModel` on the defining `flipflopTreeLikelihood` element to `budding`, `fission` or `split`.

## Likelihood at the MRCA

End pruning at the MRCA of the sampled crypts. Retain the coalescent tree prior. Omit the origin date, origin-state parameter, LCA–MRCA branch and age-based upper bound on the MRCA.

For each MCMC state, let $Q$ be the current flip-flop generator with source states in rows. Use its stationary distribution over all $(S+1)(S+2)/2$ niche states for $S$ stem cells, in `FlipFlopModel.generateStateVar()` order. Let $L_{pi}$ be the partial likelihood of pattern $p$ conditional on parental state $i$ at the MRCA, after applying the selected division rule and integrating site categories.

$$
  \pi Q=0,\qquad \sum_i\pi_i=1,\qquad
  \ell_p=\log\!\left(\sum_i\pi_i L_{pi}\right).
$$

Omitting `flipflopModel/frequencies` sets `useFrequencyModel=false`. When a real branch needs a transition matrix, `ComplexSubstitutionModel.setupMatrix()` calls `FlipFlopModel.computeStationaryDistribution()`. This replaces the initial placeholder weights with equilibrium frequencies derived from $Q$. At the root, `TreeLikelihood.traverse()` already reads `frequencyModel.getFrequencies()` and passes them with `getRootPartials()` to `calculateLogLikelihoods()`. Keep that order, the scaling and ascertainment corrections, and the pattern weights. Do not estimate frequencies or cache them at parse time.

## Preliminary evidence

I compared the existing Java `TreeLikelihood` with `CenancestorTreeLikelihood` using identity division, a one-year stem in the latter, and model-derived equilibrium weights in both. Temporary XMLs used `simulate/XMLgenerator/test.csv` (five samples, 12 sites), $S=2$, a unit strict clock, `normalize="false"`, the same lognormal population-size prior, seed 12345 and 200 steps. I paired draws by row, verified matching state IDs and topologies, and compared sequence log likelihoods.

| Rate setting | Paired draws including state zero | Maximum absolute difference |
| --- | ---: | ---: |
| Tied rates | 201 | $2.84\times10^{-14}$ |
| Four independent rates | 201 | $8.53\times10^{-14}$ |

These comparisons establish that the existing regular likelihood works for identity division on this fixture. The implementation results below cover all four rules through the new parser.

## Implementation order

### 1. Restore the baseline test build

All 18 existing Python generator tests passed. A fresh JDK 18 `ant compile-all` failed at `src/test/dr/evomodel/flipflop/TestReflectedRootHeightOperator.java:182`. The test omits the division-model argument added to the cenancestor constructor. The preliminary comparisons used the application classes compiled before that failure. Compiling the three shared BEAST test suites listed below separately gave seven passing tests.

Commit `1a42aa12e` supplied `CenancestorTreeLikelihoodParser.IDENTITY` after the frequency model in the affected test. A clean build then passed all 18 original PHYFUM tests and seven shared BEAST tests before any production changes.

### 2. Overload `TreeLikelihood` in `src/dr/evomodel/treelikelihood/TreeLikelihood.java`

- Preserve the public constructor and have it delegate to a new overload with a final `LikelihoodCore` argument. Passing null retains the current data-type, category, Java/native and `forceJavaCore` selection logic for all existing callers and subclasses.
- If a core is supplied, use that instance and log its class. Select it before the existing `initialize()` call. Run initialization once with the actual tree node count, pattern count, category count and integration setting. Share the existing tip setup, buffer allocation and rescaling logic.
- Keep all division-specific initialization in the parser. Leave traversal, root weighting, MCMC state handling and the `LikelihoodCore` interface unchanged. No likelihood subclass or synthetic node is needed.

### 3. Add `src/dr/evomodelxml/treelikelihood/FlipFlopTreeLikelihoodParser.java`

Register `dr.evomodelxml.treelikelihood.FlipFlopTreeLikelihoodParser` in `src/dr/app/beast/release_parsers.properties` alongside the existing likelihood parsers. Implement `getParserName()` as `flipflopTreeLikelihood` and `getReturnType()` as `TreeLikelihood.class`.

In `getSyntaxRules()` and `parseXMLObject()` require AF patterns, a tree, a site model backed by `FlipFlopModel`, and a fresh `FlipFlopErrorModel` supplying tip partials. Use the ordinary branch-rate interface. Preserve the regular parser's tip-model checks, partial storage and rescaling options. Reject stem-specific clocks, timing elements, `heightRules`, origin-frequency models and supplied `flipflopModel/frequencies`. The latter would alter $Q$ even if fixed. Follow inline and referenced definitions through `siteModel/substitutionModel` with `XMLObject.getRawChild()` and `Reference.getReferenceObject()`. Report conflicts and unknown division names as `XMLParseException`.

Create a fresh Java core for each likelihood using the alignment state count. The last column gives **existing reference values** for the matched four-rate starting tree described below.

| `divisionModel` | Core passed to `TreeLikelihood` | Reference log likelihood |
| --- | --- | ---: |
| `identity` (default) | `GeneralLikelihoodCore` | −237.4136790051311 |
| `budding` | `BuddingCenancestorLikelihoodCore` | −222.7883961817427 |
| `fission` | `FissionCenancestorLikelihoodCore` | −211.2804860065296 |
| `split` | `SplitFissionCenancestorLikelihoodCore` | −205.3252054888837 |

The three specialized cores implement `LikelihoodCore` through `CenancestorLikelihoodCore`. Pass the selected core directly to the new constructor. After construction and before returning the likelihood, call `overridableInitialization()` once for a specialized core. This builds the fission and split tables. Only two-child pruning is needed, including at the MRCA.

Leave `TreeLikelihoodParser`, `CenancestorTreeLikelihood`, `CenancestorTreeLikelihoodParser`, the substitution and error models, and the existing cores unchanged.

### 4. Generate XML in `simulate/XMLgenerator/`

In `methylationBetas2xml.py`, add the Click flag `--noLCA` and pass `no_lca` (default false) to `createXML.__init__()` in `createXML.py`. Require `--age` only for fixed-LCA runs. With no age, use contemporaneous tip dates at zero years before sampling. A supplied common age is tip metadata only. Reject `--noLCA --mrca-sampling` at both entry points because the reflected move requires a fixed LCA.

In `createXML.buildDoc()`, keep the existing likelihood ID. Use the new tag for both the definition and the posterior reference. Generate identity division by default. The XML attribute selects the other rules.

```xml
<flipflopTreeLikelihood id="treeLikelihood" divisionModel="identity" useAmbiguities="false">
    <afalignment idref="alignment"/>
    <treeModel idref="treeModel"/>
    <siteModel idref="siteModel"/>
    <AFsequenceErrorModel idref="errorModel"/>
    <strictClockBranchRates idref="branchRates"/>
</flipflopTreeLikelihood>
```

- In the posterior's `<likelihood>` emit `<flipflopTreeLikelihood idref="treeLikelihood"/>`. Define `strictClockBranchRates` with `clock.rate` fixed at one. Use matching definition and reference tags throughout. The existing generator fails `-strict` at `coalescentTree` for `startingTree`. Use `coalescentSimulator` there, `afalignment` for the patterns and `treeModel` in topology operators.
- Skip `lucaBranch` initialization, `flipflopCenancestorFrequency`, both timing elements, the stem prior, all origin references and the `luca_height` and `luca_branch` log entries. Retain root-height logging, ordinary tree proposals, rate/tree up-down moves, the error model, tied or four-rate settings and optional marginal likelihood analyses.
- In every `--noLCA` run use `logNormalPrior` on `constant.popSize` with `mean="100"`, `stdev="2.148"` and `meanInRealSpace="true"`. Apply `mle or self.no_lca` only to this prior. Leave the MLE sampler and the MLE-only stem-cell prior off unless requested. Preserve fixed-LCA defaults.

## Tests and acceptance criteria

Add `TestNoLCATreeLikelihood.java` and `TestFlipFlopTreeLikelihoodParser.java` under `src/test/dr/evomodel/flipflop/` and `test_no_lca.py` under `simulate/XMLgenerator/`.

1. **Shared constructor.** Verify the original constructor and the null-core overload select the same core and produce the same likelihood. Pass a counting core and check object identity, one initialization, real node count and one transition per real edge per category on a fresh traversal. Run the existing BEAST likelihood tests below to cover ordinary sequence models and subclasses.
2. **Independent equilibrium and pruning.** Use the hand-written $S=2$ generator in `TestFlipFlopFourRates.testIndependentRateMatrix()`. For $(\mu,\gamma,\nu,\zeta,\lambda)=(0.3,0.2,0.4,0.5,0.7)$, the exact solution is $\pi=(400,330,429,120,312,534)/2125$, verified with rational arithmetic. Check finite nonnegative weights, unit sum and $\pi Q=0$ within $10^{-10}$ on well-conditioned fixtures. Independently sum over root and daughter states on a two-tip identity tree. Compare pattern and total log likelihoods including a repeated pattern. `getPatternLogLikelihoods()` already applies weights.
3. **All four rules.** Parse each rule and assert the returned class and core, including omitted `divisionModel`. Compare the new likelihood to the same rule in `CenancestorTreeLikelihood` with independent equilibrium weights at the cenancestor and stem lengths 1 and 10. Check zero separately as described below. Hold the tree, rates, observations, clock, error model and categories fixed. Require absolute log-likelihood differences below $10^{-9}$ on the small fixtures because $\pi e^{Qt}=\pi$. A short stem with 50/50 clonal weights should differ on asymmetric data. For identity, also compare to the original `TreeLikelihood` constructor.
4. **Reproduce the table.** The references came from the existing cenancestor implementation at state zero with the exact $\pi$ above as the cenancestor weights, a one-year stem, the preliminary data rounded to three decimals, initial population size 1 and $(\delta,\eta,\kappa)=(0.2,0.7,50)$. Compare the new model's rate-derived result for each rule to its reference within $10^{-9}$. The four distinct scores detect an accidental fallback to identity. Use the recorded tree to keep branch lengths identical across implementations.

   ```newick
   (C:1.6317333573877035,((A:0.08603071753062826,E:0.08603071753062826):0.2669426038949066,(B:0.05390586619570462,D:0.05390586619570462):0.2990674552298302):1.2787600359621687);
   ```

5. **MCMC and numerical checks.** Exercise both rate settings, normalization on and off, odd and even $S$, multiple site categories and forced scaling. Change each independent rate, an error parameter, topology and root height. Include joint internal height changes and an MRCA older than the supplied common age. Compare accepted and restored states to fresh evaluations. Check that rate changes refresh $\pi$ and rejection restores it. With normalization off, multiplying all substitution rates by a common factor and dividing tree times by it should preserve the sequence likelihood.
6. **XML and compatibility.** Test strict parsing of valid inline and referenced inputs and failures for incompatible elements, explicit frequencies, reused tip models and unknown division rules. Check age supplied or omitted, reflected-move conflicts, MLE on and off, unique IDs, resolved references and the exact lognormal prior. Changing a common sampling date must preserve scores on a fixed tree. Rerun the original generator and fixed-LCA tests.

### End-to-end validation after implementation

From the repository root with JDK 18 and the generator's Python dependencies, run the following in Bash. The shared BEAST tests run separately because `junit_flipflop` only discovers the PHYFUM suites.

```bash
set -e
work=$(mktemp -d)
ant -Dbuild="$work/build" compile-all junit_flipflop
classpath="$work/build:src:lib/*"
java -cp "$classpath" org.junit.runner.JUnitCore \
    test.dr.evomodel.treelikelihood.NormalizedSequenceLikelihoodTest \
    test.dr.evomodel.treelikelihood.AscertainmentCorrectedLikelihoodTest \
    test.dr.evomodel.treelikelihood.AncestralStateTreeLikelihoodTest
python -m unittest discover -s simulate/XMLgenerator -v

for mode in tied four; do
    rates=(--stemCells 3)
    if [ "$mode" = four ]; then
        rates=(--stemCells 2 --four-rates --nu 0.4 --zeta 0.5)
    fi
    python simulate/XMLgenerator/methylationBetas2xml.py \
        --input simulate/XMLgenerator/test.csv --output "$work/$mode" \
        --mu 0.3 --gamma 0.2 --lambda 0.7 --noLCA --iterations 100 --sampling 10 --screenSampling 10 "${rates[@]}"
    java -cp "$classpath" dr.app.beast.BeastMain \
        -beagle_off -strict -seed 12345 "$work/$mode.xml"
done
```

Inspect `$work/build/junitreport` for errors and failures. Repeat the strict runs with temporary XML copies for `budding`, `fission` and `split`, changing `divisionModel` and assigning unique output paths. Confirm the intended core, 11 finite log rows per run, valid trees, root-height logging and no origin columns. Report test counts and maximum absolute sequence log-likelihood differences. Short runs establish execution only.

## Implementation results

- A clean JDK 18 build passed 23 PHYFUM tests in ten suites, seven shared BEAST tests and 21 Python tests. The JUnit reports had zero errors, failures or skips.
- With the settings above, all eight combinations of rate setting and division rule passed strict XML parsing and completed 100 steps. Each wrote 11 finite log rows with root height and no origin columns. Each tree had the five expected tips and eight finite, nonnegative branch lengths. At state zero, the four independent-rate likelihoods matched the four reference values above with maximum absolute difference zero at full logged precision.
- On the two-tip Java fixture, the maximum absolute log-likelihood difference from an equilibrium-weighted stem of length 1 or 10 was $1.78\times10^{-15}$ across division rules and both normalization settings. The test also checks the independent root sum, repeated-pattern weighting, three rate categories, forced scaling, rate proposals, rejection and restoration.
- **Zero-length control.** The original $10^{-9}$ comparison failed at zero. In the legacy stem calculation, `ComplexSubstitutionModel.getTransitionProbabilities()` replaces negative roundoff with $10^{-9}$, making some off-diagonal entries of $P(0)$ positive. This produced differences up to $7.25\times10^{-9}$. We checked the new likelihood against the exact identity and the legacy likelihood against its actual $P(0)$ separately, each within $10^{-9}$. The new likelihood evaluates no stem transition. The legacy transition code is unchanged.
- With generator defaults, omitting age and supplying `--age 0.5` gave identical logged likelihoods and priors across all 11 rows. The starting root height was 1.632 years. Additional runs completed with `--stemCells 6`, with the original fixed-LCA configuration (`--age 45 --mrca-sampling`, normal parsing), and with `--noLCA --mle --mle-steps 2 --mle-iterations 10 --mle-sampling 1`. The CLI now forwards the requested MLE step count in both modes. The two-step test logged 30 rows across three powers including the endpoints.

These short runs establish numerical agreement and execution on the fixtures. They do not measure convergence or parameter recovery.

## Converting an existing fixed-LCA XML

From the repository root, run the standalone converter with Python 3.

```sh
python simulate/XMLgenerator/convert_to_no_lca.py analysis.xml
python simulate/XMLgenerator/convert_to_no_lca.py analysis.xml alternative.xml --suffix _alt
```

The first command creates `analysis_noLCA.xml`. The second names the XML explicitly.
Both suffix analysis files before the final extension, including the MLE log and
its readers. Existing XML files are protected against overwriting.

Use a single fixed-LCA likelihood with the PHYFUM strict clock and constant
population model. The converter retains dates, division rules, substitution
rates and existing lognormal population priors. It replaces a population
1/N prior with the generator's lognormal and removes the bounded MRCA walk.
It rejects explicit substitution frequencies and proposals that jointly
target origin and retained parameters.

All 28 release examples completed 10-step strict BEAST runs after conversion
with seed 12345. On `simulate/XMLgenerator/test.csv` with age 45, the converted
`--mrca-sampling` analysis and direct `--noLCA` analysis produced identical
log values at all 11 sampled states over 100 steps with that seed.

## Logging equilibrium frequencies

Add `--log-frequencies` to `methylationBetas2xml.py` or `convert_to_no_lca.py`
to include one probability per niche state in the main MCMC log. Use a PHYFUM
build with the `equilibriumFrequencies` statistic. Logging is off by default.
The converter preserves an existing request for this statistic.

Each column `pi.k<K>.m<M>` corresponds to K hemimethylated cells, M fully
methylated cells and S − K − M unmethylated cells. The values are the stationary
probabilities implied by the rates at that draw. In noLCA analyses these weight
the MRCA partial likelihoods. In fixed-LCA analyses they describe substitution
equilibrium independently of the origin weights. Site-specific posterior MRCA
probabilities would also require the site data.

For a same-seed check, run the tied and four-rate examples above with and without
`--log-frequencies`, using separate output prefixes, 200 iterations and sampling
every iteration. With seed 12345, all 201 draws had identical shared log values
and trees within each pair. The same check passed for the fixed-LCA generator
with age 45 and normal parsing. Across these frequency logs and a converted
fixed-LCA example, every probability was nonnegative, every vector summed to
one within 1e-10, and the largest absolute component of πQ was 1.31e-15.
