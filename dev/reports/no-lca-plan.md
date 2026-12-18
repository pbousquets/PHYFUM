# PHYFUM implementation and test plan for `--noLCA`

**Decision.** Use the regular BEAST `TreeLikelihood` with an overloaded constructor that accepts a `LikelihoodCore`. A new `FlipFlopTreeLikelihoodParser` will select the crypt-division rule and return a `TreeLikelihood`. The XML element `<flipflopTreeLikelihood>` will identify this mode. Existing fixed-LCA analyses will continue to use `<cenancestorTreeLikelihood>`.

This is a plan for the code at `789859657`. The preliminary checks below used the existing classes. The overload, parser and generator flag remain unimplemented.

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

These comparisons establish that the existing regular likelihood works for identity division on this fixture. All four rules still need testing through the new parser.

## Implementation order

### 1. Restore the baseline test build

All 18 existing Python generator tests passed. A fresh JDK 18 `ant compile-all` failed at `src/test/dr/evomodel/flipflop/TestReflectedRootHeightOperator.java:182`. The test omits the division-model argument added to the cenancestor constructor. The preliminary comparisons used the application classes compiled before that failure. Compiling the three shared BEAST test suites listed below separately gave seven passing tests.

For the implementation, first pass `CenancestorTreeLikelihoodParser.IDENTITY` after the frequency model in the affected test. Run the Java regression suites before changing production code.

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
3. **All four rules.** Parse each rule and assert the returned class and core, including omitted `divisionModel`. Compare the new likelihood to the same rule in `CenancestorTreeLikelihood` with independent equilibrium weights at the cenancestor and stem lengths 0, 1 and 10. Hold the tree, rates, observations, clock, error model and categories fixed. Require absolute log-likelihood differences below $10^{-9}$ on the small fixtures because $\pi e^{Qt}=\pi$. A short stem with 50/50 clonal weights should differ on asymmetric data. For identity, also compare to the original `TreeLikelihood` constructor.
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
    rates=()
    if [ "$mode" = four ]; then
        rates=(--four-rates --nu 0.04 --zeta 0.08)
    fi
    python simulate/XMLgenerator/methylationBetas2xml.py \
        --input simulate/XMLgenerator/test.csv --output "$work/$mode" \
        --noLCA --iterations 100 --sampling 10 --screenSampling 10 "${rates[@]}"
    java -cp "$classpath" dr.app.beast.BeastMain \
        -beagle_off -strict -seed 12345 "$work/$mode.xml"
done
```

Inspect `$work/build/junitreport` for errors and failures. Repeat the strict runs with temporary XML copies for `budding`, `fission` and `split`, changing `divisionModel` and assigning unique output paths. Confirm the intended core, 11 finite log rows per run, valid trees, root-height logging and no origin columns. Report test counts and maximum absolute sequence log-likelihood differences. Short runs establish execution only.
