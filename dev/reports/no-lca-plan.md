# PHYFUM implementation and test plan for `--noLCA`

Based on `dev` at `789859657`. Only baseline checks and the reference calculation below have been run. The new mode will end pruning at the MRCA of the sampled crypts. It will introduce no origin date, origin-state parameter, LCA–MRCA branch, or age-based upper bound on the MRCA. The ordinary coalescent tree prior will remain in place.

## Likelihood

For each MCMC state, let $Q$ be the current flip-flop generator, with source states in rows. Use its stationary distribution over all $(S+1)(S+2)/2$ niche states for $S$ stem cells in `FlipFlopModel.generateStateVar()` order. For pattern $p$, let $L_{pi}$ be the partial likelihood at the MRCA conditional on parental state $i$, after applying the selected crypt-division rule and integrating site categories.

$$
  \pi Q=0,\qquad \sum_i\pi_i=1,\qquad
  \ell_p=\log\!\left(\sum_i\pi_i L_{pi}\right).
$$

Apply the existing scaling correction, ascertainment correction and pattern weights as usual. The rates determine $\pi$. There is no separate frequency estimate, empirical distribution of observed betas, or fixed mixture of clonal states.

## Implementation order

### 1. Establish the fixed-LCA baseline

The unmodified checkout passed all 18 Python generator tests. A clean JDK 18 `ant compile-all` failed at `src/test/dr/evomodel/flipflop/TestReflectedRootHeightOperator.java:182`. The test still calls the constructor from before the division models were merged. Pass `CenancestorTreeLikelihoodParser.IDENTITY` after the frequency model, then run the Java tests before changing production code. Record fixed-tree sequence likelihoods for the four division rules for regression testing.

Using the application classes compiled before that test failure, a 10-step fixed-LCA run on `simulate/XMLgenerator/test.csv` completed with seed 12345 in normal parsing mode. `-strict` rejected `<coalescentTree idref="startingTree"/>` because the defining element is `coalescentSimulator`. Use matching reference tags in the new XML. Keep legacy files as regression inputs.

### 2. Add one explicit likelihood mode in Java

**`src/dr/evomodelxml/treelikelihood/CenancestorTreeLikelihoodParser.java`**

- Add optional Boolean `noLCA` to the syntax rules and description. Default to false. In `parseXMLObject()`, check the mode before calling `getElementFirstChild()`, which currently throws if either timing element is absent.
- In the default mode require both `cenancestorHeight` and `cenancestorBranch` and preserve existing frequency and height rules. Missing inputs must never silently switch models.
- In the new mode reject either timing element, `heightRules`, and any direct root-frequency model, including the proportion form. Check both `AbstractGeneralFrequencyModel` and `FrequencyModel` children. Require an AF alignment, flip-flop substitution model and tip partials. Follow inline definitions or `idref` links through `siteModel/substitutionModel` to reject `flipflopModel/frequencies` even when fixed. Resolve references via `XMLObject.getRawChild()` and `Reference.getReferenceObject()`. Report conflicts as `XMLParseException` with the offending element.
- Use `BranchRateModel` in the syntax rule and constructor. Keep the stem-specific `CenancestorBranchRateModel` requirement for the legacy path. In the new mode reject clocks that need a stem, such as `RandomLocalClockModelCenancestor`. Pass absent height, branch and origin frequency as null together.

**`src/dr/evomodel/treelikelihood/CenancestorTreeLikelihood.java`**

- In the constructor, require both timing parameters or neither and derive a single `hasCenancestor` flag. Use the common branch-rate interface on real branches. Only the legacy path needs the extra node and partial buffer, stem parameters, bounds, initial reconciliation, `initCenancestor()` and the two-height clock call. Select the default clock before any initialization.
- Skip `updateCenancestorPosition()` in `handleModelChangedEvent()` when the stem is absent. Guard stem-only accessors. Preserve ordinary node and child invalidation on root moves, topology changes, rate changes and state restoration. Never treat the last real node as a synthetic ancestor.
- In `traverse()`, keep the two-child pruning step at the root. With no LCA, go directly to `getRootPartials()` and the existing `calculateLogLikelihoods()` dot product. Skip the stem matrix, ancestor index and single-child pruning entirely. Read `frequencyModel.getFrequencies()` after real-branch transition updates, once per root evaluation. Never cache a copy at parse time. Reject invalid frequency vectors without falling back to equal weights.

**Reuse the existing equilibrium calculation.** Omitting `<frequencies>` makes `FlipFlopModelParser` set `useFrequencyModel=false`. `ComplexSubstitutionModel.setupMatrix()` calls `FlipFlopModel.computeStationaryDistribution()`, which fills the site frequency model from the eigensystem of $Q$. The internal vector holds ones until the first matrix setup. Supplying frequencies would also change $Q$. Leave these classes, `FlipFlopErrorModel` and all four pruning cores unchanged. BEAST's ordinary `TreeLikelihood` provides a useful identity-division check, but lacks PHYFUM's budding, fission and split rules.

### 3. Generate the new XML

In `simulate/XMLgenerator/methylationBetas2xml.py`, add `--noLCA` as a Click flag and pass its value to `createXML.__init__()` in `simulate/XMLgenerator/createXML.py` as `no_lca` (default false). Require `--age` only for the fixed-LCA mode. For contemporaneous samples without an age, set all tip dates to zero years before sampling. If supplied, use the common age only as tip metadata. Reject `--noLCA --mrca-sampling` at both entry points because that operator reflects at the fixed LCA.

In `createXML.buildDoc()`, generate the following likelihood with the existing ID and a standard strict clock fixed at one.

```xml
<cenancestorTreeLikelihood id="treeLikelihood" noLCA="true" useAmbiguities="false">
    <afalignment idref="alignment"/>
    <treeModel idref="treeModel"/>
    <siteModel idref="siteModel"/>
    <AFsequenceErrorModel idref="errorModel"/>
    <strictClockBranchRates idref="branchRates"/>
</cenancestorTreeLikelihood>
```

- Use matching definition and reference tags throughout the new XML, including `coalescentSimulator` for `startingTree` and `treeModel` in topology operators. Retain the likelihood reference in the posterior.
- Skip `lucaBranch` initialization, the entire `flipflopCenancestorFrequency` block and reference, both timing elements, the stem uniform prior, and all `luca_height` and `luca_branch` log entries. Keep the root-height log, ordinary tree proposals, rate/tree up-down move, tip error model, tied or four-rate setup and optional marginal likelihood analyses.
- Use the existing `logNormalPrior` on `constant.popSize` in every `--noLCA` run, with `mean="100"`, `stdev="2.148"`, `meanInRealSpace="true"`. Apply `mle or self.no_lca` only to the demographic prior. The flag alone must leave the MLE sampler and MLE-only stem-cell prior off. Preserve fixed-LCA defaults.

## Tests and acceptance criteria

1. **Independent equilibrium check.** In `src/test/dr/evomodel/flipflop/TestNoLCATreeLikelihood.java`, reuse the hand-written $S=2$ generator in `TestFlipFlopFourRates.testIndependentRateMatrix()`. For $(\mu,\gamma,\nu,\zeta,\lambda)=(0.3,0.2,0.4,0.5,0.7)$, the exact solution is $\pi=(400,330,429,120,312,534)/2125$. The sum and all six components of $\pi Q$ were verified with rational arithmetic. Test the first evaluation, both normalization settings, tied rates and $S=3,6$. Check finite, nonnegative weights, unit sum and stationarity to $10^{-10}$ on well-conditioned fixtures.
2. **Likelihood and branch count.** On a fixed two-tip identity tree, independently sum over root and daughter states using the tip emissions, real-branch transition matrices and reference $\pi$. Compare per-pattern and total log likelihoods, including a repeated pattern. `getPatternLogLikelihoods()` already includes pattern weights. Also compare against Java `TreeLikelihood` for identity. Count transition requests on a fresh traversal. Expect one per real edge per category and none above the root.
3. **Direct comparison across division rules.** Hold the tree, observations, rates, clock, error model and categories fixed. Give the legacy likelihood the reference $\pi$ as its *cenancestor* frequencies. Compare one no-LCA sequence log likelihood to legacy evaluations with stem lengths 0, 1 and 10 for each of `identity`, `budding`, `fission` and `split`. Equality follows from $\pi e^{Qt}=\pi$. Require absolute agreement within $10^{-9}$ on these small fixtures. A short stem with the usual 50/50 clonal mixture should give a different result on asymmetric data. Compare likelihoods separately from priors and posteriors.
4. **MCMC state changes.** Perturb each independent rate, an error parameter, root height and topology. Include a root older than the supplied common sample age. Check accepted and rejected proposals against fresh evaluations, including forced scaling and multiple site categories. Confirm that rate changes refresh $\pi$ and rejection restores the original weights and likelihood. For the identity rule, rescale all rates by a common factor and divide tree times by it with normalization off. Both $\pi$ and the sequence likelihood should be unchanged. Rerun the fixed-LCA baselines.
5. **XML contract.** Add `TestNoLCAParser.java` beside the Java tests and `simulate/XMLgenerator/test_no_lca.py`. Test valid and conflicting inline and referenced inputs, missing timing fields in legacy mode, both rate modes, age omitted or supplied, the reflected proposal conflict, and MLE on and off. Require unique IDs, resolved references, exactly one intended population-size prior and no residual origin dependencies. Changing only the common date must leave the score at a fixed tree unchanged.

### End-to-end validation after implementation

From the repository root with JDK 18 and the generator's Python dependencies, use a fresh temporary directory for build products and analysis outputs.

```bash
work=$(mktemp -d)
ant -Dbuild="$work/build" compile-all junit_flipflop
python -m unittest discover -s simulate/XMLgenerator -v

for mode in tied four; do
    rates=()
    if [ "$mode" = four ]; then
        rates=(--four-rates --nu 0.04 --zeta 0.08)
    fi
    python simulate/XMLgenerator/methylationBetas2xml.py \
        --input simulate/XMLgenerator/test.csv --output "$work/$mode" \
        --noLCA --iterations 100 --sampling 10 --screenSampling 10 "${rates[@]}"
    java -cp "$work/build:src:lib/*" dr.app.beast.BeastMain \
        -beagle_off -strict -seed 12345 "$work/$mode.xml"
done
```

Inspect `$work/build/junitreport` for failures and errors. Require 11 finite log rows per run, valid trees, root-height logging and no origin columns. Report the test counts and maximum absolute likelihood discrepancies for each comparison. The short runs check execution only.
