# Crypt-division model averaging

Created: 2026-07-28

Last updated: 2026-12-26

## Purpose and model definition

PHYFUM can sample the crypt-division model jointly with its other MCMC
parameters instead of running four independent analyses and comparing them
afterward. One global scalar `divisionModel` parameter controls the pruning
calculation at every internal node:

| Value | Model | Pruning implementation |
|---:|---|---|
| 0 | identity | `GeneralCenancestorLikelihoodCore` |
| 1 | budding | `BuddingCenancestorLikelihoodCore` |
| 2 | fission | `FissionCenancestorLikelihoodCore` |
| 3 | split fission | `SplitFissionCenancestorLikelihoodCore` |

The selector is global, not node-specific. The implementation is Java-only and
currently accepts `AFsequence` data. Existing fixed-model
`cenancestorTreeLikelihood` XML remains compatible and unchanged.

## Source map

| Responsibility | File |
|---|---|
| Tree-likelihood model and selector events | `src/dr/evomodel/treelikelihood/ModelAveragingCenancestorTreeLikelihood.java` |
| Shared-buffer likelihood core and pruning dispatch | `src/dr/evomodel/treelikelihood/ModelAveragingCenancestorLikelihoodCore.java` |
| Categorical prior | `src/dr/evomodel/treelikelihood/DivisionModelPrior.java` |
| Selector, height and joint proposals | `src/dr/evomodel/operators/DivisionModelOperator.java` |
| Operator XML parser | `src/dr/evomodelxml/operators/DivisionModelOperatorParser.java` |
| Shared weights and coefficients | `simulate/XMLgenerator/divisionModelOperators.py` |
| Tree-likelihood XML parser | `src/dr/evomodelxml/treelikelihood/ModelAveragingCenancestorTreeLikelihoodParser.java` |
| Prior XML parser | `src/dr/evomodelxml/treelikelihood/DivisionModelPriorParser.java` |
| Parser registration | `src/dr/app/beast/release_parsers.properties` |
| Runnable example | `examples/release/flipflop/modelAveraging.xml` |
| Core equivalence and state tests | `src/test/dr/evomodel/treelikelihood/ModelAveragingCenancestorLikelihoodCoreTest.java` |
| Complete likelihood and operator tests | `src/test/dr/evomodel/treelikelihood/ModelAveragingCenancestorTreeLikelihoodTest.java` |
| Prior tests | `src/test/dr/evomodel/treelikelihood/DivisionModelPriorTest.java` |

## Architecture and buffer ownership

`ModelAveragingCenancestorTreeLikelihood` extends `CenancestorTreeLikelihood`
and supplies a `ModelAveragingCenancestorLikelihoodCore`. The model-averaging
core extends `GeneralCenancestorLikelihoodCore`, so the existing traversal,
cenancestor handling, scaling, and double-buffer state machinery remain in use.

There is exactly one set of tree-sized likelihood-core storage:

- matrices;
- partials;
- tip states;
- scaling factors;
- current and stored matrix/partial buffer indices.

These arrays belong to `ModelAveragingCenancestorLikelihoodCore` and are
allocated by its call to `super.initialize(...)`.

The four objects in `divisionCores` are algorithm delegates only. Their
`initialize(...)` methods are deliberately not called, so their inherited
matrices, partials, states, scaling buffers, and current/stored buffer-index
arrays remain `null`. They receive the model-averaging core's arrays as
arguments to their protected pruning methods. Only their loop dimensions and
model-specific lookup/scratch data are initialized.

The delegates are likelihood-core objects, not BEAST `Model` objects. They are
not registered with `addModel(...)` or `addVariable(...)`, have no dirty flags,
and receive no model or variable listener events. A selector change marks the
single tree likelihood's node flags; it does not mark four independent cores.
During traversal, only the cached selected delegate executes.

Model-specific lookup tables are initialized once at setup so every model is
ready when first proposed. This includes budding probabilities and the fission
and split-fission combination tables. These tables are distinct biological
data and would still be required by a fused implementation; they are not
duplicate tree likelihood buffers.

The pruning path is:

```text
ModelAveragingCenancestorLikelihoodCore matrices/partials
        -> inherited calculatePartials(...)
        -> overridden pruning dispatch
        -> cached selected delegate's protected pruning method
```

Delegation preserves the fixed cores' numerical calculations and their current
`UnsupportedOperationException` behavior for unsupported pruning variants.

## Selector validation and cached dispatch

The constructor requires a scalar selector, validates that its current value
is an exact integer from 0 through 3, and attaches bounds `[0,3]`. Bounds alone
do not enforce integrality because BEAST stores doubles. The division-model
operator proposes only integer codes.

`getDivisionModelIndex(...)` both validates and returns the selector.
`validateDivisionModel(...)` is used where only validation is intended, making
discarded-return call sites explicit.

Pruning does not read the parameter for every node. The core caches:

```text
currentDivisionModel  selected core for the proposed/current state
storedDivisionModel   selected core at the last MCMC store point
```

`getDivisionCore()` indexes `divisionCores` with `currentDivisionModel`, so
node-level pruning performs only a cached array lookup.

## MCMC proposal, acceptance, and rejection lifecycle

The order of operations is important:

1. Before an operator runs, BEAST calls `storeModelState()`.
2. Core `storeState()` stores matrix/partial buffer indices and copies
   `currentDivisionModel` into `storedDivisionModel`.
3. `DivisionModelOperator` checks the proposed tree and rate when applicable,
   applies the continuous changes and calls `Parameter.setParameterValue(...)`
   on the selector.
4. The parameter writes the proposed value before firing its listener.
5. `isUpdatingDivisionModel()` therefore reads the new proposal with
   `getDivisionModelIndex(...)`, while `currentDivisionModel` still contains
   the pre-proposal model.
6. If the two models differ, the cache changes to the proposal and every tree
   node is marked for recalculation under that model.

If the proposal is accepted, `currentDivisionModel` remains the selected model.
The next MCMC store operation refreshes `storedDivisionModel`.

If the proposal is rejected, BEAST restores the parameter before restoring the
tree likelihood's additional state. The core then restores
`currentDivisionModel = storedDivisionModel` together with its stored
matrix/partial buffer indices. A forced post-restore pruning test verifies that
the restored cache selects the original model, rather than merely observing
previously stored partial values.

`CenancestorTreeLikelihood` normally invokes core `storeState()` and
`restoreState()` only when `storePartials=true`. When `storePartials=false`, the
model-averaging tree likelihood explicitly stores and restores the selector
cache; the parent likelihood marks nodes for recalculation as usual. Both modes
are covered by rejection tests.

## Generating XML

By default `simulate/XMLgenerator/methylationBetas2xml.py` fixes Cloning.
Use `--sampleDivisionModel` to start in Cloning and sample all four models
with equal prior weights. For example, from the repository root run

```bash
python3 simulate/XMLgenerator/methylationBetas2xml.py \
    --input simulate/XMLgenerator/test.csv --age 45 --stemCells 6 \
    --sampleDivisionModel --output sample
```

For existing fixed analyses use the [XML converter](division-model-averaging-xml-converter.md).
Both tools use the same proposal definitions. The generator includes the
selector in the tree likelihood, prior and both parameter logs.

## XML interface

The likelihood owns the selector, tree and substitution model referenced by
each operator.

```xml
<modelAveragingCenancestorTreeLikelihood id="treeLikelihood" heightRules="true">
    ...
    <divisionModel>
        <parameter id="divisionModel" value="0" lower="0" upper="3"/>
    </divisionModel>
    ...
</modelAveragingCenancestorTreeLikelihood>
```

Each `divisionModelOperator` chooses uniformly among the other three models.
The reverse selection probability is also 1/3. The XML contains independent
schedule entries, so BEAST reports each mode separately. The generated
entries below show rounded coefficients for readability.

```xml
<divisionModelOperator mode="selector" weight="1.0">
    <modelAveragingCenancestorTreeLikelihood idref="treeLikelihood"/>
</divisionModelOperator>
<divisionModelOperator mode="heights" weight="2.0"
        b="0.240511 0.553272 0.168592 0.318577 -0.038356 -0.317799">
    <modelAveragingCenancestorTreeLikelihood idref="treeLikelihood"/>
</divisionModelOperator>
<!-- If enabling the joint move, rebalance the three weights to total 3.0. -->
<!--
<divisionModelOperator mode="joint" weight="1.5"
        b="0.240511 0.553272 0.168592 0.318577 -0.038356 -0.317799"
        k="0.966781 0.928424 0.853762 0.957159 0.875230 0.907415">
    <modelAveragingCenancestorTreeLikelihood idref="treeLikelihood"/>
</divisionModelOperator>
-->
```

The vectors use the forward order **C → D, C → S, C → B, D → S, D → B,
S → B**. C denotes Cloning, D Double-split, S Split-double and B Budding.
We calibrated the coefficients on [all passing six-cell fixed pairs](division-model-sampling-comparison.md).
Both tools use this calibration for every stem-cell count. It remains fixed
even with `autoOptimize="true"`.

- `selector` changes only the model and takes no coefficients.
- `heights` requires six finite b values. It translates every internal
  height, including the root, by −b/λ at the current λ. Tips stay fixed.
- `joint` requires six b and six positive finite k values. It sets λ′ = kλ
  and translates the same heights by −b/√(λλ′). The log Hastings correction
  is log k. The other two modes return zero.

The reverse uses −b and 1/k. With `heightRules="true"` PHYFUM recomputes
stem length from the fixed origin and the moved root. The operator rejects
nonpositive branches and checks the rate and tree bounds. BEAST restores
rejected changes through its usual model state machinery. Independently
moving λ with the existing continuous operators remains enabled.

The default active weights are 1 and 2. To try the joint move, remove the XML
comment delimiters enclosing its block and change the other weights to 0.5 and
1.0, for example. This keeps their ratio and the total of 3. These are initial
scheduling choices. The replay measured conditional acceptance only.

## Division-model prior

The categorical prior is deliberately separate from the tree likelihood so
tree-likelihood values remain comparable with fixed-model runs. It must be
placed explicitly in the MCMC `<prior>` section:

```xml
<prior id="prior">
    ...
    <divisionModelPrior weights="1.0 1.0 1.0 1.0">
        <parameter idref="divisionModel"/>
    </divisionModelPrior>
</prior>
```

Weights are fixed relative weights in identity, budding, fission, and split
fission order and are normalized internally. Omitting `weights` gives equal
prior probabilities. A zero weight excludes a model. Negative, non-finite,
wrong-length, and all-zero vectors are rejected.

## Maintenance invariants

Future changes should preserve the following:

- Do not call `initialize(...)` on objects in `divisionCores`; doing so would
  allocate redundant tree-sized buffers.
- Keep `divisionCores` in exactly the same order as the public numeric mapping
  and prior weights.
- Update `currentDivisionModel` once in the selector listener, never during
  every node-level pruning call.
- Store and restore the cached selector for both `storePartials` modes.
- A real selector change must invalidate all nodes because shared partials were
  calculated under the previous model.
- Every division-model operator must propose a different selector. Repeated
  notifications of the same value must leave the cache intact.
- Preserve fixed-core behavior, including unsupported pruning variants.
- Adding another model requires updating `MODEL_COUNT`, numeric constants,
  delegate construction, prior validation/documentation, XML comments, and
  equivalence tests.

## Verification

We compiled with `ant compile-all` and ran the three Java test classes listed
above. Their 13 tests covered the four likelihood cores, prior weights,
all 12 directed switches in each mode, both partial-storage settings,
rejection and restoration, coefficient validation and branch bounds.

The compact example uses only the selector so that continuous coordinates
remain fixed. With `-beagle_off -seed 12345`, the 10,000-state example visited
all four models. Generated three- and six-cell XML also ran under MCMC.
A three-cell test with the joint entry enabled ran under MCMC and two-chain MC3.

The existing `ant junit_flipflop` target retained its baseline result: all
discoverable tests pass, while `TestSubstitutionModelEmpiricalFrequencies`
cannot be discovered because the source declares package
`dr.evomodel.flipflop` but the Ant target requests
`test.dr.evomodel.flipflop`. This pre-existing unrelated test was not changed.

## Deferred validation

The [simulation study](division-model-sampling-comparison.md) compared
the original sampler with fixed-model fits. The new operator weights and
mixing improvements still need evaluation in matched full runs.
