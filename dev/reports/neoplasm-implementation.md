# Neoplasm model: implementation and configuration

## Model overview

The neoplasm model represents two phases of methylation evolution. A single
founder cell evolves from the biological origin to the LCA (cenancestor).
At the LCA, it expands without replication error into a niche of S cells.
The general PHYFUM model then describes evolution along the LCA-MRCA stem
and the sampled phylogeny, including cell replacement.

FlipFlopNeoplasmCenancestorFrequencyModel computes the distribution at the
LCA through the AbstractGeneralFrequencyModel interface. NeoplasmTimingModel
provides the shared origin/LCA/MRCA geometry. CenancestorTreeLikelihood uses
these frequencies and the timing model's derived stem length. One timing
model is shared across partitions of the same tree.

The independent timing state consists of the tree and an LCA fraction q.
The origin is fixed, while the LCA height, stem length and founder duration
are derived. This keeps the LCA between the MRCA and origin as the tree moves,
including when a topology proposal changes the root's identity.

## Time coordinates and support

Use BEAST's backwards heights, with the latest sampling time at height zero:

```text
origin (H) -- founder phase A --> LCA (C) -- stem B --> MRCA (R) --> tips
```

H is originHeight, R is the current tree-root height, and C is LCA height.
The fraction is measured from the MRCA towards the origin:

```text
D = H-R
q = (C-R)/(H-R)
C = R+qD
B = C-R = qD
A = H-C = (1-q)D
```

Thus q=0 places the LCA at the MRCA (B=0), and q=1 places it at the origin
(A=0). The forward-time fraction from origin to LCA is 1-q.

For contemporaneous tips at zero, A+B+R=H. For a serial sample at height h,
the origin-to-tip duration is H-h. Heights and sample ages must use compatible
units and time origins.

Support requires finite nonnegative tree heights, a valid parent/child
ordering and node bounds, fixed H>0, R<H, and 0<=q<=1. Zero founder duration
and zero stem length are allowed. R=H is excluded because the fraction would
be undefined. Invalid proposals are rejected without clipping or a fixed
positive epsilon on branch lengths.

NeoplasmTimingModel exposes C, B and A as live, read-only Parameters through
getHeightParameter(), getBranchParameter() and getDurationParameter().
Operate on q or the tree; these outputs cannot be independently changed.
The neoplasm frequency constructor and its methylated-proportion factory
require a valid NeoplasmTimingModel.

NeoplasmTimingParser accepts an explicit scalar originHeight or infers H once
from the largest sample age in the supplied alignment. Inference requires a
nonempty taxon list and finite, nonnegative forwards dates with common units
and origin. Missing dates, backwards dates, or incompatible metadata require
an explicit originHeight. Only this alignment's taxa are inspected; BEAST's
global taxon date cache is not used.

The dates must encode ages from the biological origin. Arbitrary calendar
dates do not provide that age. An explicit origin bypasses inference and must
use the same backwards height coordinate as the tree. H is fixed in either
case: the origin parameter has equal lower/upper bounds, and changing its
value invalidates the timing state.

## Founder evolution and clonal expansion

The founder phase is a single-cell, three-state continuous-time Markov chain
without cell replacement. Origin frequencies are ordered (U,H,M): fully
unmethylated, hemimethylated, and fully methylated. Here H denotes the
hemimethylated state only within the three-state vector/matrix.

Following PHYFUM's rate definitions, the row-source generator is:

```text
      U           H             M
U   -2*mu       2*mu            0
H    zeta     -(nu+zeta)        nu
M     0        2*gamma       -2*gamma
```

Its column-source equivalent in (M,H,U) order is:

```text
[-2*gamma, nu, 0; 2*gamma, -(nu+zeta), 2*mu; 0, zeta, -2*mu].
```

Both state order and orientation matter when comparing matrices.

For founder duration A, the row-vector distribution is
p(A)=p(0) exp(Q*A). Rates are absolute per unit of time; the founder phase
uses neither stationary-frequency rate multipliers, flux normalization, nor
a tree-clock multiplier. It requires no lambda replacement parameter and
avoids the S-1 denominator in the general niche substitution formula.

The XML inputs mu and gamma are required. nu and zeta are independently
optional: omitted nu shares the actual mu Parameter, and omitted zeta shares
gamma. These are shared variables, not copied initial values. References can
also share rates with the post-LCA model.

PHYFUM enumerates niche states (k,m) with m outermost and k innermost.
Error-free replication maps the founder probabilities to just three states:

```text
U -> (0,0), index 0
H -> (S,0), index S
M -> (0,S), index (S+1)*(S+2)/2 - 1
```

The output has (S+1)*(S+2)/2 entries; all other entries are zero. An H founder
produces S hemimethylated cells. The frequency model supports S>=1.

Supply three nonnegative origin frequencies summing to one, for example
0.5 0 0.5. normalize="true" can normalize finite nonnegative inputs with a
positive sum. Two methylated-proportion forms are also supported:

* The attribute methylatedProportion="p" initializes (1-p,0,p), including
  endpoints. It can initialize and resize a supplied frequency parameter
  to three elements, or be used without a frequencies element.
* A methylatedProportion child containing a scalar Parameter represents a
  live p. It replaces the frequencies element and cannot be combined with
  the attribute. Updating p updates the distribution and likelihood.

The origin distribution is live during sampling. The derived LCA frequencies
cannot be assigned through setFrequency.

## Eigendecomposition and numerical behavior

A private FounderSubstitutionModel extends ComplexSubstitutionModel, the
backend shared with FlipFlopModel. It supplies the off-diagonal generator
entries; the backend constructs diagonals, performs eigendecomposition and
conditioning checks, and calculates transition probabilities. Normalization
is disabled. Its required placeholder FrequencyModel does not multiply the
rates or replace the origin distribution.

The backend is a child model with registered rates for cache invalidation and
MCMC state management. Eigen storage is initialized during construction,
including when the initial duration is zero. Changing only timing or origin
frequencies reuses the rate decomposition. The live duration and origin
distribution are read on each request; the eigen cache participates in
store/restore and accept operations.

The backend's conditioning threshold, absolute eigenvalue cutoff of 1e-10,
and negative-entry clipping apply. There is no separate exponential fallback
or custom row renormalization. Numerical limitations include:

* An irreversible U -> H -> M generator with equal exit rates, for example
  mu=0.4, nu=0.8, gamma=zeta=0, is defective. At positive duration the
  backend returns its zero-matrix failure sentinel.
* Rates and durations of order 1e200 can fail eigensolver convergence and
  return zeros with backend diagnostics.
* Very small nonzero eigenvalues can be treated as zero.
* Zero rates and diagonalizable absorbing generators are supported.

A zero transition matrix gives zero founder weights and a -infinity tree
likelihood, so MCMC rejects the state. This is a numerical failure sentinel,
not a normalized distribution. An initial state with this failure cannot
supply a finite starting likelihood. Exact zero founder duration uses the
identity transition even when the generator is defective.

## Likelihood integration and state updates

CenancestorTreeLikelihood obtains timing from the neoplasm frequency model.
Its tree must be the timing model's tree, and its LCA height and branch must
be the timing model's derived Parameters. The XML parser supplies these
automatically and rejects heightRules, cenancestorHeight or cenancestorBranch
in a neoplasm likelihood.

At `lca.fraction=0`, the LCA and MRCA coincide. The stem now uses an exact
identity transition, so their likelihood partials agree state by state.
Previously, the eigendecomposition could round an off-diagonal entry below
zero and the probability floor would introduce a spurious transition.
At `lca.fraction=1`, the founder already uses an exact identity transition.
Its origin weights pass directly to the clonal states, and the niche evolves
for the full origin-to-MRCA interval.

The frequency XML parser requires neoplasmTiming and rejects direct
originHeight, cenancestorHeight and elapsedTime inputs, including without
strict XML checking. An explicit originHeight belongs inside neoplasmTiming.

The likelihood skips writes to derived timing outputs. Tree and fraction
changes propagate through timing and frequency listeners, invalidating the
founder calculation and stem transition as appropriate. Support is checked
before exponentiation, so invalid proposed geometry gives -infinity.
MCMC state restoration recovers tree, fraction, origin frequencies, rates,
and cached likelihood/decomposition state.

The shared likelihood also supports regular PHYFUM frequency models.
For those models, heightRules=true keeps C independent and derives B=C-R;
branch mode keeps B independent and derives C=R+B. Neoplasm frequencies
always use shared fraction-based timing.

## Priors and the coordinate Jacobian

The sampler moves the relative LCA position `q`, while biological information
may describe the LCA height `C` in years. The height is derived as
`C=R+q(H-R)`: `q(H-R)` is the LCA-MRCA branch length, and adding `R` gives
the absolute height. A prior density per year of `C` therefore needs a
Jacobian to become a density in the sampled coordinate `q`. A prior specified
directly on `q` needs no such conversion. The `priorCoordinate` argument
selects which of these prior coordinates the model uses. Choose it to match
the intended prior, since changing it changes the target distribution.

At fixed tree, a small interval `dq` spans `dC=(H-R)dq` years. Preserving its
probability mass requires multiplying the density in time coordinates by
`H-R`. Thus a target density in `(tree,C)` coordinates becomes:

```text
pi_q(tree,q) = pi_C(tree, R+q(H-R)) * (H-R)
```

The absolute Jacobian is `H-R`, so its log contribution is `log(H-R)` on
valid states. It depends on the prior and sampled coordinates, independently
of the distribution family or proposal operators. Attaching a prior to a
derived Parameter does not supply this conversion automatically.

Choose the coordinate and attach the corresponding prior as follows:

| `priorCoordinate` | Prior coordinate | Timing contribution on valid states |
| --- | --- | --- |
| `"height"` (default) | Absolute LCA height `C`, or founder duration `A=H-C`, in time units | `log(H-R)` |
| `"branch"` | LCA-MRCA branch length `B=C-R`, in time units | `log(H-R)` |
| `"fraction"` | Relative LCA position `q` | `0` (no coordinate Jacobian) |

Both `B=q(H-R)` and `A=(1-q)(H-R)` have absolute derivative `H-R` with
respect to `q`, explaining the same adjustment for all three time quantities.
Backwards height `C` and forward elapsed age `A` still require different
biological interpretations when specifying a distribution.

Include `neoplasmTiming` exactly once in the prior for each tree, regardless
of the number of partitions or prior factors. It supplies the selected
Jacobian and returns `-infinity` outside timing support. Include it with
`priorCoordinate="fraction"` too, for the support check. The likelihood's
posterior-use guard rejects configurations omitting this timing likelihood.
Place the biological prior on the appropriate derived timing accessor, or
on the sampled fraction parameter when using a prior on `q`.

The example uses `priorCoordinate="height"`, a broad `Uniform(0,45)` prior
on `C`, and a coalescent prior on the intree, which also informs the MRCA.
Substitute the desired biological LCA prior. A further MRCA or stem prior
represents optional additional information; it is not needed for operator
validity. Since `B=C-R`, priors on `C`, `B` and `R` jointly constrain the
same geometry, and the coordinate Jacobian is counted only once.

For a tree prior and a biological density `p_C(C)`, this configuration targets
`p(tree)*p_C(C)*I(R<=C<=H)` in `(tree,C)` coordinates. Their shared support
induces dependence between `R` and `C`; the model does not conditionally
renormalize the height prior at each `R`. A constant joint density on the
allowed `(R,C)` region therefore differs from choosing `C` uniformly
conditional on each `R`. The latter has density `1/(H-R)` over `[R,H]`,
which cancels the Jacobian and corresponds to uniform conditional `q`.

## Sampling operators

The example combines fraction moves with ordinary tree proposals and a joint
tree/stem scaling move:

1. Local allocation uses RandomWalkOperator on q with reflecting bounds,
   window 0.15, weight 5, autoOptimize=false. At fixed tree the proposal is
   symmetric and its log Hastings correction is zero.
2. Global allocation uses UniformOperator on q with weight 1. This is also
   symmetric; it is an independence proposal, not a conditional-posterior
   draw. Local and global moves offer different jump sizes.
3. Ordinary node-height and topology moves keep q fixed and derive C, B, A
   from the resulting root. Their Hastings corrections are unchanged in the
   sampled (tree,q) coordinates. Timing rejects R>=H or invalid trees.
4. NeoplasmTreeScaleOperator, XML name neoplasmTreeScale, scales internal
   heights and the stem together. The example starts at scaleFactor=0.8,
   weight 3, with tuning enabled.

Holding q fixed during a root move does not proportionally scale B. With
H=45, R=20, q=0.4, the derived values are C=30, B=10, A=15. Moving R to 25
at fixed q gives C=33, B=8, A=12.

For the joint scale move, draw s uniformly from [a,1/a], where a is
scaleFactor, and let K be the number of internal nodes:

```text
h_i' = s h_i for all K internal heights
R' = sR,  B' = sB,  C' = sC
A' = H-sC
q' = s q(H-R)/(H-sR)
```

H and tip heights stay fixed. For H=45, R=20, C=30 and s=1.1, this gives
R'=22, C'=33, B'=11, A'=12, and q'=11/23.

The operator returns:

```text
log Hastings = (K-1)log(s) + log((H-R)/(H-sR))
```

At fixed s, the state-transformation determinant is
s^(K+1)*(H-R)/(H-sR). The reversible augmentation s'=1/s contributes s^-2,
and the uniform scale densities cancel. C and B are not additional sampled
dimensions. This proposal correction is separate from the prior-coordinate
Jacobian in NeoplasmTimingModel.

The operator rejects nonfinite scales, origin crossings, fraction-bound
violations, parents younger than children, and violated node bounds. It does
not redraw until a supported scale is found. Dated tips remain fixed, so
scaling internal absolute heights does not scale every terminal branch.

Reflected-window adaptation is disabled because high acceptance can grow the
window beyond useful floating-point precision. The uniform move provides
large jumps. The example also includes ordinary rate operators and a
rate/tree up-down move at fixed q.

Rate/time compensation is not an exact symmetry of the full model. Even
when scaling post-LCA times by s and shared absolute rates by 1/s preserves
their products, the founder product changes from r(H-C) to r(H/s-C).
The fixed origin therefore requires recalculating founder frequencies.

## XML configuration

examples/release/flipflop/sim1Neoplasm.xml is the complete runnable example.
It uses the sim1Absolute data, 10,000 steps, and logs q, C, B, A and R.
The XML generator supports neoplasm configurations through both
`simulate/XMLgenerator/methylationBetas2xml.py` and the `createXML` Python API.

### Generating an analysis

From PHYFUM, with the generator's `click`, `pandas` and `yattag` dependencies:

```bash
python3 simulate/XMLgenerator/methylationBetas2xml.py \
  --input samples.csv --age 45 --neoplasm --output analysisNeoplasm
```

Add `--four-rates` to estimate independent `nu` and `zeta`, optionally setting
their initial values with `--nu` and `--zeta`. The founder phase references
the same rate parameters as the niche model, including the independent rates
and their operators and priors when enabled.

| Option | Default with `--neoplasm` | Meaning |
| --- | --- | --- |
| `--lca-fraction` | `0.5` | Initial `q`, between 0 and 1; it is subsequently sampled. |
| `--origin-frequencies U H M` | `0.5 0 0.5` | Three finite nonnegative origin probabilities summing to one. |
| `--prior-coordinate` | `height` | `height`, `branch` or `fraction`; selects both the uniform prior target and its timing Jacobian. |

With `--age`, all samples share a finite positive age and the neoplasm starting
root height is half that age. For per-sample ages, use `--ages-file` in place of
`--age`. This option also works for the regular model.

```csv
SampleName,Age
sampleB,45.5
sampleA,28
```

Give every beta sample a finite positive age in years and match its name
exactly. Rows and named columns can appear in any order. Without a header, put
the sample name and age in the first and second columns, respectively.
Additional columns and samples outside the beta dataset are ignored. The
maximum age among the beta samples sets the origin height for neoplasm or the
fixed LCA height for the regular model. The starting root is halfway between
that height and the oldest tip height on the tree.

The generated prior is a broad `Uniform(0,age)` on LCA height by default.
`branch` instead places that prior on the LCA-MRCA stem; `fraction` uses
`Uniform(0,1)` on `q`. The coordinate choice changes the prior interpretation
as described above. Replace the placeholder density in the XML when using
more specific biological information. Origin frequencies are fixed inputs
unless operators and priors for them are added manually.

Neoplasm output includes shared timing, the reflected and uniform fraction
moves, joint tree/stem scaling, and logs for `q`, `C`, `B`, `A` and `R`.
Timing is included once in the prior, which is also referenced by the MLE
configuration. The generator treats stem-cell count `S` as fixed input and
adds no prior on it, including with `--mle`, in either model mode.
The generator assigns weight 1.125 to each error-model scale operator and
1.5 to the rate/tree up-down operator in both modes. In neoplasm mode, the
local and global LCA fraction moves have weights 2.5 and 0.5, respectively,
and the joint tree/stem scale move has weight 1.5.

Neoplasm options require `--neoplasm`; combining it with
`--mrca-sampling` is rejected because that option assumes a fixed LCA.

The corresponding Python API is
`createXML(age=45, neoplasm=True, lca_fraction=0.5, prior_coordinate="height",
origin_frequencies=(0.5, 0, 0.5))`. It also accepts `four_rates=True` and
optional `nu`/`zeta`. Omitting `neoplasm` generates regular PHYFUM XML.

Both modes use explicit probability vectors and reference objects with their
defining XML tags (`afalignment`, `AFsequenceErrorModel`, `treeModel`, and
`coalescentSimulator`). This keeps shared components consistent and supports
strict BEAST parsing. Explicit vectors also show the actual probabilities
without a separate initialization attribute. The vector sizes reflect the
model: neoplasm specifies three origin states, while regular PHYFUM specifies
the full niche distribution at the LCA, initialized to 0.5 in each fully
unmethylated/methylated state and zero elsewhere. The different frequency
model tags, timing representations and timing accessor tags identify objects
with different roles and are retained.

### Running neoplasm data with the original model

From the PHYFUM checkout, pass the generated neoplasm XML to the converter,
then run the new XML with a built PHYFUM executable.

```bash
python3 simulate/XMLgenerator/convert_to_original_model.py analysisNeoplasm.xml
java -cp 'build:src:lib/*' dr.app.beast.BeastMain -strict -beagle_off -seed 9234 \
  analysisNeoplasm_original.xml
```

The converter uses the oldest age among the alignment samples as the fixed
LCA height. In the original `heightRules` likelihood, the stem length is this
height minus the sampled tree-root height. The converter removes the founder
phase, LCA fraction proposals and timing Jacobian. It uses the regular
generator's uniform stem prior from zero to the fixed LCA height. If the
coalescent initializer lacks a valid root height, it starts halfway between
the oldest tip height and the fixed LCA.

The output uses the input methylation data, taxon dates, rate parameters and
ordinary tree proposals. The three input origin weights become the frequencies
of the all-unmethylated, all-hemimethylated and all-methylated niche states.
This is the LCA distribution at zero founder duration.

The default `_original` suffix applies to the XML, logs, tree log and operator
analysis. It also updates any marginal-likelihood log readers. Use `--suffix`
to choose a different suffix, or pass a second positional path to name the
output XML. The converter requires a new output XML path.

### Configuring the XML directly

The following fragments assume the named alignment, tree and rates exist.
Use the defining element's name for idref entries with strict XML parsing.

```xml
<neoplasmTiming id="neoplasm.timing" priorCoordinate="height">
    <treeModel idref="treeModel"/>
    <afalignment idref="alignment"/>
    <lcaFraction>
        <parameter id="lca.fraction" value="0.5" lower="0" upper="1"/>
    </lcaFraction>
</neoplasmTiming>
```

Here H is inferred from alignment ages. To specify it directly, replace the
afalignment child of neoplasmTiming with:

```xml
<originHeight><parameter id="origin.height" value="45"/></originHeight>
```

Define the founder frequencies and derived timing accessors:

```xml
<flipflopNeoplasmCenancestorFrequency id="neoplasmFrequencies">
    <afalignment idref="alignment"/>
    <neoplasmTiming idref="neoplasm.timing"/>
    <frequencies>
        <parameter id="origin.frequencies" value="0.5 0 0.5"/>
    </frequencies>
    <mu><parameter idref="flipflop.mu"/></mu>
    <gamma><parameter idref="flipflop.gamma"/></gamma>
</flipflopNeoplasmCenancestorFrequency>
<neoplasmTimingParameter id="lca.height" quantity="height">
    <neoplasmTiming idref="neoplasm.timing"/>
</neoplasmTimingParameter>
<neoplasmTimingParameter id="lca.branch" quantity="branch">
    <neoplasmTiming idref="neoplasm.timing"/>
</neoplasmTimingParameter>
<neoplasmTimingParameter id="founder.duration" quantity="duration">
    <neoplasmTiming idref="neoplasm.timing"/>
</neoplasmTimingParameter>
```

This ties nu to mu and zeta to gamma. Independent rates can be supplied as:

```xml
<nu><parameter id="neoplasm.nu" value="0.04" lower="0"/></nu>
<zeta><parameter id="neoplasm.zeta" value="0.08" lower="0"/></zeta>
```

Place these inside the frequency model, or use references to shared rates.

For a live methylated proportion, replace its frequencies child with:

```xml
<methylatedProportion>
    <parameter id="origin.p" value="0.5" lower="0" upper="1"/>
</methylatedProportion>
```

In cenancestorTreeLikelihood, reference:

```xml
<flipflopNeoplasmCenancestorFrequency idref="neoplasmFrequencies"/>
```

Supply the same tree and the usual alignment, site, branch-rate and error
models. Omit heightRules, cenancestorHeight and cenancestorBranch.

Inside the prior, include timing once and attach the biological height prior
to the derived accessor, for example:

```xml
<neoplasmTiming idref="neoplasm.timing"/>
<uniformPrior lower="0.0" upper="45.0">
    <neoplasmTimingParameter idref="lca.height"/>
</uniformPrior>
```

Inside the operator schedule:

```xml
<randomWalkOperator windowSize="0.15" boundaryCondition="reflecting"
                    autoOptimize="false" weight="5">
    <parameter idref="lca.fraction"/>
</randomWalkOperator>
<uniformOperator weight="1">
    <parameter idref="lca.fraction"/>
</uniformOperator>
<neoplasmTreeScale scaleFactor="0.8" weight="3">
    <neoplasmTiming idref="neoplasm.timing"/>
</neoplasmTreeScale>
```

Derived timing accessors are for priors and logging, not operator targets.

## Source map and execution

Paths are relative to PHYFUM/:

```text
src/dr/evomodel/substmodel/FlipFlopNeoplasmCenancestorFrequencyModel.java
  Founder generator, shared eigen backend and clonal frequency expansion.
src/dr/evomodel/tree/NeoplasmTimingModel.java
  Shared geometry, support and prior-coordinate Jacobian.
src/dr/evomodel/operators/NeoplasmTreeScaleOperator.java
  Joint internal-tree/stem proposal and its Hastings correction.
src/dr/evomodel/treelikelihood/CenancestorTreeLikelihood.java
  Stem/founder integration, invalidation and geometry rejection.
src/dr/evomodelxml/substmodel/FlipFlopNeoplasmCenancestorFrequencyParser.java
src/dr/evomodelxml/tree/NeoplasmTimingParser.java
src/dr/evomodelxml/tree/NeoplasmTimingParameterParser.java
src/dr/evomodelxml/operators/NeoplasmTreeScaleOperatorParser.java
src/dr/evomodelxml/treelikelihood/CenancestorTreeLikelihoodParser.java
  XML construction, input validation and shared timing wiring.
```

Build/run from PHYFUM using a JDK compatible with source level 8:

```bash
JAVA_HOME=/Library/Java/JavaVirtualMachines/jdk-18.0.1.1.jdk/Contents/Home ant compile-all
/Library/Java/JavaVirtualMachines/jdk-18.0.1.1.jdk/Contents/Home/bin/java \
  -cp 'build:src:lib/*' dr.app.beast.BeastMain -strict -beagle_off -seed 9234 \
  examples/release/flipflop/sim1Neoplasm.xml
```

The example writes sim1Neoplasm logs and operator diagnostics. Overwriting
is disabled; use a separate run directory with an absolute classpath, or
adjust output names for additional runs.

## Validation and practical limits

The implementation's validation uses:

```bash
JAVA_HOME=/Library/Java/JavaVirtualMachines/jdk-18.0.1.1.jdk/Contents/Home ant compile-all junit_flipflop
```

The generator test command is:

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -m unittest discover \
  -s simulate/XMLgenerator -p 'test_*.py' -v
```

All 32 generator/converter tests pass. They cover both rate modes, all prior
coordinates, strict ID reference tags, origin-frequency overrides, fraction
endpoints, MLE references and sample-age input. The conversion tests also
check the fixed height with serial samples, placement of nonzero frequencies
in the niche vector and output filenames.

Regular and neoplasm configurations, each with tied and independent rates,
complete 100-step strict BEAST runs with finite scores. For regular PHYFUM,
same-seed comparisons with the equivalent alias/proportion-based XML produce
identical logged values throughout the checked runs.

Three CLI-generated analyses complete 100 steps with strict BEAST parsing,
covering each prior coordinate and both tied and independent rates. The
fraction-prior run uses age 0.1 to check valid initialization below a young
origin. All logged posterior values are finite, and sampled heights and
durations obey the timing identities and support constraints. These are
execution checks, not convergence assessments.

The converted release example and a 120-site neoplasm simulation with a
five-year founder phase each complete 100 steps with strict parsing. Every
logged LCA height is fixed at the oldest sample age, 45 and 45.5 years,
respectively, while the stem follows the tree root. On the simulated data,
the original likelihood and the neoplasm likelihood with `q=1` agree at all
11 states logged from runs with the same initial settings and seed.

All 48 FlipFlop tests pass across eleven suites with JDK 18. Inspect JUnit
results as well as Ant's status, because the target can report build success
despite a test failure. Coverage includes:

* Analytic tied-rate evolution, short-time rate direction, asymmetric
  stationary limits, clonal expansion for S=1/2/5/10, and zero time/rates.
* Comparison with an independently assembled ComplexSubstitutionModel over
  multiple rates/durations, including tiny rates and numerical failures.
* Required timing, rejected direct timing inputs with and without strict
  XML checking, sample-age inference, explicit overrides, normalization,
  live methylated proportions, and shared/independent rate parameters.
* Derived geometry/endpoints, fixed origin, read-only outputs, bounds,
  inverse/Hastings calculations, dated tips and root-changing subtree slides.
* Likelihood cache versus full recalculation, store/restore and acceptance,
  recovery after failed decomposition, and the timing-posterior wiring guard.
* Neoplasm timing and the regular model's height/branch likelihood modes.

Two seeded prior-only tests use 120,000 proposals each with 20,000 burn-in,
mixing fraction, root and joint-scale moves. They recover analytic means for
uniform density in (R,C), and the distinct means for uniform density in (R,q).
These exercise the acceptance ratio and target measure.

A 100-step copy of sim1Neoplasm.xml completes with -strict -beagle_off -seed 715.
This verifies parser wiring and MCMC execution, not convergence or mixing
quality. Longer chains, multiple seeds, and biological-prior sensitivity
checks are needed to assess inference. Compare ESS per second for A,B,C,R,q
and rates, cross-chain agreement, correlations and support-rejection rates
when assessing operator schedules.

Allocation can be weakly identified by sequence data. In a three-state
reference with identical pre/post generators and rate scaling,
exp(QA)exp(QB)=exp(Q(A+B)); the sequence likelihood then contains no information
about the split itself. This reference identity does not require evaluating
the general niche formula at its singular S=1 denominator. For S>1, different
founder and niche dynamics can inform the split, but no operator can supply
information absent from the model and data.
