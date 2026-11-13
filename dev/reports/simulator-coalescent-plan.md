# Simulator coalescent review and implementation plan

Date: 2026-11-13. Reviewed source: `a9efe9889`.

The simulator's height rescaling does change the intended coalescent distribution: it removes the effect of effective population size on the time scale. The replacement should sample a coalescent conditional on the intended time constraint, then attach the ancestral stem without rescaling the sampled crown. The choice between an exact height and an upper bound is a biological specification that must be settled before implementation.

This is a planning report. No simulator or batch-script code has been changed, and no dependencies have been installed. Work is on the requested branch `simulator_AI`.

## What the simulator currently does

The relevant file is `simulate/flipflopphylogenysimulate.py`.

1. It accepts an existing Newick tree or generates a constant-population coalescent tree with `msprime.simulate(sample_size=k, Ne=N, ...)` (lines 49–72).
2. For a generated tree, it draws an ancestral stem length uniformly from `root_limits`, subtracts that from `--time`, and forces the coalescent crown to have the remaining height (lines 496–505). Thus `--time` currently means the total origin-to-tip age, including the stem. It is not the sum of branch lengths.
3. It initializes each fCpG site as fully unmethylated or fully methylated with equal probability. It evolves these states along the stem and the crown using the methylation/demethylation/replacement CTMC, with `(S+1)(S+2)/2` states (lines 75–102, 249–256, 390–407).
4. At observed tree divisions it applies one of four crypt-division models: `simple`, `double`, `hyper`, or `bud`. Optional Poisson fission events along branches retain one daughter lineage (lines 134–247, 308–354, 408–446).
5. It converts latent methylation states to beta values, applies the observation model, and saves tip data, plots, parameters, and, for generated trees, Newick output (lines 258–298, 549–573).

The stem is a period of evolution before the sampled crypts' MRCA. A standard coalescent stops at that MRCA and does not itself determine this additional duration.

## Substantial issues

### Rescaling removes the population size and gives the wrong conditional distribution

Lines 58–66 compute `generation_time = target_height / sampled_height` separately for every tree. That is a normalization by the realized tree height, not a fixed conversion between generations and years.

Let `c` be the mean pairwise coalescence time in the simulation's time units. With `k` extant lineages, the unconditioned waiting time is exponential with rate `r_k = choose(k,2)/c`. All waiting times scale with `c`. Dividing them by their sum and multiplying by a fixed height cancels this scale. Consequently, changing `Ne` cannot change the distribution of the normalized crown, apart from numerical effects. Topology remains a standard coalescent topology, but the branch times do not follow the requested coalescent conditional on height.

The legacy msprime call uses a pairwise mean of `2 Ne` generations. Its documented convention therefore gives `c = 2 Ne g` years if a generation lasts a fixed `g` years. The current script supplies no such fixed calibration. [msprime legacy API and time-scale documentation](https://tskit.dev/msprime/docs/stable/legacy.html)

For example, multiplying the same underlying coalescent draws by `2*5` or `2*10000`, then normalizing to height 20, gives identical intervals. This cancellation affects all downstream methylation data because branch durations determine CTMC transition probabilities.

### Seeded runs are not reproducible in full

`simulate_fcpgs` seeds NumPy's legacy generator (line 489), but `simulate_beta` constructs an unseeded `default_rng()` (line 390). Initial states, methylation transitions, division outcomes, and hidden fissions therefore vary despite a fixed `--seed`. Random parameter callbacks use Python's separately unseeded `random` module before simulation starts (line 463). Observation noise uses the legacy SciPy/NumPy random stream (line 298), so a single seed is not currently propagated through the whole pipeline.

### Time validation permits invalid trees and rejects a valid zero stem

There is no check that `root_limits` are ordered, nonnegative, and compatible with the total age. A stem longer than `--time` creates negative crown branches; an equal length collapses the crown. The root check at line 512 tests truthiness: it rejects zero but accepts negative lengths. Imported trees also need finite, nonnegative branch lengths and an explicit policy for a missing stem.

### External trees can fail because the root is identified by its name

Lines 410–422 assign names to unnamed nodes and skip the node named `"0"`, rather than identifying `tree.root`. A root with a nonnumeric name can be processed as a child and fail its parent lookup; a tip named `"0"` can be skipped. This becomes relevant when accepting output from another tree simulator. The traversal also assumes binary branching without checking it.

### Existing batch entry points are out of sync

`final_combinations.py:58` and `run_all_new_combinations.py:48` supply 18 positional arguments to `simulate_fcpgs`, which now requires 20, including the division model and fission rate. They fail before simulating data. `run_all_combinations.py:42` calls the Click command directly using an older signature; its own header already describes it as a one-use script. Updating active batch callers belongs in integration work; reviving the historical one-use script needs a user decision.

## Specify the target distribution first

Use distinct quantities:

| Quantity | Meaning |
| --- | --- |
| `n` | Number of sampled crypt tips, initially all sampled at the same time |
| `H` | Crown height: time from tips to their MRCA |
| `B` | Stem duration above that MRCA |
| `A = H + B` | Total origin-to-tip age |
| `L` | Sum of crown branch lengths, a different quantity from height |
| `c` | Mean pairwise coalescence time, expressed in the same units as branch lengths |

The working interpretation of “tree length” is height or total age, based on the request and existing code. If it means `L`, the conditioning problem must instead be formulated on total branch length.

| Intended constraint | Correct sampling target | Stem treatment |
| --- | --- | --- |
| Fixed total age `A`, variable stem | Coalescent conditional on `H < A` | Set `B = A-H` |
| Fixed total age and stem bounds `Bmin, Bmax` | Coalescent conditional on `max(0,A-Bmax) <= H <= A-Bmin` | Set `B = A-H`; its distribution is generally not uniform |
| Fixed crown height `h` and stem `b` | Coalescent conditional on `H = h` | Attach `b`; total age is `h+b` |
| Crown height in `[hmin,hmax]` and fixed stem | Coalescent conditional on that interval | Attach the specified stem; total age varies |

An upper-bounded coalescent does not fix the MRCA exactly at the bound. Nor does rejection on a finite interval produce an exact-height sample. An exact equality has probability zero under continuous ordinary simulation; it needs a conditional sampler.

Preserving the existing **uniform stem distribution with a fixed total age** is another specific model: first draw `B` uniformly, then sample a crown conditional on `H=A-B`. Drawing a coalescent subject only to the corresponding height interval gives a different stem distribution. Do not silently exchange these models.

The bounded coalescent is the appropriate established model when all sampled lineages must have coalesced by an age bound. [Carson et al., 2022](https://wrap.warwick.ac.uk/id/eprint/166368/1/WRAP-bounded-coalescent-model-conditioning-genealogy-minimum-root-date-2022.pdf)

### Population size and time units

Specify the pairwise rate before choosing library parameters. Possible conventions include `c = Ne*g` for a haploid convention, `c = 2*Ne*g` for the current msprime convention, or a direct time-scale parameter `c` in years. Crypt lineages are not automatically diploid gene copies; the biological interpretation and downstream PHYFUM prior must determine the mapping.

The bounded-coalescent paper uses a pairwise rate `1/ne`, with its effective size incorporating the generation interval. To match the legacy msprime convention in years, pass `ne = 2*Ne*g`, not the same numeric `Ne`. This mapping follows from the two documented rates. [Carson et al., equation 1](https://wrap.warwick.ac.uk/id/eprint/166368/1/WRAP-bounded-coalescent-model-conditioning-genealogy-minimum-root-date-2022.pdf)

## Sampling software and method choice

### Preferred candidate for a bound on total age

Evaluate the authors' R package [BoundedCoalescent](https://github.com/DrJCarson/BoundedCoalescent), honoring the stated preference for existing software. It supplies direct bounded sampling and tree probabilities. Its dependencies include `ape` and `Rcpp`; the package declares development version `0.0.0.9000`, so a tested Git revision should be recorded rather than assuming a stable release. [Package dependencies](https://raw.githubusercontent.com/DrJCarson/BoundedCoalescent/master/DESCRIPTION)

For contemporaneous tips, the conceptual call uses sampling date `t=0`, count `l=n`, time scale `ne=c`, and bound `b=-A`. `bounded_sample_phylo` constructs a tree and sets `root.edge = root_time-b`: with these dates this is precisely `A-H`. A small `Rscript` wrapper returning Newick and metadata should be sufficient. Its calendar-date sign convention and Newick stem preservation need verification. [Package implementation](https://raw.githubusercontent.com/DrJCarson/BoundedCoalescent/master/R/FrontFunctions.R)

For a height interval, sample directly under its upper bound and reject draws below the lower bound. Writing `F(h)=P(H<=h)` for the unconditioned crown-height CDF, this remains exact for the interval, with conditional acceptance probability `(F(hmax)-F(hmin))/F(hmax)`. If the upper bound is `A-Bmin`, reset the final stem to `A-H`; the package's initial stem would otherwise stop at `A-Bmin`.

### Existing Python option and independent reference sampler

Reuse msprime to draw full, unscaled standard-coalescent trees, convert time with a fixed calibration, and accept only those satisfying the requested bound or interval. This is exact rejection sampling for those events. Use independent proposal randomness, a finite attempt budget, and an informative failure when acceptance is too low. Never rescue a failed run by rescaling the final tree.

Keeping `msprime.simulate` initially is valid; its legacy interface remains supported. Migrating to `sim_ancestry` is optional, not the scientific fix. If migrated, set sample counts and ploidy explicitly: a plain integer sample count defaults to diploid individuals and can double the number of tips. [msprime migration guidance](https://tskit.dev/msprime/docs/stable/legacy.html)

Stopping a simulation at `end_time` can leave several ancestral roots; stopping alone does not condition the lineages to coalesce. Full-tree rejection is the simplest initial reference. Early stopping would require checking that coalescence actually completed and handling artificial boundary nodes. [msprime ancestry documentation](https://tskit.dev/msprime/docs/stable/ancestry.html#stopping-simulations-early)

### Exact crown height if required

The inspected bounded-package interface supplies a bound, not a fixed-height option. If exact `H=h` is required, separately evaluate an existing conditional sampler against the density below before choosing a small numerical implementation. Do not assume that a bounded draw can be stretched to meet this requirement.

For constant size and contemporaneous samples, the target for waiting times is proportional to `product(r_k * exp(-r_k*w_k))` on `w_k>0` with `sum(w_k)=h`. A numerical conditional sampler can use the next-wait density

`p(w | k, remaining height s) = r_k exp(-r_k*w) f_(k-1)(s-w) / f_k(s)`,

where `f_k` is the density of the time for `k` lineages to reach one; at `k=2` the remaining time is fixed. This is a derivation from the independent exponential waiting times, not a feature claimed for BoundedCoalescent. Existing numerical libraries can evaluate the pure-death process probabilities and invert the conditional CDF. The choice and numerical validation of this route would be a separate implementation step only if exact height is confirmed.

### Check feasibility before selecting rejection

For the constant-size model, `E[H] = 2*c*(1-1/n)`. Evaluate acceptance `p=F(hmax)-F(hmin)` using library probabilities or a stable pure-death matrix exponential, supplemented by a pilot where feasible. Expected proposals per accepted tree are `1/p`. This determines whether the existing msprime approach is practical for the user's parameter range.

As an explicitly hypothetical calibration, take the current defaults `n=10`, `Ne=10000`, total age 30, and one generation per year under the legacy convention. Then `c=20000` years and `E[H]=36000` years. Even the most permissive current stem bound requires `H<=25`. Integrating the waiting-time density over a simplex gives the upper bound

`P(H<=25) <= [10! / 2^9] * (25/20000)^9 = 5.28e-23`.

That would require at least `1.89e22` proposals on average. This calculation illustrates why generation duration and the meaning of `Ne` must be settled; it is not an estimate under a known crypt generation duration. Direct bounded sampling also needs numerical checks in such extreme regimes.

## Implementation sequence after the model choices are answered

1. **Fix the scientific specification.** Decide height versus total age, exact versus bounded, the stem distribution, and the pairwise time scale. Confirm constant population size and contemporaneous sampling. Document compatibility with the intended PHYFUM analysis prior; conditioning on age changes the tree distribution even when `Ne` is unchanged.
2. **Verify the chosen library in isolation.** Use the intended Python environment or a pinned R package installation, map its parameters to `c`, test tip counts and dates, and measure acceptance or direct-sampler behavior over the real parameter range. Keep msprime rejection as an independent reference wherever acceptance is manageable. Add only the selected production backend.
3. **Replace the generation path.** Remove realized-height normalization. Preserve sampled node times, convert units only with a fixed multiplier, and attach the requested stem. Manipulate numeric tree branches through library objects rather than replacing numbers in Newick text. Preserve sufficient output precision. Keep methylation rates in inverse units of the final branch lengths.
4. **Add essential validation and metadata.** Require at least two tips, a positive finite time scale, compatible time bounds, and finite nonnegative branches. Validate binary trees for this traversal. Distinguish an absent stem from an explicitly permitted zero stem. Record requested constraints, realized crown/stem/total ages, units, time-scale convention, backend version or revision, seed, and proposal count where applicable. Make any changed meaning of `--time` or `--root_limits` explicit.
5. **Make random draws reproducible.** Derive separate streams for parameter draws, tree proposals, latent methylation, fission, and observation noise from one master seed. Pass generators explicitly; seed R through a recorded derived seed if used. Resolve random parameter ranges after seed initialization. Tree rejections should not consume the methylation stream.
6. **Integrate narrowly.** Identify the root by object identity, preserve tree labels and stem round trips, and update active batch callers to supply the existing division arguments and new tree settings. Keep the CTMC and division biology unchanged unless the scientific checks below uncover a separate problem. Decide separately whether hidden fission events should be linked biologically to `Ne`; currently they are an independent state-evolution process.
7. **Validate and document.** Run the checks below, save the validation report in `dev/reports/`, document one reproducible command for the chosen model, and commit the implementation with a detailed message.

## Validation criteria

| Check | Evidence required |
| --- | --- |
| Unbounded time scale | Empirical `H` mean agrees with `2*c*(1-1/n)`; waiting times agree with their known exponential rates. Changing `c` scales unconditioned times. |
| Bounded and interval distribution | Compare root-height CDF, several coalescent intervals and their joint behavior, pairwise distances, and total branch lengths with independent rejection samples at feasible settings. Conditional waiting times are dependent and must not be tested as independent unconditioned exponentials. |
| Exact-height route if selected | Verify `sum(w_k)=h`; for `n=3`, the `w_3` density on `(0,h)` is proportional to `exp(-(r_3-r_2)*w_3)`. Compare larger examples with progressively narrower interval conditioning and numerical conditional probabilities. |
| Topology | Tip labels are exchangeable; first-merger pair frequencies and small-tree topology frequencies match the standard coalescent. Avoid interpreting a fixed height as a reason to alter topology probabilities. |
| Stem and output | Exactly `n` tips, binary crown, common tip date, no negative or nonfinite branches, intended `H+B`, and preservation of the stem through Newick writing/reading. Check named roots and a tip named `0`. |
| Reproducibility | Identical inputs and seed reproduce tree, realized parameters, and beta data under the same dependency versions. Include random parameter options, each division model, and nonzero hidden fission. |
| Integration and failures | Exercise a small CLI simulation and active batch callers; reject incompatible bounds early and report rejection-budget exhaustion. Include zero-stem handling according to the chosen policy. |

Set Monte Carlo sample sizes and tolerances from sampling uncertainty rather than requiring arbitrary exact agreement. An accepted tree satisfying the height constraint alone is insufficient evidence that its distribution is correct.

## Review checks and open questions

The source and batch signatures were inspected without editing them. An arithmetic check confirmed the population-size cancellation. The existing rate-matrix functions were evaluated in isolation with a minimal array stand-in for `S=2,3,5,10`: off-diagonal entries were nonnegative and column sums were zero to floating-point error for the tested positive rates. This checks the generator convention used by `expm(Q*t) @ state`; it does not validate the full biological model or the matrix exponential numerics.

The default `python3` interpreter is Python 3.14 and lacks the simulator's scientific dependencies. `Rscript` is available. No full simulator run or package installation was performed during this planning review; the user's intended Python environment still needs to be identified.

Open implementation questions:

1. Should total age be fixed with a variable residual stem, should crown and stem both be fixed exactly, or is a crown-height interval acceptable? If stem limits remain, must the stem be uniform or merely stay within bounds?
2. Does `Ne` mean an effective number of crypts with a generation duration, or a coalescent time scale already in years? What are typical values of `Ne`, ages, tip counts, and stem constraints?
3. Should the implementation prefer the published R package when useful, or stay with existing Python/msprime dependencies?

Before integrating, also identify the Python environment and which batch scripts remain in use. The plan can be finalized from these answers without changing the simulator in this first task.
