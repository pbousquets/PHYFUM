# Bounded coalescent simulations

## Tree model and time units

The Python simulator generates a constant-size coalescent tree for
contemporaneous crypt samples at a fixed origin-to-tip age. Write `H` for
that age, `C` for the crown height from the tips back to their most recent
common ancestor (MRCA), and `B` for the stem from the origin to the MRCA.
The simulator draws the crown and sets `B = H - C`, preserving all crown
branch lengths. The sum of crown branch lengths is a separate output statistic.

| CLI option | Meaning | Default |
| --- | --- | --- |
| `--samples` | Number of tips, an integer of at least two | 10 |
| `--time` | Total origin-to-tip age `H` in years | 30 |
| `--eff_pop_size` | Haploid effective crypt population size `Ne` | 10,000 |
| `--generation_time` | Years per effective crypt generation `g` | 0.3 |
| `--origin_to_mrca_bounds` | Allowed stem durations as `min,max` in years | `0,H` |
| `--max_tree_attempts` | Maximum number of bounded crown proposals | 10,000 |

`H`, `Ne`, `g`, and the derived pairwise time scale `c = Ne * g` must
be finite and positive. With `k` extant lineages, the unconditioned waiting
time is exponential with rate `choose(k,2)/c` per year. The tree distribution
depends on `Ne` and `g` through their product, including under conditioning.
Methylation, cell replacement, and crypt fission rates are specified per year.

The default pairwise scale is 3,000 years. The values are rounded from
Barrett’s esophagus crypt estimates, interpreting the number of dividing
crypts as a proxy for effective population size. This approximation can
overestimate coalescent `Ne`. The unconditioned mean crown height for
`n` tips is `2*c*(1-1/n)`, or 5,400 years for 10 tips at the defaults,
so the intended ages of 5–100 years impose strong conditioning.
[Kostadinov et al. (2013)](https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1003553)

## Conditioning on age and stem bounds

Stem bounds must satisfy `0 <= min < max <= H`. If the run includes a
single-cell founder phase of duration `A` (`--origin_to_lca`), the effective
minimum stem is `Bmin = max(min, A)` and must be below the requested maximum
`Bmax`. The resulting crown interval is `[Cmin, Cmax] = [H-Bmax, H-Bmin]`,
with a positive crown height. With default bounds and `A = 0`, this
conditions on `0 < C <= H`. Equal bounds are rejected. An exact stem can
be supplied on an imported Newick tree.
[Founder timing](neoplasm-simulations.md#tree-input-and-founder-timing)

1. Draw a crown directly conditional on `C <= Cmax`. The R driver calls
   BoundedCoalescent with `method="direct"`, tip date zero, bound date
   `-Cmax`, and package parameter `ne = c`.
2. Reject any bounded proposal with `C < Cmin`. With `F(x) = P(C <= x)`
   under the unconditioned coalescent, the probability a proposal passes
   this filter is `(F(Cmax) - F(Cmin)) / F(Cmax)`. A lower bound of zero
   accepts every valid bounded proposal.
3. Attach the residual stem `H - C` and serialize branch lengths with 17
   significant digits. Python verifies the tip count, stem, and common
   origin-to-tip age, with a relative tolerance of `1e-12` for the
   serialized lengths.

For example, with `H = 50` and stem bounds of 10–20 years, the crown is
sampled conditional on 30–40 years. The distribution of the stem follows
from the sampled crown height. Generated-tree runs using the retired
`--root_limits` option fail with a migration message because that option
specified a uniform stem draw. Python callers of `simulate_fcpgs` supply
`root_limits=None` and pass `origin_to_mrca_bounds` and `generation_time`
by keyword. [Carson et al. (2022)](https://wrap.warwick.ac.uk/id/eprint/166368/)

## Backend and execution

The R bridge in `simulate/bounded_coalescent.py` uses BoundedCoalescent
`0.0.0.9000` at revision `ce23385190a730874d57d5435d49306b9d914f63`
with the tracked `positive-uniformization-v1` patch. The patch uses a
positive Poisson series for pure-death transition probabilities, with
scaling and squaring and a bounded cache of transition rows. Stable `expm1` and `log1p`
expressions handle short inverse-CDF steps. This avoids the cancellation
that can produce negative probabilities or trigger deterministic splitting
in the upstream kernel under strong conditioning. The package supplies
the direct sampling and topology algorithms.
[BoundedCoalescent](https://github.com/DrJCarson/BoundedCoalescent)

From the PHYFUM repository root, create the Python environment with
`conda env create -f simulate/environment.yml` if needed. Use the
environment with `Rscript` and an R-compatible C++ toolchain available.

```bash
conda activate phyfum-simulator
python simulate/install_bounded_coalescent.py
python simulate/flipflopphylogenysimulate.py \
  --random_tree --samples 10 --nSites 100 --nCells 5 \
  --eff_pop_size 10000 --generation_time 0.3 --time 50 \
  --origin_to_mrca_bounds 10,20 --seed 20261201 \
  --fissionmodel simple --fission_rate 0 \
  --directory /private/tmp --output bounded-example
```

The example produces a crown height of about 37.97 years and a stem
duration of about 12.03 years, for a total age of 50 years.

The installer builds the pinned, patched source into
`$CONDA_PREFIX/lib/phyfum-r-library` in the Conda environment and installs
missing `ape`, `Rcpp`, and `jsonlite` dependencies there. It accepts
`--source` to obtain the pinned revision from a local Git clone and
`--library` and `--rscript` to choose the install library and R executable.
The simulator selects these with `--r_library` and `--rscript`. The R driver
checks the installed revision and patch identifier before sampling.

The Python bridge applies a 120-second R subprocess timeout. The backend
reports unresolved interval probabilities and invalid samples as errors.
When the proposal budget is exhausted, the error gives the number of
proposals, number accepted, and predicted acceptance probability.

## Newick, reproducibility, and batch runs

- An imported file must contain exactly one binary Newick tree with a
  positive crown height and explicit, finite, nonnegative branch lengths.
  The root branch gives the stem. Use `:0` to specify a zero stem. Imported
  trees use their supplied branch lengths and need only the Python environment.
- Traversal identifies the root by object identity. Newick parsing preserves
  named and numeric root and internal labels, and a tip named `0`. Only
  unnamed tips receive generated labels, chosen to avoid existing names.
  Both tree modes write a Newick copy with the full stem and 17 significant
  digits of branch-length precision.
- A master seed, including zero, spawns independent streams for random
  parameters, tree generation, methylation, fission, and observation noise.
  CLI parameter ranges are drawn in a fixed order, and the tree stream
  supplies the R seed. With the same inputs, seed, and dependency versions,
  runs reproduce Newick, beta CSV, and parameter JSON. An omitted master
  seed is generated and recorded.
- `final_combinations.py`, `run_all_new_combinations.py`, and
  `run_all_combinations.py` call `simulate_fcpgs` with keyword arguments,
  identity division (`fissionmodel="simple"`), and `fission_rate=0.0`.
  The first two generate bounded trees and the third reads existing trees.

For generated trees, the parameter JSON includes a `coalescent` object with
the effective stem and crown bounds, requested and realized ages, total crown
branch length, coalescence times, haploid calibration, R seed, backend and
dependency versions, proposal count, and conditioning probabilities.
`sampler_likelihood` describes the accepted upper-bounded draw before
renormalization for the lower cutoff. The top-level `tree_time` and
`root_height` fields give the realized crown height and stem duration,
respectively.

## Matching the PHYFUM analysis prior

With XML time units set to years, the corresponding BEAST
`constant.popSize` is `Ne*g`, because the constant-population pairwise
hazard is `1/constant.popSize`. In the XML generator
(`simulate/XMLgenerator/methylationBetas2xml.py`), use `--popSize 3000`
to initialize the parameter at the default calibration.
The bounded crown density divides the ordinary coalescent density by
`F(Cmax;c) - F(Cmin;c)`. This factor depends on `c`, so a height restriction
on an ordinary coalescent prior alone targets a different joint distribution
when population size is inferred.

## Validation

The Python regression suite covers strong conditioning at 50 tips, calibration
and equal-product equivalence, input and backend errors, Newick round trips,
reproducibility, and simulations through all three batch entry points.
The separate distribution check uses independent pure-death probabilities
calculated with 250 digits and a 350-digit cross-check for the hardest case.

```bash
MPLBACKEND=Agg python -m unittest discover -s simulate -p 'test_*.py' -v
python simulate/validate_bounded_coalescent.py \
  --output /private/tmp/simulator-coalescent-validation.json
```

The saved validation passed a 640-case pilot with 12,800 direct draws. The
maximum relative probability error was `4.64e-14`, including upper-bound
probabilities as small as `9.40e-162`. Ten conditional distribution cases
and an effectively unbounded limit contributed another 33,000 accepted
trees. Checks covered crown and pairwise-distance CDFs, waiting-time
means, joint lineage counts, total crown length, exchangeable first
mergers, four-tip topology frequencies, and interval acceptance.
[Saved distribution results](simulator-coalescent-validation.json)
