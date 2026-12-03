# Neoplasm simulations

## Tree input and founder timing

The Python simulator evolves fluctuating CpG sites from one diploid founder
cell through clonal expansion into a stem-cell niche and along the sampled
crypt tree. It accepts a Newick tree or generates a bounded coalescent tree.
In either case the Newick root represents the sampled crypts’ MRCA, and its
root branch stores the full time from the origin to that MRCA.

`--origin_to_lca A` allocates the first `A` years of the stem to single-cell
evolution. At the LCA the founder expands to the chosen niche size
`S` (`--nCells`). The remaining `stem - A` years use the crypt model,
and the first split into two sampled lineages occurs at the MRCA. The
default `A = 0` starts with a clonal crypt at the origin.

For an imported tree, `A` may range from zero through the full stem
duration. At equality, the LCA coincides with the MRCA. For a generated
tree, `--time` includes the entire stem and crown. The sampler raises the
minimum allowed stem to `A` when needed, and the maximum must exceed
that effective minimum. [Bounded coalescent and stem constraints](bounded-coalescent-simulations.md#conditioning-on-age-and-stem-bounds)

## Founder evolution and clonal expansion

At the origin each locus has probabilities `(0.5, 0, 0.5)` for a fully
unmethylated (`U`), hemimethylated (`H`), or fully methylated (`M`) cell.
The simulator advances this column vector by `exp(Q*A)`, with `Q` the
three-state switching generator. It samples one founder state per locus
and copies it into every niche cell. In the niche state `(k,m)`, where
`k` counts hemimethylated cells and `m` counts fully methylated cells,
the possible expansion outcomes are `(0,0)`, `(S,0)`, and `(0,S)`.
Cell replacement and crypt fission apply only after expansion.
[PHYFUM founder model](neoplasm-implementation.md#founder-evolution-and-clonal-expansion)

## Four methylation switching rates

| CLI option | Cell transition | Transition rate per year |
| --- | --- | --- |
| `--mu` | Fully unmethylated → hemimethylated | `2*mu` |
| `--gamma` | Fully methylated → hemimethylated | `2*gamma` |
| `--nu` | Hemimethylated → fully methylated | `nu` |
| `--zeta` | Hemimethylated → fully unmethylated | `zeta` |

The same four rates apply in the founder, the LCA-to-MRCA segment, and
every crown branch. The factor of two counts the two equivalent alleles
available to switch in a fully methylated or unmethylated cell.
Omitting `--nu` ties it to the realized `mu`, and omitting `--zeta`
ties it to the realized `gamma`. The defaults are resolved independently
after drawing values from `--rmu` and applying any `--metbias` multiplier to
derive `gamma` from `mu`. All four rates must be finite and nonnegative.
An explicit zero disables the corresponding switching transition.
[Four-rate inference and XML configuration](four-rate-params.md)

## Crypt evolution, fission, and observations

For a crypt of size `S`, the simulator uses a continuous-time Markov chain
on `(S+1)*(S+2)/2` niche states. Its generator combines the switching
rates with cell replacement at rate `lam`. The `S=1` case uses the
three-state generator with no replacement term. Each crypt segment evolves
via the matrix exponential over its branch duration.

At each branching node, `--fissionmodel` determines how the parent state
seeds the two daughter crypts. `simple` copies the parent state into both,
`double` duplicates the cell counts and partitions the resulting pool,
`hyper` partitions the original cells and restores the niche sizes, and
`bud` lets one cell seed a daughter while the other daughter retains the
parent state. A positive `--fission_rate` adds Poisson fissions within
crypt branches for the three non-identity models. One daughter continues
the lineage after each such event. The default rate of zero limits
fission to branching nodes.

At a tip, the latent fraction of methylated alleles is `b = (k+2*m)/(2*S)`.
The observation mean is `p = delta + (eta-delta)*b`, and the observed beta
value is drawn with shape parameters `kappa*p` and `kappa*(1-p)`.

## Running and replaying a simulation

From the repository root, with the Conda environment defined by
`simulate/environment.yml` active, this example uses the 10-year stem in
the bundled Newick file. The founder evolves for three years and the
crypt evolves for seven years before the MRCA.

```bash
python simulate/flipflopphylogenysimulate.py \
  --tree_file simulate/test/example.tree --origin_to_lca 3 \
  --nCells 4 --nSites 30 --fissionmodel bud --fission_rate 0.1 \
  --mu 0.03 --gamma 0.07 --nu 0.04 --zeta 0.08 \
  --seed 42 --output founder-example
```

Python callers can pass `origin_to_lca`, `nu`, and `zeta` as keywords to
`simulate_fcpgs` or `simulate_beta` in
`simulate/flipflopphylogenysimulate.py`. For a supplied tree, the simulator
warns with both phase durations when `origin_to_lca` is positive.

The output directory contains the Newick tree, noisy tip beta CSV,
parameters JSON, and diagnostic PDFs. The Conda environment includes
`fastcluster` for the diagnostic clustermap. The JSON records the seed, all four
realized switching rates, and the phase durations as `origin_to_lca` and
`lca_to_mrca_years`. Supply the recorded `origin_to_lca` and model settings
when replaying the saved Newick, which encodes the full stem as a single
length. If either `nu` or `zeta` differs from its resolved default, the
automatic output name includes both rates.

## Neoplasm simulation batch

```bash
python simulate/run_all_new_combinations_neoplasm.py
```

The batch combines the 50 paired `lam`, `mu`, and `gamma` settings from
`run_all_new_combinations.py` with niche sizes `S = 3, 6` and founder
durations `A = 5, 20` years. Each of the 200 conditions gets one simulation
with 2,000 sites and five samples. The origin is 70 years before sampling,
`Ne = 100`, and the default generation time is 0.3 years. The bounded
coalescent samples the stem within `[A + 5, H - 5]`, which gives 10–65
years for `A = 5` and 25–65 years for `A = 20`.

Outputs go under `neoplasm_simulations/` in the working directory. File
prefixes encode `S`, `lam`, `mu`, `gamma`, and `A`. The bounds follow from
`A` and the fixed origin age. Each `Parameters.json` records the fixed
and variable inputs, resolved switching rates, seeds, and realized tree
timing. Rerunning the batch skips conditions with readable parameter JSON.

## Validation

The simulator tests compare founder probabilities against an analytic
tied-rate reference, check that a full-stem founder is supported on imported
trees, and verify that only crypt segments receive fission. Four-rate tests
check generator entries against PHYFUM’s transition rates, independent
defaults, explicit zeros, rejection of invalid rates, and inheritance from
the origin through a complete tree. Integration tests check the timing
and rate metadata and reproducibility with randomized inputs.

```bash
MPLBACKEND=Agg python -m unittest discover -s simulate -p 'test_flipflopphylogenysimulate.py' -v
```
