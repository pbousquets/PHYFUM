# Neoplasm simulation accuracy and mixing analysis

`simulate/analysisScripts/flipFlopRWTYSim2Neoplasm.R` adapts the
`simulationStudy2` RWTY analysis to the bounded neoplasm simulations.
It analyzes one simulated data set at a time, with one or more PHYFUM
chains. Pass the posterior `.trees` files. The script reads the matching
`.log` beside each tree trace.

## Running the analysis

From the PHYFUM repository root, run:

```bash
run=sim_S6_lam0.5_mu0.05_gamma0.0625_A20
Rscript simulate/analysisScripts/flipFlopRWTYSim2Neoplasm.R \
  --simulation-dir /path/to/neoplasm_simulations \
  0.1 1 /path/to/analysis \
  "/path/to/chains/333/${run}.trees" \
  "/path/to/chains/666/${run}.trees"
```

The positional arguments give the burn-in proportion, processor count,
output directory, and chain files. The script looks for
`<run>Parameters.json` beside the traces. `--simulation-dir` can point
to the batch directory or the directory for a specific simulation. The
script also matches trace names that append a suffix beginning with
`_`, `-` or `.` to the simulation prefix, such as `<run>_original.trees`.
Its paired log is `<run>_original.log`. Use
`--parameters /path/to/<run>Parameters.json` for unrelated trace names.
Keep the simulator's Newick tree beside its JSON file. Pass chains for
the same simulated alignment and analysis model.
Their tree and log states must agree and share a regular sampling interval.
A single chain yields ESS, with R-hat reported as missing.

The analysis uses the R packages `ape`, `cowplot`, `data.table`, `ggplot2`,
`HDInterval`, `jsonlite`, `LaplacesDemon`, `phangorn`, `rstan`, and
`rwty`. Put the BEAST 1 `logcombiner` and `treeannotator` commands on
`PATH` for the combined maximum clade credibility (MCC) tree.

## Simulation truth and diagnostics

The script reads the simulated rates, observation parameters and timing
from the JSON. It checks the resulting stem and crown geometry against
the companion Newick tree. Independent `nu` and `zeta` are scored if
logged. Timing uses years and the realized stem, rather than the ends
of the interval used to sample it.

| Log column | Simulation truth |
| --- | --- |
| `lca.height` | `time - origin_to_lca` |
| `founder.duration` | `origin_to_lca`, the origin-to-LCA branch |
| `lca.branch` | `lca_to_mrca_years`, the LCA-to-MRCA branch |
| `constant.popSize` | `eff_pop_size × generation_time`, which is 30 years for the current batch |

The three timing quantities receive posterior means, medians, 95% HDIs,
HDI coverage, signed relative error, rank-normalized split R-hat, and
bulk and tail ESS. `lca.fraction` and the sampled tree root height are
included in the mixing diagnostics when available. The script accepts
the earlier log names `luca_height`, `luca_branch`, and `lca_fraction`.
For omitted columns it uses `lca.fraction = 1` and
`founder.duration = 0` for every draw. R-hat and ESS are missing when
all draws have the same value. Founder-duration accuracy still uses the
simulation JSON as truth.

By default the population-size row reports posterior summaries and
mixing. Add `--include-pop-size` to also score its relative error and HDI
coverage and count it in the aggregate accuracy metrics. Relative error
is undefined for zero truth values.

## Outputs

The simulation prefix names the analysis subdirectory and CSVs. Use
separate base output directories to retain analyses of different models
for the same simulation. The script writes the
study's detailed and summary CSVs, MCC tree, posterior density PDFs,
and RWTY topology and correlation plots. The density plots overlay the
generator's default proper rate and error-model priors where applicable.
The topology diagnostics use unrooted trees and the MCC accuracy scores
use rooted crown trees. The founder and LCA-to-MRCA durations are scored
independently from crown topology and branch lengths.

The summary retains the largest signed relative error by absolute
magnitude, whether all scored HDIs cover their true values, the largest
available R-hat, the smallest available bulk ESS, the MCC RF and weighted
RF distances, RWTY topology ESS, and the old HME and AICM summaries.
Fixed traces can yield missing mixing statistics or fewer plots. RWTY's
approximate topology ESS requires at least 120 retained trees across chains.

## Verification

The script was run on two PHYFUM chains from the same bounded simulation
with five samples, (S=6), and a 20-year founder phase. The two-chain run
used 10% burn-in and the default accuracy settings. A separate zero-burn-in
run used a single chain with a different basename, explicit JSON, and
`--include-pop-size`. The checks compared the timing truths and accuracy
fields with the simulation JSON and verified the CSVs, MCC tree, and
diagnostic plots. RWTY emitted plotting warnings for zero values on
logarithmic axes and for bandwidth selection on the short traces.

A two-chain compatibility check used distinct trace suffixes and omitted
founder columns. It verified the recovered JSON, fixed draws and
founder-duration error in the output CSV.
