# Analyze the sample division model run

The example's averaged XML contains the AF alignment from the fission
simulation. Use that simulation's Newick tree for the tree accuracy analysis.
The adjacent `.trees` and `.log` files contain 10,000 samples from one chain.

Use R with `rwty`, `rstan`, `LaplacesDemon`, `HDInterval`, `ggplot2`, `cowplot`,
`data.table`, and `phangorn`. The MCC tree uses `logcombiner` and `treeannotator`
from BEAST 1.8. The example command uses 10% burn-in and one processor.

```bash
base="$HOME/projects/flipFlop"
sim="sim_3_0.5_0.05_0.0625_100_5_1"
study="$base/sampleDivisionModelTest"
tree="$base/divisionModels/simulatedData/fission/$sim/$sim.tree"
trace="$base/PHYFUM/$sim.3cells.divisionModelAveraged.log"

PATH="/Applications/BEAST1.8/bin:$PATH" Rscript --vanilla \
  "$study/scripts/flipFlopRWTYSim2sampleDivisionModel.R" \
  0.10 1 "$study/analysis" --true-tree "$tree" "$trace"
```

Find the outputs in `$study/analysis/$sim.3cells.divisionModelAveraged`.
The `*_divisionModel.csv` file gives the retained draw counts and probabilities
for identity, budding, fission, and split fission, by chain and pooled across
chains. Its first 11 columns give the simulation ID in the same order as in the
detailed and summary CSVs. `plotsDivisionModel.pdf` plots the per-chain
probabilities. The summary CSV records the pooled most probable model and its
probability. Ties list all most probable models. In the example, fission
accounts for all 9,000 retained draws.

Supply one `.trees` or `.log` path per chain. Each pair must share a basename
and log the same states, and all chains must come from the same simulation and
use the same state grid. One-chain runs report `NA` for R-hat. The inherited
approximate topology ESS calculation needs at least 120 retained trees in the
merged trace. Use a fresh output directory when changing the inputs or
burn-in because the script reuses the MCC tree at an existing output path.
Continuous-parameter accuracy and prior overlays use the original study's
hard-coded simulation constants and prior settings.
