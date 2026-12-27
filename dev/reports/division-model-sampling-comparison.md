# Sampling the crypt-division model in PHYFUM

## What changed with MC3

**MC3 reduced severe convergence problems when sampling the division model with six stem cells.** On the same 600 simulated datasets, 549 MC3 runs (91.5%) and 510 MCMC runs (85.0%) passed the Figure 3 diagnostic thresholds. The median minimum bulk ESS was essentially unchanged. The improvement was concentrated in the lower tail of ESS and in datasets where two chains produced very different division-model frequencies.

**Typical mixing per run changed little, and MC3 took more time.** The 2,400 sampled-model histories showed 190,024 recorded changes with MCMC and 193,193 with MC3. For model indicators that varied in both seeds of both samplers, the median paired bulk ESS ratio was 1.004. MC3 took 2.08 times as long per matched dataset and delivered 48% as much indicator ESS per elapsed hour. The strongest improvement was in difficult datasets. For example, the two seeds disagreed strongly on tree topology in 19 MCMC runs and no MC3 runs.

**A few cases explain most of the accuracy difference between samplers.** Among 494 datasets passing both screens, MC3 made eight more correct calls. Seven came from datasets where each sampler recorded only one model and the two samplers completely disagreed. The original five such cases were the ones also eligible for the three-method comparison. All seven passed both screens, so they explain none of the 39 additional passes.

**When Cloning generated the data, MC3 usually reconstructed the tree and rates about as accurately as fixing Cloning.** Across 150 datasets, the median paired change in normalized weighted RF distance was −0.00015 with MC3 and +0.00002 with MCMC. An increase above 0.05 in tree distance or 10 percentage points in any rate's absolute percentage error occurred once with MC3 and nine times with MCMC. The usual screen caught the MC3 case and six of the nine MCMC cases. The three remaining MCMC runs recorded the same incorrect model in both seeds throughout the retained samples.

**With six cells, the most promising move changes the model, all four internal heights and λ together.** Across 168 close Cloning/Double-split and Double-split/Split-double comparisons, mean predicted acceptance rose from 20.1% for a model change alone to 56.3% with the height shift and 66.0% with both adjustments. The sampled traces confirmed similar λ and stem shifts. A small replay from actual MCMC states gave 41–100% conditional acceptance toward the MC3 model in the four eligible severe disagreements. Measuring gains in switching, ESS per unit cost or accuracy requires runs with the operator.

**At three cells, the predicted λ multiplier worked well for Cloning → Double-split and poorly for Double-split → Split-double.** For the latter pair, the calculation based on two stem cells sharing a parent overestimated both the λ reduction and the height shift. In the 11 primary comparisons of this pair, the extrapolated move gave 15.3% mean conditional acceptance versus 59.6% using the six-cell coefficients unchanged. Cloning or Budding generated all 11 datasets.

**Calibrating all six pairs revealed a limit to transferring the move across cell counts.** With three cells and similar evidence for the two models, adding the six-cell λ multiplier to a height shift lowered mean predicted acceptance for all three pairs involving Budding. For some three-cell Split-double fits, changing just the model from a different fit revealed much higher likelihoods than the fixed chains had visited, despite passing the original diagnostics.

## Datasets and comparisons

The unit of comparison was one simulated dataset, including its generating model and replicate. For each model the study crossed five replacement rates (λ = 0.5, 0.75, 1, 1.25, 1.5), ten paired methylation and demethylation settings (μ, γ) and three replicates. Each dataset had five tips and six stem cells per crypt. We matched the runs by generating model and all eleven exported simulation fields, including λ, μ, γ, the error parameters and replicate. No run was matched by file order.

| Code | Generating or fitted model | Directory label | PHYFUM selector |
|---|---|---|---:|
| C | Cloning | `identity` | 0 |
| D | Double-split | `fission` | 2 |
| S | Split-double | `split` | 3 |
| B | Budding | `budding` | 1 |

MCMC and Metropolis-coupled MCMC (MC3, also called MCMCMC) sampled one global division-model selector. We read the individual per-run model counts and detailed summaries once, avoiding duplicate combined exports. Every MCMC run contributed two sets of 9,001 retained draws and every MC3 run two sets of 9,000. We checked chain counts against the pooled counts and reported probabilities. The two exports represent the two replicate chains used for diagnostics. They do not describe transitions between temperatures.

The Figure 3 comparison used four separate fixed-model fits for each dataset. We recovered their diagnostic summaries and stepping-stone (SS) log marginal likelihoods. Of 2,400 expected fits, 2,377 could be linked from the original exports. The Cloning fits lacked replicate identifiers for 11 D and 11 S datasets, and one D-on-D fit was unmatched. We preserved the original Figure 3 cohort throughout the earlier comparisons. Among the 600 datasets, 487 had all four linked fits passing the reference filter. The six-pair calibration below recovers the 23 missing records separately.

| Analysis set | C | D | S | B | Total |
|---|---:|---:|---:|---:|---:|
| All paired inputs | 150 | 150 | 150 | 150 | 600 |
| MCMC passes | 121 | 120 | 130 | 139 | 510 |
| MC3 passes | 132 | 131 | 140 | 146 | 549 |
| Both samplers pass | 113 | 115 | 128 | 138 | 494 |
| All four fixed fits pass, as in Figure 3 | 128 | 116 | 117 | 126 | 487 |
| All three methods eligible | 98 | 91 | 102 | 121 | 412 |

Every intersection was calculated separately for each generating model. An invalid fit for one generating model leaves the same rate combination and replicate under the other generating models eligible.

The `divisionModels.tar.gz` archive covers all 16 generating-model × fixed-fit combinations at S = 6 and 14 at S = 3. Its two `alt/runs_*_mc3` groups contain three-cell runs with Split-double fixed. The separate files `runs_MCMC.tar.gz` and `runs_MC3.tar.gz` contain the six-cell sampled-model logs, trees and job outputs. The `sampleDivisionModelTest/analysis_*.tar.gz` files contain the corresponding summaries, figures and MCC trees. We kept the following comparisons separate.

| Source | What we can measure |
|---|---|
| Six-cell sampled-model histories and summaries, 600 paired datasets | Recovery, switching, within-model estimates, topologies, elapsed time and a lower bound on exchanges |
| Three-cell fixed Split-double logs, 300 paired datasets | Continuous-parameter mixing, convergence and elapsed time with and without coupling |
| Six-cell fixed-model log and tree draws | Proposal acceptance probabilities conditional on model, plus checks on the seven conflicts |
| Three-cell fixed-model log and tree draws | Test of the predicted dependence of λ and tree-height adjustments on stem-cell count |

## Convergence and chain agreement

### Paired convergence outcomes

We assessed all 600 pairs before selecting successful runs. Following `figure3.R`, the screen excludes three-stem-cell simulations and `PD_treeTopology`. The former exclusion removes none of the sampled datasets. We recomputed the maximum available R̂ and minimum available bulk ESS within each fit from the detailed exports. A fit passed if the maximum was at most 1.05 and the minimum at least 200, with both metrics available. The sampled fits had 14 diagnostic series covering the continuous parameters, log densities and two tree distances. The division-model indicator was absent from this screen. We used tail ESS as a separate diagnostic.

| Simulated model | Both pass | MCMC alone | MC3 alone | Neither | MC3 gain in percentage points |
|---|---:|---:|---:|---:|---:|
| Cloning | 113 | 8 | 19 | 10 | +7.3 |
| Double-split | 115 | 5 | 16 | 14 | +7.3 |
| Split-double | 128 | 2 | 12 | 8 | +6.7 |
| Budding | 138 | 1 | 8 | 3 | +4.7 |
| **All** | **494** | **16** | **55** | **35** | **+6.5** |

Failures fell from 90 to 51, a 43% reduction. Removing the five previously identified disagreements gave 505 versus 544 passes out of 595. Removing all seven gave 503 versus 542 out of 593. The same 55 pairs favored MC3 and 16 favored MCMC throughout.

| Diagnostic across 600 datasets | MCMC | MC3 |
|---|---:|---:|
| Maximum R̂ above 1.05 | 58 | 15 |
| Minimum bulk ESS below 200 | 90 | 51 |
| Minimum tail ESS below 200 | 72 | 34 |
| Maximum R̂, median / 90th percentile | 1.0036 / 1.0463 | 1.0035 / 1.0113 |
| Minimum bulk ESS, 10th percentile / median | 37 / 1,009 | 244 / 1,000 |
| Minimum tail ESS, 10th percentile / median | 81 / 1,396 | 499 / 1,415 |

Each R̂ failure also failed bulk ESS. The minimum bulk ESS was higher under MC3 in 297 of 600 pairs. The median paired MC3/MCMC ratio was 0.998. In the 494 jointly passing pairs the medians were 1,082 for MCMC and 1,049 for MC3. These data support a reduction in severe problems, with little change in the typical run.

Low bulk ESS affected several parameters together. For λ the count fell from 70 to 35, for log likelihood from 62 to 29, for the stem length from 44 to 11, for κ from 44 to 16, for μ from 21 to 2 and for γ from 16 to 2. Weighted Robinson–Foulds distance fell below 200 in 59 versus 28 runs. These counts overlap. Unweighted RF lacked R̂ in 473 MCMC and 470 MC3 runs. Omitting that series entirely changed zero classifications.

### What the selector counts show

For each sampler and dataset we compared the two chains' four model frequencies using total variation distance, TV = ½ Σₘ |p₁ₘ − p₂ₘ|. Zero means identical frequencies and one means the chains had no recorded model in common. We also compared the sets of models tied for the highest frequency in each chain. These measures describe agreement across chains. Counts alone cannot distinguish long residence times from frequent switching.

| Within-sampler measure | MCMC, all 600 | MC3, all 600 | MCMC, both pass | MC3, both pass |
|---|---:|---:|---:|---:|
| Different chain MAP sets | 82 | 47 | 32 | 31 |
| TV above 0.5 | 38 | 5 | 0 | 0 |
| Disjoint recorded models | 27 | 0 | 0 | 0 |
| Median TV | 0.0286 | 0.0219 | 0.0212 | 0.0191 |
| 90th percentile TV | 0.2052 | 0.1259 | 0.0986 | 0.0841 |
| Only one model recorded after pooling | 153 | 161 | 142 | 139 |

Every run with TV above 0.5 failed its own convergence screen. Among jointly passing pairs the differences were small. A single pooled model can reflect concentrated support or failure to explore. Even perfect agreement within both samplers missed the seven cross-sampler conflicts below.

### Which chains certainly changed model?

If a retained chain contains more than one model, at least one adjacent pair of logged states differed. Counts identify that event exactly. A constant recorded chain can still have switched away and back between logging times.

| Recorded behavior | MCMC | MC3 |
|---|---:|---:|
| Chains with at least one recorded change, out of 1,200 | 789 | 833 |
| Datasets where both chains changed, out of 600 | 362 | 394 |
| Only one chain changed | 65 | 45 |
| Neither chain changed | 173 | 161 |
| Chains with a change among the 494 jointly passing pairs, out of 988 | 674 | 683 |
| Chains with a change among the remaining 106 pairs, out of 212 | 115 | 150 |

Of the 44 additional MC3 chains showing any recorded change, 35 came from the 106 datasets with at least one failed run. In 20 MCMC runs both chains were constant at **different** models. This explains the gap between 173 runs with two constant chains and 153 runs with one pooled model. No MC3 run had that pattern.

For a chain of length n with K occupied models and largest count m, the possible number of adjacent changes ranges from K − 1 to min(n − 1, 2(n − m)). The ordered traces below resolve this uncertainty at the recording interval.

### Dependence on the simulated rates

![Failures and chain disagreements by relative methylation rate](division-model-diagnostics.png)

*Each pair of bars covers the same 60 datasets. We ranked the ten μ settings within each λ and show the median μ/λ for each rank. The horizontal spacing denotes ranks. The paired γ settings changed with μ, so their effects cannot be separated here.*

At the highest level (μ/λ = 0.10, γ/λ = 0.125), MC3 passed **52/60** and MCMC **31/60**. Chain MAP disagreements fell from 25 to 4 and TV above 0.5 from 22 to 0. This level accounted for 21 of the 39 net additional passes. Across the other 540 datasets MC3 still passed 497 versus 479 (+3.3 percentage points), and severe TV disagreements fell from 16 to 5.

Across the 50 exact (λ, μ, γ) settings, MC3 had fewer failures at 24, the same number at 20 and more at 6. Dropping any one setting left a gain of 5.6–7.0 percentage points. These are descriptive comparisons over a balanced simulation grid. The highest-rate subgroup was identified while examining the results.

## Switching and mixing in the six-cell sampling runs

**MC3 helped more chains explore alternative models. Once both samplers were moving, they usually accumulated about the same amount of information in a run.** The two MC3 jobs together took about twice as long as the two MCMC jobs on a matched dataset. These results apply to the archived configuration and hardware.

### Matching the histories

We matched the four jobs for each of the 600 datasets by generating model, simulation fields, XML basename and seed (666 or 999). All started in Cloning. Initial log likelihoods matched across samplers for the same seed. Each MC3 job used two coupled chains with `-mc3_temperatures 0.16`. We analyzed the cold trace from each independently seeded job.

We retained states at or above 10% of each log's last state. Both methods logged every 75 iterations. The first retained state was 75,000. The last recorded states were 750,000 for MCMC and 749,925 for MC3. We checked the entire state sequence against the corresponding tree file before matching by row. All five named tips were present. The **21,601,200 retained rows** reproduced all four model counts for every seed.

We recomputed pooled medians, R̂ and bulk ESS for λ, stem length and log likelihood. Maximum absolute discrepancies from the exports were below 5.1 × 10⁻¹¹ for medians and 1.2 × 10⁻¹⁰ for bulk ESS. The largest R̂ difference was 0.000016. None changed a threshold decision. We retained the original diagnostic screen throughout.

### How often did the recorded model change?

A change means that successive retained rows of one chain had different selectors. We counted both directions and summed the two independent seeds for a dataset. A change through a third model contributes two changes if that intermediate visit was logged. Multiple changes within 75 iterations can be invisible. We never joined the end of one seed to the beginning of the next.

| Quantity | MCMC | MC3 |
|---|---:|---:|
| Adjacent intervals examined | 10,800,000 | 10,798,800 |
| Recorded changes | 190,024 | 193,193 |
| Changes per 1,000 intervals | 17.59 | 17.89 |
| Median changes per dataset, all 600 | 34.5 | 34 |
| Median, both passed (494) | 74.5 | 73 |
| Median, at least one failed (106) | 2.5 | 5 |
| Median, highest relative methylation rate (60) | 6 | 14 |
| Median, close C/D and D/S comparisons (168) | 354.5 | 348 |

MC3 recorded more changes on 255 datasets, fewer on 188 and the same number on 157. Among the 106 outside the paired screen, the corresponding counts were 59, 26 and 21. A small number of frequent switchers contributed heavily to the totals. The 90th percentile across datasets was 927 changes with MCMC and 955 with MC3.

Cloning ↔ Double-split and Double-split ↔ Split-double together accounted for about 69% of all recorded changes in either sampler. The table counts both directions across all 600 datasets. More observations of a pair can reflect greater posterior support for both models.

| Pair | MCMC | MC3 |
|---|---:|---:|
| Cloning ↔ Double-split | 73,054 | 74,469 |
| Double-split ↔ Split-double | 57,224 | 58,926 |
| Split-double ↔ Budding | 21,276 | 20,967 |
| Cloning ↔ Split-double | 15,596 | 15,710 |
| Double-split ↔ Budding | 13,125 | 13,537 |
| Cloning ↔ Budding | 9,749 | 9,584 |

One reason for rare changes is unequal posterior support. Under independent sampling with pooled model frequencies $p_m$, the probability of a change would be $1-\sum_m p_m^2$. For the 415 datasets where both samplers had a positive denominator, the median observed rate as a fraction of that benchmark was **3.64% for MCMC and 3.85% for MC3**. We pooled seeds for this calculation so two constant chains in opposite models score zero. This comparison cannot reveal missing posterior modes.

We also measured stretches of consecutive rows with the same selector. Omitting each chain's initial and final stretches, which can extend outside the retained window, left 189,235 MCMC and 192,360 MC3 stretches. Both medians were eight recorded rows and both 90th percentiles were 59. Frequent switchers dominate this calculation. Counting each chain that changed at least once equally, the median **longest** observed stretch, including endpoints, was 663 rows for MCMC and 694 for MC3. These lengths describe persistence at the logging interval.

### Indicator diagnostics and elapsed time

For each dataset and model we formed one binary indicator per seed and computed rank-normalized split R̂ and bulk ESS with `rstan` only when both seeds varied. Integer selector codes have no meaningful ordering. Of 2,400 possible indicators per method, 1,070 qualified under MCMC and 1,134 under MC3. The others were absent from both seeds (941 and 958), fixed in both (153 and 161), variable in only one (189 and 147) or fixed at opposite binary values (47 and zero). An unchanging indicator provides no evidence of efficient sampling.

The paired comparison below uses the **same 1,032 dataset–model combinations on 354 datasets**. For rates per hour we divided each two-seed ESS by the sum of the two sampler times in the job outputs. These times exclude subsequent tree analysis. Summed elapsed hours measure job duration, with no adjustment for the number of processors allocated.

| Matched indicator diagnostic | MCMC | MC3 |
|---|---:|---:|
| Median lag-one autocorrelation | 0.945 | 0.941 |
| Median bulk ESS | 404 | 407 |
| Bulk ESS below 200 | 302 | 310 |
| R̂ above 1.05 | 81 | 65 |
| Bulk ESS below 200 among the 942 indicators where both runs passed | 222 | 237 |

**The original screen could miss poorly mixing model probabilities.** Among the 494 jointly passing datasets, MCMC had at least one estimable indicator on 322 and MC3 on 328. **119 of those 322 MCMC runs and 132 of those 328 MC3 runs** had at least one estimable indicator outside the original thresholds. The sets of estimable indicators differ, so the table above is the matched comparison. We have left model recovery and the original filters unchanged.

![Recorded changes, effective sample sizes and effective samples per hour in matched MCMC and MC3 runs](division-model-switching.png)

*Each point is one dataset. The diagonal marks equality, with MC3 higher above the line. Axes show the original values on a log(1 + value) scale. In the two ESS panels the indicator is membership in the generating model, which varied in both seeds of both methods on 352 datasets. Points overlap, especially at zero changes.*

The median summed elapsed times were **346.5 minutes for MCMC and 714.2 for MC3**. The median paired time ratio was 2.075. MC3 recorded more changes per elapsed hour on 51 datasets, fewer on 408 and tied on the remaining 141, where neither sampler changed. The following ratios compare MC3 with MCMC within each matched observation before taking medians.

| Quantity | Matched observations | Bulk ESS ratio | Bulk ESS per elapsed hour ratio |
|---|---:|---:|---:|
| Model indicator | 1,032 | 1.004 | 0.476 |
| Model indicator, both runs passed | 942 | 0.995 | 0.473 |
| Model indicator, at least one failed | 90 | 1.377 | 0.679 |
| Generating-model indicator | 352 | 1.005 | 0.477 |
| λ | 600 | 0.994 | 0.476 |
| Stem length | 600 | 1.003 | 0.482 |
| Log likelihood | 600 | 1.020 | 0.493 |
| Minimum across the original diagnostic series | 600 | 0.998 | 0.478 |

We checked sensitivity to the simulation grid by first taking the median of the indicator ratios within each dataset, then resampling the 50 generating (λ, μ, γ) settings 2,000 times with replacement. Each sampled setting retained all its datasets and both methods. The central 95% of the resampled median ratios was 0.982–1.023 for indicator ESS and 0.467–0.489 for indicator ESS per hour. The mean change rate increased by 0.295 per 1,000 intervals (0.118–0.524). These ranges describe sensitivity to the settings represented in this grid.

### How does model ESS compare with the other parameters?

We gave each of the 354 datasets with a matched, varying model indicator one vote. Within each dataset we took the median bulk ESS over its eligible binary indicators separately for each sampler. We matched those values to the original parameter diagnostics for the same dataset. The table gives medians across datasets. The earlier values of 404 and 407 weight all 1,032 indicators equally, giving more weight to datasets with more varying models.

| Series at six cells | MCMC | MC3 |
|---|---:|---:|
| Division-model indicator, median within dataset | 316 | 333 |
| Minimum across the original diagnostic panel | 964 | 945 |
| Replacement rate λ | 1,130 | 1,128 |
| Methylation rate μ | 2,106 | 2,116 |
| Demethylation rate γ | 2,253 | 2,291 |
| Log likelihood | 1,831 | 1,847 |
| Stem length | 7,640 | 7,626 |

The median model-indicator ESS was lower than the minimum across the original diagnostic panel in 283/354 MCMC and 293/354 MC3 comparisons. Restricting the comparison to the 318 datasets where both runs passed the original screen gave 258/318 and 262/318. Median indicator ESS was below 200 on 91 and 99 of those 318 datasets, respectively. The remaining 246 of the original 600 datasets lacked an indicator varying in both seeds of both samplers. Their model ESS remains unassessed.

This supports giving switches more opportunities. With 78.75 units of other operator weight in the XML generator, total switch weights of 0.5 and 3 give proposal frequencies of 0.63% and 3.67%. We chose 3 as a starting value, divided between the selector (1) and selector plus heights (2). The new moves also exclude the current model. These historical runs cannot separate the effects of a higher attempt rate, omitting self-proposals and moving heights. Their relative benefits require matched runs with the new operators and a comparison of ESS per hour.

### What the operator and temperature records establish

The archived simulations used the [uniform integer operator](../../src/dr/inference/operators/UniformIntegerOperator.java), which could draw the current model. With four equiprobable labels a quarter of proposals left it unchanged in expectation. The job summaries gave median selector acceptance of 25.85% for MCMC and 25.87% for MC3. Even chains with a constant retained selector had medians of 25.23% and 25.08%. The reported fractions include burn-in and self-proposals. They cannot be read as model-switch probabilities. The MCMC operator files agreed with the job outputs and reported a median of 4,684 attempts. MC3 reported a probability without an attempt count.

The MC3 jobs lack event-by-event swap logs. The [MC3 logger](../../src/dr/inference/mcmcmc/MCMCMC.java) brackets the score of the physical chain holding the cold temperature every 1,000 states. We verified the bracketed score against the accompanying cold posterior and matched the selector at all 270,000 retained states shared by this output and the parameter logs. With two chains, a change of bracket position implies an odd number of accepted exchanges. An unchanged position allows zero or an even number.

- Across 808,800 retained 1,000-state windows, the cold position changed 2,772 times, a **lower bound** on accepted exchanges. At least one change occurred in 1,039 of 1,200 MC3 jobs, including 312 of the 367 with a constant retained selector.
- The model differed between the two snapshots in 989 of 2,772 windows with different cold positions (35.7%) and 94,124 of 806,028 with the same position (11.7%). A local change can also occur within the window. This association cannot identify which move changed the model.
- The [default exchange interval](../../src/dr/app/beast/BeastMain.java) was 100 iterations and the commands specified no override. The [runner](../../src/dr/inference/mcmcmc/MCMCMCRunner.java) completes each block before the [state logger](../../src/dr/inference/markovchain/MarkovChain.java) records the next block's first state. Of the 75-iteration MC3 intervals, 2,700,000 stayed within a block. They contained **48,048 changes** that required local model movement. The rate was 17.80 per 1,000 there and 17.92 in intervals crossing an exchange boundary. Applying the same time partition to MCMC gave 17.63 and 17.58. Most intervals include an exchange opportunity, but the aggregate rate differed little between the two types of interval.

### Tree exploration

We translated each five-tip tree by name and represented its rooted topology by its three nontrivial descendant clades, ignoring branch lengths and rotations. We compared the two seeds' topology frequencies by TV. **19 MCMC datasets and no MC3 datasets exceeded 0.5.** Three MCMC pairs shared no recorded topology. Of the 19, 17 were at the highest relative methylation rate, 16 also had model TV above 0.5 and 15 passed under MC3. All 19 had failed the original MCMC screen. This provides separate evidence that the advantage of coupling was concentrated in hard cases.

## An independent mixing check with Split-double fixed

The archive allowed a direct MCMC versus MC3 comparison on **300 three-cell datasets**. Cloning and Split-double each generated 150. Both samplers fitted Split-double throughout. Each dataset used seeds 666 and 999 for each method. The MC3 command requested two coupled chains with `-mc3_temperatures 0.16`. We checked matching simulation keys, initial log likelihoods within seed and 75-state logging intervals. Discarding states below 10% of each chain's final state left 9,001 MCMC and 9,000 MC3 draws per seed.

We applied the same R̂ and bulk ESS thresholds to the detailed exports, retaining these three-cell runs for this comparison only. We independently recomputed R̂ and bulk ESS for λ, stem length and log likelihood from both seeds, checked the medians and compared bulk ESS with the exports. The largest absolute ESS discrepancy was below 10⁻⁸.

| Generating model | MCMC passes | MC3 passes | Both | MCMC alone | MC3 alone | Neither |
|---|---:|---:|---:|---:|---:|---:|
| Cloning | 142 | 127 | 120 | 22 | 7 | 1 |
| Split-double | 135 | 123 | 114 | 21 | 9 | 6 |
| Total | **277** | **250** | **234** | **43** | **16** | **7** |

The minimum bulk ESS had a 10th percentile of 276 under MCMC and 19 under MC3. Low λ ESS occurred in 22 of 23 MCMC failures and all 50 MC3 failures. The median within-dataset ratio of minimum bulk ESS (MC3/MCMC) was 0.980 across all 300 and 1.001 among the 234 jointly passing datasets.

| Quantity | Median lag-one correlation, MCMC | MC3 | Median paired bulk ESS ratio, MC3/MCMC |
|---|---:|---:|---:|
| λ | 0.815 | 0.815 | 0.979 |
| Stem length | 0.456 | 0.332 | 1.027 |
| Log likelihood | 0.568 | 0.576 | 0.996 |

We computed the correlation between successive retained values within each seed, averaged the two correlations and then took the median across datasets. The largest improvement was for short-lag dependence in stem length. It did little for the parameter that most often failed, λ.

The two jobs' summed elapsed times had a median of 54.6 minutes for MCMC and 62.9 for MC3. The median paired time ratio was 1.142. The corresponding ratio of minimum bulk ESS per summed elapsed minute was 0.866. Hardware allocation and CPU-hours were unavailable. These timings apply only to this fixed-model comparison. Both experiments used the same coupling settings. Stem-cell count and model selection differed together, so the reversal in pass rates cannot be attributed to either factor alone.

## Model recovery

For sampled models we chose the model with the largest pooled count. For fixed fits we chose the largest SS log marginal likelihood, equivalent to the posterior mode under equal model priors. Each dataset contributed one vote, divided equally among exact ties. Rows are normalized by the number of eligible datasets for the generating model. Twenty unfiltered MCMC calls tied, all in failed runs.

### Which matrices answer which question?

- **Unfiltered** includes every sampled run. It describes outcomes as delivered, including diagnostic failures.
- **Filtered** applies the Figure 3 thresholds to each sampler separately. One joint fit covers all four model choices. In Figure 3, all four separate fixed fits must pass. These are analogous selection rules with different denominators.
- **Paired** keeps a dataset only when both sampled fits pass. It compares the samplers directly.
- **Common** additionally requires all four fixed fits to pass. It compares all three methods directly.

The original `divisionModelComparisons.R` contains multiple versions. The complete SS matrix is the one used in `figure3.R`. Choosing among available valid fits and assigning failed fits a score of −∞ both gave 445/600 correct here. Every dataset had at least one valid candidate. These variants can remove the generating model from consideration. The complete harmonic-mean version gave 370/487, compared with 376/487 for complete SS.

| Matrix | Total correct / eligible | C % | D % | S % | B % |
|---|---:|---:|---:|---:|---:|
| Figure 3 SS | 376 / 487 | 70.3 | 69.0 | 78.6 | 90.5 |
| MCMC unfiltered | 446.5 / 600 | 60.7 | 60.7 | 84.3 | 92.0 |
| MC3 unfiltered | 470 / 600 | 72.7 | 62.7 | 84.7 | 93.3 |
| MCMC filtered | 390 / 510 | 62.0 | 61.7 | 83.8 | 95.0 |
| MC3 filtered | 434 / 549 | 70.5 | 64.1 | 85.0 | 94.5 |
| MCMC paired | 380 / 494 | 62.8 | 60.9 | 84.4 | 94.9 |
| MC3 paired | 388 / 494 | 68.1 | 62.6 | 84.4 | 94.9 |

### Same 412 datasets for all three methods

![Row percentages for the three methods on identical simulations](division-model-accuracy.png)

*Rows show the simulated model and sample size. Columns are C, D, S and B in the order defined above. Each cell gives a percentage. Rounding can shift row sums slightly from 100%.*

| Simulated model | Datasets | SS correct | MCMC correct | MC3 correct |
|---|---:|---:|---:|---:|
| Cloning | 98 | 62 | 62 | 64 |
| Double-split | 91 | 61 | 57 | 60 |
| Split-double | 102 | 79 | 88 | 89 |
| Budding | 121 | 112 | 114 | 114 |
| **Total** | **412** | **314 (76.2%)** | **321 (77.9%)** | **327 (79.4%)** |

The clearest improvement was for Split-double. SS mistook it for Double-split 17 times, versus 7 with MCMC and 9 with MC3. The advantage for Budding was two calls. SS retained a small advantage for Double-split. The apparent Cloning disadvantage disappeared after matching. This comparison is conditional on eligibility and excludes many of the difficult datasets.

The two samplers chose the same model on 384/412 datasets. Their pooled probability vectors had median TV 0.0138 and 90th percentile 0.0605, with eight distances above 0.2. In 47 cases the samplers agreed with each other and disagreed with SS. The two highest SS scores differed by less than one natural log unit in 43 of those 47. Small changes in estimated support could therefore change the winning label in most such cases.

As a sensitivity check we normalized the exponentiated log marginal likelihoods within each dataset under equal model priors. Median TV from SS was 0.0447 for MCMC, 0.0415 for MC3 and 0.0065 for path sampling. Path sampling changed ten SS winners and recovered 312/412. This measures agreement among estimators. SS itself can be affected by incomplete exploration.

### Seven conflicts and the fixed-model traces

In each row, both chains of MCMC recorded only the model in the MCMC column, and both chains of MC3 recorded only the generating model. The first five rows have complete SS comparisons. The final two lack a passing fixed Split-double fit. Δ log L is the MC3 median log likelihood minus the MCMC median.

| Case | Truth | λ | μ | γ | Replicate | MCMC | MC3 | SS | Δ log L |
| ---: |---|---:|---:|---:|---:|---|---|---|---:|
| 1 | C | 0.50 | 0.00421 | 0.00471 | 2 | D | C | D | +33.2 |
| 2 | C | 0.50 | 0.00776 | 0.00875 | 2 | D | C | C | +13.6 |
| 3 | D | 1.25 | 0.01940 | 0.02189 | 1 | C | D | D | +8.5 |
| 4 | S | 0.75 | 0.07500 | 0.09375 | 3 | B | S | S | +27.0 |
| 5 | S | 1.00 | 0.00841 | 0.00941 | 2 | B | S | S | +2,195.9 |
| 6 | C | 0.50 | 0.05000 | 0.06250 | 3 | D | C | — | +13.8 |
| 7 | C | 0.75 | 0.07500 | 0.09375 | 3 | B | C | — | +272.6 |

The largest discrepancy was the fifth row. MCMC gave median λ = 0.063, stem length 42.82 years and log likelihood 7,427.4. MC3 gave 0.956, 7.61 and 9,623.3. The fixed Split-double fit gave 0.955, 7.64 and 9,623.3. This is strong evidence for a poor region of parameter space in the MCMC output.

For all seven conflicts we inspected the fixed-model chains for each sampler's winning model. We replayed the first, middle and last retained draws of all 35 selected chains using the original parameter strings. Across 105 checks the largest absolute discrepancy from the recorded log likelihood was 0.000147. We then combined each sampler's MCC tree and marginal medians and scored that **constructed** state on the archived alignment under the same model. In 13 of the 14 comparisons its score lay within 3.1 log units of the best retained fixed-fit draw. This includes the low-likelihood Budding fit in the fifth row.

The exception was the first Cloning simulation. All three retained fixed Cloning chains gave median λ near 0.119 and median log likelihoods from 11,245.9 to 11,246.1. Their first and second halves were similarly low. The best of 27,003 retained draws scored 11,253.4. On the archived alignment under **Cloning**, the MC3 summary state with λ = 0.472 scored **13,990.6**, over 2,737 log units higher. The original fixed chains agreed in a poor region despite passing the screen. SS favored D. This fit merits a restart from the higher-density region before relying on its evidence estimate. A single high-likelihood state cannot establish integrated posterior odds.

In the common comparison MC3 alone was correct 14 times and MCMC alone eight times. Removing the first five conflicts left **322 versus 321** correct out of 407. In the broader paired comparison removing all seven left **381 versus 380** out of 487. Among the 106 inputs where at least one sampler failed, MC3 had 82 correct votes versus 66.5 for MCMC. These sensitivity checks locate the difference in recovery primarily in the failures and extreme conflicts. All seven conflicts remain in the main results.

### When did those seven disagreements arise?

The sampled histories show that the differences were established early. **All 28 chains made their last recorded model change before the first retained state.** The latest was at 11,250 for MCMC and 54,600 for MC3. The largest change in median log likelihood between the first and second retained halves of any chain was 0.48. Increasing the burn-in cutoff alone would leave all 28 model calls unchanged.

In nine of the 14 MC3 jobs, the 1,000-state window containing the last observed change also showed a change in which chain held the cold temperature. This included both seeds of cases 1 and 2. Even after burn-in, 10 of the 14 showed at least one change of cold position while the recorded model remained fixed. The snapshots cannot resolve the exact order of local moves and swaps.

We compared pooled topology frequencies between samplers and reconstructed the four internal node ages of each retained tree. We sorted the ages from youngest to oldest since node identities can change with topology. The table gives MC3 minus MCMC differences between posterior medians, in years. The maximum discrepancy between the reconstructed and logged root heights was below $2\times10^{-14}$ years.

| Case | λ, MCMC → MC3 | Topology TV | Youngest | Second | Third | Root |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 0.459 → 0.472 | 0 | +0.42 | +0.65 | +0.65 | +0.65 |
| 2 | 0.431 → 0.479 | 0.639 | +0.67 | +0.63 | +0.66 | +0.77 |
| 3 | 1.312 → 1.253 | 0 | −0.29 | −0.24 | −0.39 | −0.39 |
| 4 | 0.539 → 0.563 | 0 | −1.42 | −0.92 | −0.51 | −1.21 |
| 5 | 0.063 → 0.956 | 0.367 | −0.20 | +6.47 | +33.52 | +35.21 |
| 6 | 0.406 → 0.465 | 0.056 | +0.45 | +0.67 | +0.19 | −0.01 |
| 7 | 0.399 → 0.555 | 0 | −1.84 | −0.98 | +1.54 | −0.36 |

In cases 1, 2 and 3 several ages shifted by similar amounts, consistent with translating the internal nodes together. Only case 2 had a different most frequent rooted topology across samplers. In case 5, a uniform translation would miss the much larger shifts in the two oldest ages. The problem extends to the relative durations of internal branches.

## Reconstruction accuracy when Cloning generated the data

**The main cost of sampling was occasional large errors in λ and the tree, especially with ordinary MCMC.** MC3 gave similar accuracy to fixing Cloning on most datasets, including many where another model had the most posterior support.

### What did each analysis recover?

We matched the fixed Cloning fit (`Sidentity_Eidentity`) and both sampled fits to each of the 150 Cloning simulations by all eleven input fields. These span 50 rate triples, three replicates each, S = 6 and five tips. We kept every fit for the main comparison, including convergence failures. The fixed comparator used the correct model regardless of its SS support. For each sampler we used the reconstruction pooled over the sampled division models, without conditioning on a winning model.

We used `wRFdist` from each summary, the normalized rooted weighted Robinson–Foulds distance between the true tree and the maximum clade credibility (MCC) tree with mean node heights. The detailed `normalized.wRF` series summarizes individual posterior trees and answers a different question. For each of λ, μ and γ we used `100 × abs(rr)` from the detailed table. We verified all 1,350 entries against `100 × |posterior mean / simulated rate − 1|`. We averaged these three errors with equal weight within each dataset. We excluded nuisance parameters from this average.

The fixed analysis started three chains. Comparing the archived chain means with the exports showed that the fixed rate summaries pooled all three chains on 118 datasets and two selected chains on 32. Each sampler used two independent jobs. The computing budgets and chain selection differed, so the differences between workflows include Monte Carlo variability as well as model uncertainty.

| Error | Fixed median | MCMC median | MC3 median | Median change, MCMC | Median change, MC3 |
|---|---:|---:|---:|---:|---:|
| Tree wRFdist | 0.03931 | 0.03803 | 0.03562 | +0.00002 | −0.00015 |
| λ | 6.14% | 6.01% | 5.52% | +0.189 pp | +0.033 pp |
| μ | 5.61% | 5.21% | 5.14% | −0.0004 pp | −0.0034 pp |
| γ | 4.28% | 4.10% | 4.04% | +0.0003 pp | −0.0346 pp |
| Average of the three rate errors | 5.04% | 4.95% | 4.84% | +0.084 pp | +0.023 pp |

We subtracted the fixed error from the sampled error **within each dataset** before summarizing the change. Positive changes mean less accuracy. Rate differences use percentage points (pp). The median change can differ from the difference between medians. For instance, MC3 had a lower median λ error across the grid, yet λ error increased in 82 pairs and decreased in 68.

![Paired reconstruction errors for all 150 Cloning simulations under MCMC and MC3](division-model-cloning-accuracy.png)

Both axes use the same square-root scale. Each panel shows all 150 pairs. Purple marks a flagged fixed fit, including Case 1, even when the sampler also failed. Orange marks a sampler failure with an unflagged fixed fit. Rings mark pairs where the two sampled seeds recorded only one model and it was incorrect.

Following `4paramTest/scripts/sim2Comparison.R`, we ran two-sided paired Wilcoxon signed-rank tests and fitted descriptive regressions of sampled on fixed error. We retained large errors to measure the risk of a poor reconstruction. Across the eight comparisons of the tree and three rates with the two samplers, the smallest unadjusted P was 0.065 and the smallest Holm-adjusted P was 0.519. These tests do not establish equivalence. Using posterior medians instead of means gave similar median absolute errors for λ (6.04%, 6.06% and 5.66% for fixed, MCMC and MC3). With posterior means, median signed λ errors were −2.77%, −4.09% and −3.16%, respectively.

### How often did sampling materially worsen a reconstruction?

To show how the answer depends on tolerance, we counted a dataset once if the increase in wRFdist exceeded the tree cutoff **or** if the increase in absolute percentage error for **any individual rate** exceeded the rate cutoff. For example, a λ error rising from 5% to 16% costs 11 pp, even if μ improved. These thresholds illustrate effect sizes on this grid. They are not validated decision rules.

| Tree cutoff | Rate cutoff | MCMC tree | MCMC any rate | MCMC either | MC3 tree | MC3 any rate | MC3 either |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.02 | 5 pp | 18 | 12 | 21/150 (14.0%) | 7 | 3 | 8/150 (5.3%) |
| 0.05 | 10 pp | 7 | 8 | **9/150 (6.0%)** | 1 | 1 | **1/150 (0.7%)** |
| 0.10 | 20 pp | 6 | 6 | 7/150 (4.7%) | 1 | 0 | 1/150 (0.7%) |

At the middle cutoffs every rate loss involved λ. One MCMC run also exceeded the cutoff for both μ and γ. The 95th percentiles of the paired increases for MCMC and MC3 were 0.0385 and 0.0184 for wRFdist, 9.98 and 3.89 pp for λ, 0.86 and 0.53 pp for μ, and 0.75 and 0.45 pp for γ.

**Much of the risk came from the highest rate ratios.** At μ/λ = 0.10 and γ/λ = 0.125, MCMC crossed the middle cutoffs on 7/15 datasets and MC3 on 1/15. On the other 135, the counts were 2 and 0. Even with Cloning fixed, the high-ratio group had median wRFdist 0.324 and median λ error 40.0%. Similar performance can mean that all three reconstructions are poor.

The largest MCMC loss was at λ = 1.25, μ = 0.125, γ = 0.15625, replicate 1. Both seeds recorded only Budding. Tree distance rose from 0.313 to 0.975 and λ error from 46.3% to 99.6%. The single MC3 loss occurred at λ = 0.75, μ = 0.075, γ = 0.09375, replicate 1, where MCMC also lost accuracy. MC3 assigned 76.2% of its draws to Cloning, yet tree distance rose from 0.357 to 0.545 and λ error from 14.6% to 28.0%. Both extreme examples failed the sampled-fit screen.

### Could the diagnostics have identified the losses?

We used the same R̂ ≤ 1.05 and bulk ESS ≥ 200 screen as above. Here the fixed screen checks only the Cloning fit. The 103 datasets passing all three checks differ from the 98 eligible for the model recovery comparison, which required three additional fixed fits.

| Datasets retained | MCMC losses at 0.05 or 10 pp | MC3 losses at 0.05 or 10 pp |
|---|---:|---:|
| Sampled fit failed | 6/29 | 1/18 |
| Sampled fit passed | 3/121 | 0/132 |
| Sampled fit and fixed Cloning passed | 3/111 | 0/120 |
| All three reconstructions passed | 2/103 | 0/103 |
| Another model strictly more frequent than Cloning | 8/55 | 0/41 |
| Both seeds recorded only the same incorrect model | 4/11 | 0/1 |

The last two rows include failed runs. A wrong call often cost little. Among the 41 MC3 datasets with another model ahead of Cloning, the median changes were +0.00082 in wRFdist and +1.24 pp in λ error. In the 132 passing MC3 runs, the largest increases were 0.0386 for the tree and 7.15 pp across the three rates. The sample is too small to rule out rare failures above the middle cutoffs.

**All three MCMC losses that passed the screen were among the ten passing runs where both seeds recorded only one incorrect model.** Two seeds agreeing on one model can reflect either strong support or failure to explore alternatives. Without knowing the truth, the observable warning is that both seeds retained only the same model. This happened in 31 passing MCMC runs and 35 passing MC3 runs. In a consequential analysis, those cases warrant a check from a different starting model.

| Passing MCMC run (λ, μ, γ, replicate) | Only model recorded | wRFdist, fixed → MCMC | λ error, fixed → MCMC |
|---|---|---:|---:|
| 0.50, 0.00288, 0.00322, 3 | Double-split | 0.010 → 0.069 | 5.50% → 3.40% |
| 0.50, 0.05000, 0.06250, 3 | Double-split | 0.099 → 0.104 | 1.51% → 14.47% |
| 0.75, 0.07500, 0.09375, 3 | Budding | 0.085 → 0.101 | 22.20% → 44.42% |

Two saved sampled MCC trees had a negative branch length, one per sampler. Both failed their screens. We kept their original distances in the main results. Omitting each affected pair from its own comparison gave 8/149 MCMC and 1/149 MC3 losses.

### How much does the fixed baseline matter?

Across all 150 simulations the mean of the three absolute percentage errors was 12.88% for fixed Cloning, 9.56% for MCMC and 8.75% for MC3. **The apparent advantage came from 13 poor fixed fits.** Twelve failed the screen. Case 1 above passed, but the trace check showed the fixed chains had agreed in a low-likelihood region. Across these 13 datasets the mean rate error was 53.82% with Cloning fixed, 4.56% with MCMC and 4.67% with MC3.

We therefore also compared the 137 datasets whose fixed fit passed and was outside Case 1. We retained every corresponding sampled fit, including all nine MCMC losses and the MC3 loss. This deliberately gives fixed Cloning a more favorable comparison. To assess sensitivity to the particular rate settings, we resampled the 49 represented triples with replacement 5,000 times, retaining all eligible replicates and using the same resample for both methods. Brackets show the 2.5th and 97.5th percentiles of the resampled mean paired changes. They describe variation across the tested grid.

| Error, 137 datasets | Fixed mean | Mean change, MCMC [95% range] | Mean change, MC3 [95% range] |
|---|---:|---:|---:|
| Tree wRFdist | 0.0730 | +0.0141 [−0.0001, +0.0330] | −0.0027 [−0.0068, +0.0019] |
| λ | 9.46% | +2.28 pp [+0.80, +4.22] | +0.34 pp [−0.01, +0.73] |
| μ | 9.25% | +0.38 pp [−0.14, +1.23] | +0.04 pp [−0.01, +0.11] |
| γ | 8.29% | +0.43 pp [−0.07, +1.26] | +0.04 pp [−0.01, +0.10] |
| Average of the three rate errors | 9.00% | +1.03 pp [+0.28, +2.05] | +0.14 pp [+0.02, +0.28] |

The same cutoffs also identify large improvements. Each sampler reduced wRFdist by more than 0.05 on six of these 137 datasets. Neither reduced an individual rate error by more than 10 pp on this subset. Both did so on all 13 flagged fixed fits.

Requiring both sampled fits to pass as well left 102 datasets. Mean excess λ error fell to 0.66 pp for MCMC and 0.19 pp for MC3. Mean excess error averaged across the three rates fell to 0.22 and 0.07 pp, respectively.

**For these six-cell simulations, MC3 looks worth using when the division mechanism is uncertain and the extra computation is affordable.** Most of the additional downside of ordinary MCMC involved λ or the tree. These empirical frequencies weight the simulation grid equally and cannot give the risk for a specific biological dataset. The original operator provides a baseline. Improved exploration could reduce losses from getting stuck, but model uncertainty can still affect reconstruction even with perfect mixing. The new operator will need its own comparison.

## Parameter shifts and an operator to test

### Error relative to the simulation and shifts between fits

For each of the 487 complete fixed comparisons we computed 100 × (posterior median / simulated value − 1) for each rate and error parameter. The table gives the median signed error in λ, in percent. A positive entry means overestimation. We excluded stem length and population size from truth-relative errors because we lacked a comparable per-dataset stem truth and an established mapping from the exported population input to the fitted coalescent scale.

| Truth | Fit C | Fit D | Fit S | Fit B |
|---|---:|---:|---:|---:|
| C | −2.3 | −4.9 | −6.9 | −14.7 |
| D | +3.1 | −1.1 | −5.1 | −12.4 |
| S | +9.5 | +4.6 | −2.2 | −9.1 |
| B | +34.3 | +32.0 | +24.6 | +6.3 |

The paired change on the **same dataset** is more directly relevant to an operator. Across all 487, the median relative change in λ was −3.40% from C to D, −4.24% from D to S and −9.04% from S to B. We then restricted the 412 common datasets to those with a gap of at most ln(10) between the two best SS scores. This exploratory cutoff retains 210 cases in which the runner-up has at least one tenth of the leader's estimated support under equal priors. We compared those two fixed fits in the indicated direction, independent of which won. The table summarizes within-dataset changes by their median. Percentages use the first fit as denominator.

| Fit change | Datasets | λ change | Stem change in years | Population change | λ decreased |
|---|---:|---:|---:|---:|---:|
| C → D | 96 | −3.22% | +0.230 | −4.53% | 96 |
| D → S | 72 | −4.35% | +0.287 | −4.64% | 72 |
| S → B | 23 | −7.69% | −0.283 | +2.80% | 22 |
| C → S | 11 | −5.02% | +0.425 | −4.83% | 11 |
| D → B | 7 | −2.56% | −0.102 | +0.83% | 6 |
| C → B | 1 | −3.19% | +0.061 | −1.86% | 1 |

For all 168 C → D and D → S comparisons, λ and coalescent population size decreased and the stem length increased. The origin is fixed at 45 years, so a longer stem implies a younger root. The median absolute λ shift divided by the mean width of the two 95% highest-density intervals was 0.120 for C → D and 0.158 for D → S. The corresponding population shifts were only 0.021 for both pairs. The λ intervals overlapped in every close pair. Median changes in μ and γ were at most 0.10% for C → D and D → S. These results give λ and node times priority over population size, μ, γ or observation parameters.

The sampled estimates shifted in the same direction. For simulated C called D, the model-averaged median λ was 3.52% below the fixed C median for MCMC (28 cases) and 3.20% below for MC3 (25). For simulated S called D, λ was 3.37% higher for MCMC (7) and 3.38% higher for MC3 (9) than in the fixed S fits. Grouping by the winning model gives associations. The model-averaged medians cannot recover the joint distribution conditional on each selector value.

### Initial experiment at conditional modes

The initial experiment asked whether changing several coordinates with the selector places a proposal in a higher-density region of the destination model. The original local XMLs covered simulated D and S. Among the 168 close C/D or D/S comparisons above, 108 had these inputs, spanning 40 rate settings. This selected the **fitted pair** by SS proximity and the **simulated model** by data availability. The archived XMLs now allow a separate experiment on posterior draws from all 168 datasets.

For each dataset we took the MC3 maximum clade credibility tree and held its topology fixed. We held μ, γ, δ, η, κ and coalescent population size N at their MC3 marginal medians. We initialized both candidate models at the same tree and λ. These are constructed summary states. The coordinates need not have occurred together in the chain.

The [Java probe](../../simulate/analysisScripts/divisionModelComparison/DivisionModelProbe.java) evaluates PHYFUM's `ModelAveragingCenancestorTreeLikelihood` on the original AF sequences with 28 states, a unit clock, unnormalized rates, equal weights on the two extreme ancestral states and a fixed origin of 45 years. It optimizes λ and four internal heights separately for each model by Nelder–Mead. With ordered heights t₁ through t₄ from youngest to oldest, the part of the log target that varies is

$$
Q = \log L - \lambda^2/2 - (4t_1+3t_2+2t_3+t_4)/N .
$$

The terms follow from the unit half-normal prior on λ and the constant-population coalescent with five contemporaneous tips. The successive hazards are 10/N, 6/N, 3/N and 1/N. The uniform stem prior is constant on its support. We assumed equal selector priors. The optimizer estimates local conditional modes. No evaluated proposal had a higher target density than the fitted destination mode. At the constructed starting states the log likelihood was 0.68–5.17 units above the exported MC3 median, a scale check only.

#### Reversible proposal

For each held-out dataset, calibration excluded **every** replicate and simulated model sharing its (λ, μ, γ) setting. From the other close fixed fits for the same ordered pair A → B, we took

$$
k = \exp\{\operatorname{median}[\log(\lambda_B/\lambda_A)]\},\qquad
b = \operatorname{median}[(s_B-s_A)\sqrt{\lambda_A\lambda_B}],
$$

where s is stem length and the input values are fixed-fit posterior medians. The training sets contained 91–95 cases for C → D and 67–71 for D → S. Typical (k, b) values across held-out fits were (0.968, 0.233) and (0.956, 0.303), respectively. The proposed joint change is

$$
\lambda' = k\lambda,\qquad h_i' = h_i - b/\sqrt{\lambda\lambda'} .
$$

The reverse uses 1/k and −b. Translating all internal heights preserves internal branch durations while changing the pendant branches and the stem. PHYFUM derives the stem from the root under `heightRules`. Reject a nonpositive branch or a root outside the origin. With fixed calibration and symmetric pair selection, the Jacobian is triangular with determinant k. Add log k to the target difference, including the reverse sign on reversal. An implementation with unequal proposal probabilities would also need the reverse-to-forward selection probability ratio.

Every alternative changes the selector. To move only λ with it, set b = 0. For the height shift alone, set k = 1. For λ and root, use both calibrated values and shift just the oldest node. The selector alone keeps all continuous coordinates fixed.

#### Results at the two source modes

We evaluated both directions from their respective conditional optima. Entries are median gains over changing only the selector in the log Metropolis–Hastings ratio **before** truncating at zero. The two directions for a dataset are paired.

| Fitted pair | Datasets | Directions | λ only | λ and root | All heights | λ and all heights | Joint better in both directions |
|---|---:|---:|---:|---:|---:|---:|---:|
| C ↔ D | 45 | 90 | +0.740 | +0.751 | +3.524 | +3.840 | 45/45 |
| D ↔ S | 63 | 126 | +0.594 | +0.612 | +2.567 | +3.023 | 62/63 |
| **Combined** | **108** | **216** | **+0.668** | **+0.660** | **+2.836** | **+3.370** | **107/108** |

The fitted λ was lower in the forward direction in all 108 datasets. All four nodes were younger in 106. Moving all heights improved the log ratio in 216/216 directions. Adding λ beat the selector alone in 214/216 and the heights-only move in 202/216. The median paired increment over heights alone was 0.354. Ratios below −3 on the log scale fell from 121 to 8 with the joint move. One root-only adjustment with λ crossed a tree bound and counted as a rejection. All joint proposals stayed within bounds at these modes.

The two adverse directions came from one Split-double simulation at λ = 1, μ = 0.1, γ = 0.125, replicate 3. The joint proposal should be tested alongside the simpler height translation and the existing selector move. Keep a route to all four models. The S → B stem shift has the opposite sign, so the C/D and D/S calibration should not be transferred to Budding.

The experiment tests local geometry under a selected topology, parameter values and competing pair. It does not estimate an acceptance rate, the frequency of visits to these regions or the accuracy gain achievable by an operator. A better proposal should help a finite chain explore the same posterior. It cannot remove ambiguity when two models have similar support.

## Testing the proposal on fixed-model posterior draws

Conditional on a selector value, a model-averaging chain targets the corresponding fixed-model posterior if both use the same likelihood and parameter priors. This lets us test a proposed transition from the available fixed-fit draws. It does require adequate exploration of the source fits, which the Cloning conflict shows can fail even with good diagnostics.

We included the 96 C/D and 72 D/S close comparisons, covering 45 generating rate triples. Cloning generated 58 of the datasets, Double-split 59, Split-double 49 and Budding two. For each source fit we used the reference chain-selection files where available and otherwise used all matching seeds. We verified that the pooled retained λ median reproduced the corresponding Figure 3 export. Within each chain we checked the entire ordered state vector against the tree trace and used the same row for both. We translated the five tips through each tree file's taxon map.

After the 10% cutoff, we divided each retained chain into 24 consecutive strata of equal size up to rounding and selected one row uniformly per stratum. The **21,960 states from 915 chains** each carry their own topology, four internal heights, rates, observation parameters and population size. Calibration still excluded every dataset at the test rate triple. Each candidate began at exactly the same source state and changed the selector to the other member of the pair.

For every draw we computed the probability of accepting that particular proposal in a cold chain, α = exp(min(0, log ratio)), including the rate Jacobian where applicable. Invalid trees contributed zero. We averaged probabilities within chain, then equally across chains for a direction, the two directions for a dataset and datasets for the overall comparison. The reported means condition on proposing the specific change. They exclude proposals that redraw the current model, selection of other destinations and MC3 temperature swaps.

### Which coordinates help?

| Pair | Datasets | Selector alone | + λ | + λ and root | + all heights | + λ and all heights | Joint beats selector in both directions |
|---|---:|---:|---:|---:|---:|---:|---:|
| C ↔ D | 96 | 17.4% | 21.5% | 21.3% | 56.4% | **66.9%** | 96/96 |
| D ↔ S | 72 | 23.8% | 27.1% | 26.9% | 56.2% | **64.7%** | 70/72 |
| **Combined** | **168** | **20.1%** | **23.9%** | **23.7%** | **56.3%** | **66.0%** | **166/168** |

![Acceptance probabilities for five proposed moves in the two fitted pairs](division-model-acceptance.png)

*Each dot represents one dataset, averaging the two directions. Diamonds and labels give the mean across datasets. Vertical jitter separates overlapping points.*

Translating all internal heights provided most of the improvement. **The height shift alone beat the selector alone in all 336 directions.** Adjusting just the root with λ performed about as well as adjusting λ alone. The joint move increased mean acceptance by **45.9 percentage points** over changing only the selector and by **9.7 points** over shifting all heights with the selector. Even if we take the less favorable of the two directions for each dataset and each move, the mean rose from 14.7% to 46.4%. The joint move beat heights alone on 158 datasets after averaging directions, and on 150 in both directions.

Both exceptions to the improvement over the selector were D/S comparisons at λ = 1, μ = 0.1, γ = 0.125, replicate 3. For simulated Budding, the selector, heights and joint moves gave 74.1%, 81.9% and 35.6%. For simulated Split-double they gave 53.7%, 81.7% and 43.0%. In both, a fixed λ adjustment hurt performance. These were the only two close D/S cases at the highest relative methylation rate. This supports testing a mixture that also allows the height shift without changing λ. A separate route to all four models remains necessary.

To assess sensitivity to the simulation grid, we resampled the 45 rate triples with replacement 2,000 times. We kept all replicates and generating models at a sampled triple together and held the fitted proposals fixed. The central 95% of mean gains spanned 43.2–48.4 points over the selector alone and 7.8–11.4 over the height shift. These ranges describe the selected grid and omit uncertainty about the calibration and the quality of the fixed fits.

### Numerical checks

We recomputed every source log likelihood before interpreting the ratios. Fourteen of 21,960 absolute differences exceeded the initial 10⁻⁵ tolerance. The largest was 0.000168. We retained the first evaluations with a 0.001 upper limit and required every flagged draw to pass 10⁻⁵ on a second evaluation using the original parameter strings from the log. The largest difference then fell below 1.4 × 10⁻⁷ for those 14 draws. The largest change in any individual acceptance probability was under 0.0122 percentage points. Dropping all 14 changed the selector, all-height and joint means by less than 0.002 points each. Using odd and even time strata separately gave joint means of 65.9% and 66.1%.

We checked the varying prior terms, height constraints and algebraic inverse on every draw. The λ and root proposal crossed a tree bound 174 times, the all-height shift 20 times and the full joint move 25 times. In a separate check we reconstructed two valid joint proposals per direction by changing the pendant branches in `ape` and replayed the reverse moves in new JVMs. The forward and reverse log ratios summed to zero within 6 × 10⁻¹⁰ for all eight.

### What happens when the sampling runs visit both models?

In the 96 close C/D comparisons both independent seeds recorded both models on 93 MCMC and 95 MC3 datasets. Both seeds did so on all 72 D/S datasets with either sampler. Counting adjacent changes **between the designated models** in either direction, the medians per dataset were 206.5 and 193 for C/D and 288 and 296 for D/S, respectively. We excluded transitions involving a third model from these counts.

To check the direction and size of the predicted shifts, we restricted each pair to datasets where both seeds of **both samplers** visited both models. We pooled retained draws by selector within each sampler. For each dataset we substituted the conditional medians of λ and stem length into the same formulas for $k$ and $b$ as in the fixed fits. The table compares medians across datasets. The fixed column gives the previous calibration restricted to this matched set.

| Pair | Datasets | Fixed (k, b) | Sampled MCMC (k, b) | Sampled MC3 (k, b) |
|---|---:|---:|---:|---:|
| C → D | 93 | (0.968, 0.233) | (0.972, 0.243) | (0.971, 0.234) |
| D → S | 72 | (0.956, 0.303) | (0.958, 0.309) | (0.959, 0.309) |

Requiring 100 recorded draws per model in every seed retained 92 and 71 datasets. No median changed by more than 0.001. The sampled conditional distributions support the scale and sign of the shifts inferred from the fixed fits. These are differences between visited regions. They do not describe the change in a single accepted step.

### Weighting the fixed-fit proposals by sampled frequencies

We also weighted the two directions by each sampler's pooled frequency of the source model, renormalized within the pair. We still weighted datasets equally. With MCMC frequencies the selector, heights and joint means were 17.8%, 48.3% and 56.8%. With MC3 frequencies they were 17.9%, 48.0% and 56.5%. The advantage persists when starting more often from the dominant model. Both projections use the same fixed-model draws, so their small difference comes entirely from the weights.

### Could the move help with severe disagreements?

None of the seven exclusive conflicts entered the close-pair analysis. Four involved C and D, so we tested them separately with the same calibration rule, excluding each test rate triple from training. The three remaining conflicts involved Budding, for which we have no calibrated move. The four comparisons contributed 480 further draws from 20 fixed-model chains. The table shows proposals **from the model MCMC favored to the one MC3 favored**. Each row starts from the corresponding fixed fit. In all four cases the destination was also the generating model.

| Case | Change | Source draws | Selector alone | + all heights | + λ and all heights |
|---|---|---:|---:|---:|---:|
| 1 | D → C | 48 | <10⁻⁹% | 100.0% | **100.0%** |
| 2 | D → C | 48 | <10⁻⁹% | 15.2% | **38.1%** |
| 3 | C → D | 72 | <10⁻⁹% | 49.6% | **77.5%** |
| 6 | D → C | 48 | <10⁻⁹% | 51.3% | **68.7%** |

These four cases give the clearest reason to try the operator. A direct selector change had negligible predicted acceptance in every case. Moving the internal nodes made the change plausible, and changing λ helped further in three. For all nine source chains in the table, median λ was within 1% and median log likelihood within 0.17 units of the corresponding MCMC summary. We checked these projections directly on sampled states below.

The reverse joint probabilities averaged below 0.003% in each case. Interpret the first row with particular care. All 72 reverse starting draws came from the poorly explored fixed Cloning region described above. The proposed shift crossed a tree bound for every one. They tell us little about the reverse move from the high-likelihood MC3 region. We passed the original log parameter strings to the evaluator for all four conflicts because that Cloning fit was sensitive to decimal conversion. All 480 source log likelihoods agreed within 2.2 × 10⁻⁶. Two auxiliary proposals (λ alone and λ with the root) produced undefined scores on eight of those Cloning draws. We omitted both auxiliary comparisons throughout this separate test. The three reported moves had defined scores or an explicit tree-bound rejection on every draw.

### Small replay from the sampled states

For the four C/D conflicts we repeated the existing test from **actual sampled states**. We took eight stratified draws from each of the 16 chains, including the tree at the same row and the original parameter strings. We kept the earlier calibration and evaluated 128 source states. The largest source log likelihood discrepancy was below $2\times10^{-6}$. We averaged the conditional acceptance probabilities over draws and seeds and kept the two directions separate.

| Case | MCMC → MC3 model | Selector alone | + all heights | + λ and all heights | Reverse joint from MC3 |
|---|---|---:|---:|---:|---:|
| 1 | D → C | <10⁻⁹% | 100.0% | 100.0% | <0.001% |
| 2 | D → C | <10⁻⁹% | 7.9% | 41.0% | <0.001% |
| 3 | C → D | <10⁻⁹% | 37.4% | 67.6% | <0.001% |
| 6 | D → C | <10⁻⁹% | 47.8% | 69.8% | <0.001% |

The direction of the result agrees with the fixed draws, including case 1, where the reverse now starts from the high-likelihood MC3 region. Six joint proposals crossed a tree bound and contributed zero. Each cell uses just 16 draws. We used this as a check of the existing proposal and did no further tuning. None of these runs used the proposed operator.

## Predicting the joint move at a different stem-cell count

**Can we predict the change in λ and tree heights from S?** The replacement process depends on both λ and S. Division also changes how many parental lineages survive. Both effects get smaller as S increases at fixed λ. We compared them using the ancestry of two distinct stem cells sampled from one daughter crypt. This gives an exact calculation for that pair and a testable approximation for the operator.

### A pair of stem cells along a branch

In the equations S is the stem-cell count. In model pairs such as D/S, the code S denotes Split-double. Under the [unnormalized PHYFUM generator](../../src/dr/evomodel/substmodel/FlipFlopModel.java), a cell copies another cell at rate λ and its source is uniform among the other S − 1 cells. Looking backwards, either member of a pair can be the copy of the other. The rate at which the pair first shares an ancestor is therefore

$$
\rho=\frac{2\lambda}{S-1},\qquad
P(\text{still distinct after time }t)=e^{-\rho t}.
$$

Replacement by a third cell changes the identity of a lineage but leaves two distinct lineages with the same instantaneous coalescence rate. This is a pairwise measure of the loss of diversity during a sweep. It differs from the time to fixation of an entire niche. Methylation changes affect the observed states and leave this ancestry calculation unchanged.

### A pair at division

Let $n_i$ be the number of descendants of parental cell $i$ in the selected daughter immediately after division. We can count ordered pairs of distinct cells. There are $S(S-1)$ choices, of which $\sum_i n_i(n_i-1)$ share a parent. Write $q_M$ for the expected fraction sharing a parent under division model $M$, averaging over the two daughters.

| Model | Calculation | $q_M$ |
|---|---|---:|
| Cloning | Each parent contributes one copy per daughter. | $0$ |
| [Double-split](../../src/dr/evomodel/treelikelihood/FissionCenancestorLikelihoodCore.java) | Each parent doubles before the random partition. Given the first cell, exactly one of the other $2S-1$ cells in the doubled pool is its twin. | $1/(2S-1)$ |
| [Split-double](../../src/dr/evomodel/treelikelihood/SplitFissionCenancestorLikelihoodCore.java), even S | Each daughter has $S/2$ parents contributing two copies each. Each first cell has one twin among its $S-1$ possible partners. | $1/(S-1)$ |
| Split-double, odd S | The two daughters start with unequal shares, double, then lose or gain one cell to reach S. | $(S+1)/[S(S-1)]$ |

For odd S, the larger side has one singleton and $(S-1)/2$ pairs after losing one copy. It contributes $S-1$ ordered pairs with the same parent. The smaller side has one triplet and $(S-3)/2$ pairs after duplicating one extra cell. It contributes $6+(S-3)=S+3$. Averaging gives $S+1$ pairs. At S = 3 the two offspring count patterns are $(2,1)$ and $(3)$, with probabilities of common parentage $1/3$ and $1$. Their mean is **2/3**.

We checked these probabilities against the actual pruning kernels. We marked one parental cell as hemimethylated, set the other cells to unmethylated and used identity transition matrices. If a daughter contains $j$ marked copies, its contribution is $j(j-1)/[S(S-1)]$. Summing over possible daughter states and multiplying by S possible marked parents recovered the three probabilities to within $10^{-12}$ at S = 3.

### From pair ancestry to the height shift

Survival through a branch and one division has probability $e^{-\rho t}(1-q_M)$. Suppose the proposed destination B loses more lineages at division than the source A. Holding λ fixed, we can compensate by shortening the branch by $\Delta t$. Equating the two survival probabilities gives

$$
e^{-\rho t}(1-q_A)=e^{-\rho(t-\Delta t)}(1-q_B)
\quad\Longrightarrow\quad
\Delta t=\frac{b_{AB}(S)}{\lambda},
\qquad
b_{AB}(S)=\frac{S-1}{2}\log\frac{1-q_A}{1-q_B}.
$$

The quantity $b_{AB}$ is the additional loss of pair diversity at a division expressed in units of λ times branch duration. With λ unchanged, translating all internal heights down by $b_{AB}/\lambda$ shortens each terminal branch by this amount. Once λ also changes, we use the geometric mean $\sqrt{\lambda\lambda'}$ in the denominator as in the reversible proposal above. This is a symmetric extension of the one-branch calculation.

| Stem cells | $b$ for Cloning → Double-split | $b$ for Double-split → Split-double |
|---:|---:|---:|
| 3 | 0.223 | 0.875 |
| 4 | 0.231 | 0.377 |
| 5 | 0.236 | 0.478 |
| 6 | 0.238 | 0.320 |
| 8 | 0.241 | 0.298 |
| 12 | 0.244 | 0.280 |
| Large-S limit | 0.250 | 0.250 |
| Six-cell empirical calibration | 0.233 | 0.303 |

For large S, the difference in $q$ between either pair of neighboring models is about $1/(2S)$. Using $\log(1-q)\approx -q$ cancels the leading S dependence against $(S-1)/2$. The finite-S correction is largest for the odd split at S = 3. The close agreement at S = 6 motivated the test below. We had already seen those empirical estimates when we developed the argument.

### From pair ancestry to a λ multiplier

For a path of fixed total duration $T$ that crosses $d$ divisions, the probability of keeping the two lineages distinct all the way back is $e^{-2\lambda T/(S-1)}(1-q_M)^d$. A translation of all node heights leaves the duration from the 45-year origin to the tips unchanged. Equating the log probabilities for two models gives

$$
-\frac{2\lambda T}{S-1}+d\log(1-q_A)
=-\frac{2\lambda' T}{S-1}+d\log(1-q_B),
$$

$$
\lambda'=\lambda-\frac{d\,b_{AB}(S)}{T},
\qquad
k_{\mathrm{path}}=\frac{\lambda'}{\lambda}
=1-\frac{d\,b_{AB}(S)}{\lambda T}.
$$

We tested two ways to use this expression.

1. **Direct path calculation.** We counted the divisions on each of the five paths, including the root, and used their mean for $d$. This matches the mean log survival across paths. At $T=45$ the rate change is additive. The reverse adds back the same amount because topology is unchanged. The Jacobian is one. A nonpositive proposed rate or invalid tree gives zero acceptance.
2. **Transfer of the six-cell calibration.** If the effective $d/(\lambda T)$ is comparable across experiments, the fractional reduction in λ should scale with the theoretical $b$. We therefore fixed the six-cell multipliers at 0.968 and 0.956 and predicted

$$
k_{\mathrm{pred}}(S)=1-[1-k(6)]\frac{b_{AB}(S)}{b_{AB}(6)}.
$$

The denominator here is the **theoretical** six-cell coefficient. At three cells the probabilities of staying distinct at division are 1 for Cloning, 4/5 for Double-split and 1/3 for Split-double. For C → D this gives $b=\log(5/4)$ and $k_{\mathrm{pred}}=1-0.032\log(5/4)/[2.5\log(11/10)]\approx0.970$. For D → S it gives $b=\log(12/5)$ and $k_{\mathrm{pred}}=1-0.044\log(12/5)/[2.5\log(25/22)]\approx0.879$. This version has a fixed multiplier for each pair and S. The reverse uses its reciprocal and the log ratio includes the log Jacobian as before.

Neither calculation determines the optimal proposal for the full likelihood. Within-daughter ancestry captures only one feature of division. For example, a cell from each of the two daughters can share a parent under Double-split, whereas Split-double assigns disjoint sets of parents to the daughters. The pair calculation also omits when methylation changes arose, the distribution of tip measurements and the priors on rate and tree times. The ancestry calculation alone gives no reason to expect the same multiplier across different branch lengths and switching rates.

## Testing the predictions with three stem cells

**The multiplier transferred well for Cloning → Double-split. For Double-split → Split-double the predicted changes in both λ and height were too large.** This comparison holds out all S = 3 data from the two proposed scaling rules. It uses the original fixed-model runs, independently of the three-cell comparison of MCMC with MC3 above.

### Which comparisons were possible?

We matched fixed fits by the generating model and the same eleven simulation fields as for S = 6. We retained three-cell datasets for this test and applied the same convergence thresholds. Our **primary** comparison required all four fits to pass, the two models under test to rank first and second by stepping-stone evidence and their log evidence gap to be at most ln(10). Only fixed runs are available at S = 3, so there was no additional sampled-model screen.

For a **wider** comparison, we required both tested fits to pass and their gap to be at most ln(10), regardless of the rank or availability of the other fits. This includes the primary cases. Two models that both have little support can be close by this definition.

| Pair | Matched | Both fits pass | Wider close pairs | Primary close pairs | Generating models in primary set |
|---|---:|---:|---:|---:|---|
| Cloning / Double-split | 450 | 450 | 341 | 84 | 72 Cloning, 12 Budding |
| Double-split / Split-double | 300 | 275 | 40 | 11 | 3 Cloning, 8 Budding |

The archive lacks S = 3 Split-double fits for data generated by Double-split and Double-split fits for data generated by Split-double. This prevents a direct test of **D ↔ S on data generated by either D or S**. It also excludes simulated D from the primary C/D comparison. The wider C/D set adds 122 simulated D cases. The two wider comparisons cover 342 distinct datasets, with 39 contributing both pairs. We report the pairs separately.

### Did the fixed fits move as predicted?

For each comparison A → B we computed $k_{\mathrm{obs}}=\tilde\lambda_B/\tilde\lambda_A$ and $b_{\mathrm{obs}}=(\tilde s_B-\tilde s_A)\sqrt{\tilde\lambda_A\tilde\lambda_B}$ from the two posterior medians of λ and stem length $s$. These describe typical shifts between fits. We tested the effect on acceptance separately.

| Primary comparison | Predicted k | Observed k, median (middle 50%) | Predicted b | Observed b, median (middle 50%) |
|---|---:|---:|---:|---:|
| C → D | 0.970 | 0.968 (0.949–0.976) | 0.223 | 0.152 (0.135–0.169) |
| D → S | 0.879 | 0.984 (0.906–0.992) | 0.875 | 0.249 (0.218–0.319) |

For C → D, λ fell in 82/84 cases and the stem length increased in 83/84. The predicted k was close to the median, but the unchanged six-cell k of 0.968 was equally close. Median absolute errors were 0.0123 and 0.0125, respectively. The theoretical height coefficient was about 47% larger than the observed median.

For D → S, λ fell and stem length increased in all 11 cases. The predicted 12.1% reduction in λ exceeded the observed median reduction of 1.6%. The median absolute error in k was 0.105, compared with 0.037 using the six-cell multiplier. The predicted height coefficient was 3.5 times the observed median and exceeded all 11 estimates. The wider set gave similar median $(k,b)$ values of (0.970, 0.152) for C → D and (0.963, 0.241) for D → S.

The direct path formula implied median multipliers of 0.987 for C → D and 0.953 for D → S. For this summary we used the mean path depth across draws of the source fit and its median λ. The actual proposal below uses the depth and λ of each draw.

The derivation concerns a daughter branch, whereas the six-cell calibration used the stem. As a direct check, we matched the five tips by name across fits, allowing the topology to change. At each tip we subtracted the median terminal length under B from that under A, using the sampled trees described below. We multiplied by the geometric mean of the two fitted λ medians and took the median across tips for each dataset. The resulting coefficients had medians of **0.158 for C → D and 0.321 for D → S** in the primary set. The theory overestimated the shift in 78/84 and 11/11 cases, respectively. All 40 D/S comparisons in the wider set also fell below the prediction of 0.875.

The qualification about **close** fits matters. In the 235 passing D/S comparisons outside the evidence cutoff, median k was 0.029, median b was 3.16 and the median absolute log evidence gap was 277.3. The median stem length was 17.6 years for D and 42.2 for S, close to the 45-year limit in the latter. A single small adjustment cannot describe both this group and the competitive fits. The summaries alone cannot establish whether such distant fits explored the relevant posterior regions.

### Did the proposed moves land in well-supported states?

We sampled 24 draws per retained chain using the same stratification, burn-in, chain selection and tree matching as for S = 6. Each model used the ten states for S = 3. We evaluated all candidates from the same source draw with the original logged parameter strings. We used equal weights for chains within a direction, directions within a dataset and datasets within a pair. Invalid proposals contributed zero.

The primary set contributed 11,136 evaluations per candidate. The wider set, including the primary set, covered 49 generating rate triples and contributed 41,832 evaluations per candidate. We counted a chain again when it supplied draws for both model pairs. The 1,665 distinct chain logs reproduced the pooled λ and stem medians of all 723 fixed fits to within $10^{-12}$. The largest absolute difference between the recomputed and logged source log likelihoods was $1.62\times10^{-9}$ in the primary set and $4.81\times10^{-7}$ in the wider set.

As a benchmark we also estimated the two coefficients from the **other S = 3 rate settings**. We trained on primary comparisons of the same pair, excluding every replicate and generating model at the test triple. For each primary case that left 80–83 C/D or 10 D/S training cases. This calibration measures how much the proposal could improve with three-cell data. It is separate from the predictions made with six-cell coefficients.

| Mean conditional acceptance in the primary set | C ↔ D, 84 datasets | D ↔ S, 11 datasets |
|---|---:|---:|
| Selector alone | 41.0% | 48.3% |
| Both S = 6 coefficients unchanged | 63.4% | 59.6% |
| Direct additive path change and theoretical height shift | 65.7% | 18.3% |
| Predicted multiplier and theoretical height shift | **65.5%** | **15.3%** |
| Both coefficients estimated from other S = 3 settings | 71.1% | 60.8% |

For C ↔ D the predicted joint move beat the selector in both directions on 73/84 datasets. It improved the dataset mean over the original six-cell move in 82/84 cases. For D ↔ S the original six-cell proposal beat the prediction in **both directions in every case**. Tree bounds account for only 4 of 1,056 attempted D/S changes and 51 of 10,080 C/D changes under the prediction.

![Mean conditional acceptance for combinations of rate and height adjustments at three stem cells](division-model-size-transfer.png)

*Every cell includes a model change. Read across a row to change only the height coefficient and down a column to change only the λ multiplier. “Theory” uses the coalescence calculation. “S = 3 fit” uses the height coefficient estimated from other rate settings. The bottom left cell of each panel is the proposed transfer and the center is the original six-cell proposal.*

For C ↔ D, reducing the height coefficient to the three-cell estimate raised acceptance from 65.5% to 71.3% with the predicted multiplier. At this same height shift, the six-cell multiplier gave 71.2%. Changing how we scale λ had little effect here.

For D ↔ S, keeping λ unchanged with the theoretical height shift still gave just 18.4%. Replacing that shift with the three-cell estimate gave 60.6%. At the latter height shift the predicted multiplier reduced acceptance to 47.9%, while the six-cell multiplier gave 61.6%. The direct path calculation combined with the fitted height shift gave 60.7%. **The height shift accounted for most of the failure. The proposed λ reduction also hurt when we controlled for height.**

We resampled whole rate triples 2,000 times with fixed calibrations. Replacing the six-cell coefficients with the prediction changed mean acceptance by +2.1 percentage points for C/D (central 95% of resampled gains +1.8 to +2.4) and −44.3 points for D/S (−54.8 to −31.8). At the fitted three-cell height shift, changing only the six-cell multiplier to the predicted one gave +0.12 points (−0.03 to +0.29) and −13.7 points (−23.1 to −3.4), respectively. The primary D/S result covers only 11 rate settings.

### Does the conclusion depend on requiring all four fits?

The wider screen gave the same ordering of the four proposals below. Each entry is the mean conditional acceptance across datasets, averaging both directions. The second row isolates the simulations generated by Double-split, which could enter only the wider screen.

| Wider comparison | Datasets | Selector alone | S = 6 coefficients | Predicted coefficients | Estimated from other S = 3 settings |
|---|---:|---:|---:|---:|---:|
| C ↔ D | 341 | 50.2% | 65.8% | 67.5% | 72.1% |
| C ↔ D, generated by D | 122 | 45.1% | 66.2% | 68.0% | 73.1% |
| D ↔ S | 40 | 48.7% | 57.7% | 11.1% | 60.5% |

For C ↔ D the effect of adjusting λ varied with the generating model. At the fitted three-cell height shift, applying the predicted multiplier raised acceptance from 71.0% to 73.3% on data generated by Double-split. It lowered acceptance from 73.6% to 71.7% on data generated by Budding. For D ↔ S the unchanged six-cell proposal beat the extrapolation **in both directions on all 40 datasets**.

### Implications for the operator

For a future S = 3 test in PHYFUM2 we suggest starting a C → D pilot near $k=0.97$ and $b=0.15$. The close fits support a smaller height shift than at six cells. They give little reason to distinguish the predicted multiplier of 0.970 from 0.968. For D → S we suggest testing $b\approx0.25$ with λ unchanged and with $k=0.956$, retaining a selector-only move alongside the joint move. The predicted combination of 0.879 and 0.875 performed poorly even when we relaxed the screen.

The ancestry calculation explains why a large change might seem plausible at three cells. The likelihood replay shows how much that calculation misses for Split-double. Only two stem-cell counts have been examined, and the available D/S cases come from other generating models. These results identify candidates for a pilot. They cannot establish an optimal dependence on S or measure how often an MCMC or MC3 chain would switch models.

## Calibrating all six pairs with every passing fixed fit

**The λ adjustment depends on the pair.** The six-cell multiplier for Cloning → Double-split transferred well. For all three pairs involving Budding, adding the six-cell λ adjustment to the height shift reduced mean acceptance on close three-cell comparisons. The largest apparent changes involved Split-double. A check against the target traces below raises doubt about how well some of those fixed fits explored the posterior.

### Which fits entered the calibration?

We paired the fits on the same simulated dataset using the generating model and all eleven simulation fields. Each fit had to pass the Figure 3 thresholds (maximum available R̂ ≤ 1.05 and minimum available bulk ESS ≥ 200, excluding `PD_treeTopology` and the selector). For a given pair we used **both passing fits regardless of their evidence rank, the other two fits or the sampled-model runs**. Each dataset contributed once per eligible pair. A dataset could therefore contribute to six comparisons. We treated the thresholds as a screen for convergence.

We restored the 22 missing replicate labels from archived filenames after matching all 308 affected parameter records to the joint export, including duplicates. Nineteen fits passed. For the unexported six-cell D fit on D data (λ = 1.25, μ = 0.00443, γ = 0.00493, replicate 1), we recovered all three seeds. We removed the first 10% by state, paired trees and parameters by row, recalculated unrooted RF and weighted RF distances to the simulated tree and recomputed the diagnostics on 9,001 draws per seed. Maximum R̂ was 1.003 and minimum bulk ESS was 1,798.

| Stem cells | Available fixed fits | Passing fits | Datasets with a passing pair | Passing comparisons | With both SS scores |
|---:|---:|---:|---:|---:|---:|
| 6 | 2,400 | 2,300 | 600 | 3,307 | 3,304 |
| 3 | 2,100 | 2,056 | 600 | 2,584 | 2,566 |

The three-cell archive covers 14 of 16 generating/fitted model combinations. The two missing combinations are D fitted as S and S fitted as D. Thus the three-cell D/S comparisons use only data generated by C or B. The recovered six-cell D fit and nine three-cell B fits on S data lacked SS scores. We included them in the calibration and transfer test and kept their evidence gaps unknown. Only the analyses requiring evidence excluded them.

### How well did the six-cell shifts predict three-cell shifts?

We used the reversible transformation above. For each dataset, $k_{\rm obs}$ is the second fitted λ divided by the first and $b_{\rm obs}$ is the increase in stem length multiplied by the geometric mean of the two fitted rates. We used posterior medians for both coordinates. For each ordered pair we fixed $k_6=\exp[\operatorname{median}(\log k_{\rm obs})]$ and $b_6=\operatorname{median}(b_{\rm obs})$ across all eligible six-cell comparisons. The reverse uses $1/k_6$ and $-b_6$. The three-cell medians describe the target fits and played no part in choosing the coefficients.

| Direction | Six-cell n | k₆ | b₆ | Three-cell n | k₃ | b₃ | k error, fold | Absolute b error |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| C → D | 546 | 0.967 | +0.241 | 450 | 0.967 | +0.155 | 1.016 | 0.087 |
| C → S | 509 | 0.928 | +0.553 | 410 | 0.032 | +2.710 | 29.450 | 2.176 |
| C → B | 537 | 0.854 | +0.169 | 596 | 0.916 | +0.051 | 1.088 | 0.127 |
| D → S | 563 | 0.957 | +0.319 | 275 | 0.033 | +2.617 | 28.904 | 2.345 |
| D → B | 591 | 0.875 | −0.038 | 447 | 0.951 | −0.103 | 1.094 | 0.072 |
| S → B | 561 | 0.907 | −0.318 | 406 | 22.978 | −2.224 | 25.762 | 2.016 |

At six cells λ decreased in at least 90% of the comparisons for each direction in the table. The direction of the height shift was less consistent for D → B. Only 343 of 591 comparisons had a shorter stem under Budding, and the middle half of the b estimates spanned −0.157 to +0.094.

For each three-cell comparison we took the larger of $k_{\rm obs}/k_6$ and its reciprocal, then reported the median. A value of one is exact. We also took the median of $|b_{\rm obs}-b_6|$. Both errors are independent of the chosen direction. Matching the generating model, rate setting, replicate and other design fields across cell counts gave similar three-cell multipliers of 0.035, 0.035 and 21.52 for C → S, D → S and S → B. The two sizes have separate simulated datasets even when their design labels match.

**Split-double explains most of the extreme ratios.** At three cells, 265 of 410 passing Split-double fits had posterior median λ below 0.1, compared with 0 of 563 at six cells. Across those 410 fits the median λ was 0.034 and the median stem occupied 40.56 of 45 years. Budding also gave 30 of 596 three-cell fits below 0.1. Neither Cloning nor Double-split gave such a fit at either size. We retained these cases and separated pairs with similar estimated support to see how much they affected the result.

| Three-cell pairs with gap ≤ ln(10) | n | k₃ | b₃ | k error, fold | Absolute b error |
|---|---:|---:|---:|---:|---:|
| C → D | 341 | 0.970 | +0.152 | 1.015 | 0.089 |
| C → S | 59 | 0.954 | +0.383 | 1.051 | 0.183 |
| C → B | 226 | 0.958 | +0.035 | 1.122 | 0.138 |
| D → S | 40 | 0.963 | +0.241 | 1.030 | 0.097 |
| D → B | 189 | 0.973 | −0.106 | 1.112 | 0.073 |
| S → B | 83 | 1.032 | −0.359 | 1.137 | 0.046 |

The predictions still use **all six-cell comparisons**. For close S → B pairs, leaving λ unchanged gave a smaller absolute log error than scaling it by 0.907 on all 83 datasets, while the height coefficient improved upon zero on all 83. Even at six cells the median k for close C → B, D → B and S → B comparisons was 0.945, 0.943 and 0.940. Large-gap comparisons pull the full calibration toward a stronger rate reduction than the close pairs suggest.

### How do rates and evidence relate to k and b?

We used the **simulated** rates to avoid correlating a fitted λ with a ratio that contains it. Within each cell count and pair, we ranked the replacement rate, the joint μ/λ and γ/λ level within λ, and the absolute SS gap. The grid varied μ and γ together, so we cannot attribute their effects separately. We correlated the ranks of each coefficient and predictor after removing the generating model and the other two ranked predictors from both. We repeated the analysis with the signed gap $\Delta=\log Z_2-\log Z_1$ in place of its magnitude. Positive Δ favors the second model. We resampled whole rate triples 1,000 times, retaining all their replicates and generating models. The intervals show sensitivity to the settings represented in the simulation grid.

![Partial rank correlations of k and b with rates and absolute evidence gaps at both cell counts](division-model-pair-effects.png)

**Replacement rate.** At six cells all six multipliers moved closer to one as λ increased from 0.5 to 1.5. Adjusted rank correlations ranged from +0.135 for S → B to +0.364 for C → D. All six central 95% bootstrap intervals lay above zero. The corresponding associations with b were weaker and negative (−0.20 to −0.08). For example, median b for C → B fell from 0.277 to 0.100. The paired μ/λ and γ/λ level correlated negatively with b for C → D and the three Budding comparisons (−0.21 to −0.27), with little association for C → S and D → S (about ±0.02).

**Evidence.** At six cells k was smaller at larger absolute gaps for C → B, D → B and S → B (adjusted correlations −0.36, −0.42 and −0.49). The direction of support mattered. For D → S the correlation with k was +0.11 for the absolute gap and −0.41 for the signed gap. Outside the close band, median k was 0.977 when D was favored and 0.942 when S was favored. For D → B the median b changed sign, from −0.084 when D was favored to +0.139 when B was favored. At three cells the absolute gap correlated strongly with k for C → S and D → S (both −0.84) and S → B (+0.68). The quality of the large-gap fits limits the interpretation of those associations.

**Prediction on held-out settings.** We fitted separate median regressions for log k and b at six cells. The rate terms were $\log_2\lambda$ and $\log_2(\mu/\lambda)$, with the latter representing the paired level. The evidence terms were $\log(1+\max(0,\Delta))$ and $\log(1+\max(0,-\Delta))$ so that the two winners could have different slopes. We used rates alone, evidence alone or both, omitting the generating model. We held out an entire rate triple at a time at six cells and then applied the full six-cell regressions to three cells. For these comparisons we used the same rows with two SS scores for every model, including the constant baseline.

| Direction | Median k at λ = 0.5 → 1.5, six cells | Six-cell error reduction, log k / b | Three-cell error reduction, log k / b |
|---|---:|---:|---:|
| C → D | 0.953 → 0.973 | 9.0% / 14.1% | 13.0% / 0.3% |
| C → S | 0.901 → 0.941 | 6.0% / 11.1% | −1.9% / 0.9% |
| C → B | 0.781 → 0.873 | 20.5% / 14.8% | 33.2% / −32.3% |
| D → S | 0.942 → 0.965 | 5.6% / 1.6% | −2.2% / −0.5% |
| D → B | 0.826 → 0.892 | 21.0% / 9.7% | 41.6% / −31.6% |
| S → B | 0.876 → 0.919 | 16.0% / 6.1% | −9.4% / −19.8% |

The first column of estimates gives unadjusted medians at the endpoints of the rate grid. Error reduction is 100 times one minus the ratio of median absolute errors for the **combined regression** and the constant on the same test cases. Negative values indicate worse prediction. Using rates alone changed the six-cell log k error by amounts ranging from a 1.3% increase for C → S to an 11.1% decrease for D → B. Adding evidence helped predict some six-cell shifts, particularly k for Budding, but transferring those regressions increased b error by about a third for C → B and D → B.

The simulated rates are unknown during inference, and SS gaps would require separate model comparisons. The regressions quantify variation among fits. Substituting a live λ into a fitted multiplier would change the inverse map and the Jacobian. The replay below therefore used only the fixed pair coefficients.

### Three-cell acceptance replay for all six pairs

We sampled up to 20 passing comparisons per pair without replacement in each SS gap band. We used close (gap ≤ ln(10)), intermediate (ln(10) < gap ≤ 10), large (gap > 10) and unknown. Each known band supplied 20 for every pair. C/B and S/B each supplied nine more with unknown gaps. The sample covered **378 pair comparisons on 279 distinct datasets**.

For both directions we used the seeds retained in the fixed-model analysis and checked their pooled λ and stem medians against the exports. From each chain we chose one random draw in each half of the retained trace after 10% burn-in. We paired each draw with its tree by row. On the same 3,238 source states we evaluated three possible proposals with symmetric destination selection and equal model priors. The selector move changed only the model. The height move also translated all internal heights with $k=1$. The joint move used both six-cell coefficients. We included the λ prior, coalescent and log k Jacobian where applicable and gave invalid trees acceptance zero. Each of the two height-changing moves produced 138 invalid proposals. The largest absolute difference between the logged and replayed source log likelihoods was $3.33\times10^{-6}$.

We averaged cold-chain acceptance probabilities within each seed, across seeds, across the two directions and then across datasets within a band. The final column weights each band by its full number of eligible comparisons for that pair. Values are percentages. The close comparisons use 20 datasets per row, so small differences are uncertain.

| Pair | Close, selector | Close, + heights | Close, + heights and λ | Close, joint beats selector in both directions | All bands, selector / + heights / + heights and λ |
|---|---:|---:|---:|---:|---:|
| C ↔ D | 47.8 | 56.9 | 54.1 | 9/20 | 43.3 / 52.9 / 51.4 |
| C ↔ S | 28.6 | 31.4 | 30.1 | 7/20 | 26.4 / 35.7 / 38.1 |
| C ↔ B | 67.9 | 63.2 | 41.9 | 3/20 | 55.3 / 53.1 / 43.6 |
| D ↔ S | 55.6 | 59.3 | 58.7 | 5/20 | 24.3 / 31.3 / 32.6 |
| D ↔ B | 64.7 | 67.0 | 34.1 | 1/20 | 53.9 / 55.3 / 41.3 |
| S ↔ B | 36.6 | 62.6 | 33.1 | 3/20 | 26.5 / 38.9 / 25.8 |

![Three-cell conditional acceptance by proposal, model pair and evidence gap](division-model-pair-replay.png)

**Heights alone gave the largest mean on five of six close comparisons.** For S ↔ B this raised mean acceptance by 26.0 percentage points. Adding the six-cell λ change then cost 29.5 points. For C ↔ B the selector alone did best. The C/D and D/S estimates differ from the earlier three-cell experiment because this replay uses a smaller sample and coefficients calibrated on all passing six-cell pairs.

**A large mean can hide a nearly impossible return.** On the 20 large-gap C/S comparisons, mean joint acceptance was 76.7% from C to S and below $10^{-30}$ in reverse. Within each large-gap pair we also averaged the smaller of the two direction-specific probabilities over datasets. That mean was below $5\times10^{-7}$ for the joint move in all six pairs. Equal weighting of directions describes how the move behaves from the archived states. It does not estimate stationary flow, switching frequency or ESS.

### Did the fixed chains explore the proposed states?

In 31 of 60 large-gap directions into Split-double the joint move had mean acceptance above one half even though SS favored the source. To check the target fits independently of our coefficients, we took the **best log likelihood after changing the selector alone** among the sampled source states and subtracted the highest log likelihood in **all retained rows** of the corresponding fixed target chains. We flagged a difference above 100 natural log units as a descriptive check for extreme discrepancies.

- For large gaps, 52 of the 60 directions into Split-double crossed this threshold (51 of 58 distinct target fits). The median difference across all 60 was +332 log units. Seven of nine directions into Split-double with an unknown gap also crossed it.
- Seven large-gap directions into Budding crossed the threshold. We found none into Cloning or Double-split and none at close or intermediate gaps for any target.
- The 66 flagged directions involved 56 distinct Split-double and six distinct Budding fits. All had posterior median λ below 0.1. We initialized PHYFUM directly under the target model in a fresh replay and reproduced all 66 candidate log likelihoods to within 0.001.

These discrepancies suggest that some chains passed the diagnostics while exploring a region far from much higher likelihoods. A single high-likelihood state cannot establish its posterior mass or the correct marginal likelihood. The comparison calls into question the extreme three-cell multipliers and part of their association with the evidence gap. We kept every passing fit in the requested calibration.

For a three-cell pilot, keep a selector-only operator available for all pairs. Give the height-only variant priority over the transferred joint variant for Split-double/Budding and include a selector-only baseline for Cloning/Budding. For C/D and D/S the smaller height shifts proposed above remain plausible. Before fitting a size rule to the extreme shifts, start independent fixed-model chains both near the archived low-λ states and near the high-likelihood target states identified here. Compare where they settle and whether they mix between regions.

## Next test in PHYFUM2

The three [division-model operator modes](crypt-division-model-averaging.md) now run in PHYFUM. The short integration tests establish that these modes execute. After migration, compare the selector, the height translation and the joint move on matched inputs, holding total switch weight constant before comparing weights. Record proposed and accepted model changes separately from temperature exchanges, including the direction of each change. Compare indicator ESS per CPU-hour, model recovery and severe disagreements, keeping all four models reachable. The archived runs provide a baseline for that experiment.

## Reproduction

### Opening the fixed-fit archive

All fixed-trace drivers accept the inner `divisionModels` directory of an extracted or mounted archive. For an existing copy, set `archive` to that directory. For the six-pair analysis we read the required members from the indexed archive into temporary storage. The drivers also work with the same directory structure exposed by ratarmount. On this Mac the default background mount crashed in the Python child process. The foreground mode succeeded.

To mount a fresh copy, run this in a separate terminal. It prints the assignment for the analysis shell. Leave the foreground process running until the analyses finish.

```bash
study_root="$HOME/Documents/Ciencia/Postdoc/projects/flipFlop"
mount_dir="$(mktemp -d)"
printf 'archive="%s/divisionModels"\n' "$mount_dir"
ratarmount -f -P 4 --index-file "$mount_dir.sqlite" \
    "$study_root/divisionModels/downloadtemp/divisionModels.tar.gz" "$mount_dir"
```

In the analysis shell, use the printed `archive=...` assignment after the mount is ready. When finished with a mount started above, run `ratarmount -u "$(dirname "$archive")"` in that shell.

### Six-pair calibration and small three-cell replay

From the PHYFUM repository root, use the same output directory for the [calibration driver](../../simulate/analysisScripts/divisionModelComparison/runPairCalibration.R) and [replay driver](../../simulate/analysisScripts/divisionModelComparison/runPairReplay.R). The first command reads the detailed exports, SS tables and archived files needed to restore the incomplete six-cell records. The second reads the three-cell alignments, fixed logs, trees and selected seed lists. It evaluates proposals in the Java probe without starting a chain.

```bash
study_root="$HOME/Documents/Ciencia/Postdoc/projects/flipFlop"
results_dir="$(mktemp -d)"
scripts=simulate/analysisScripts/divisionModelComparison
test -d "$archive/data/simulationInfo" &&
    Rscript --vanilla "$scripts/runPairCalibration.R" "$study_root" "$archive" "$results_dir" &&
    Rscript --vanilla "$scripts/runPairReplay.R" "$archive" "$results_dir"
```

The drivers set the random seeds for resampling rate settings, sampling datasets and drawing states. The additional R packages used here were phangorn 2.12.1, quantreg 6.1 and scales 1.4.0. Under `$results_dir/pair-calibration` the main outputs are

| Code | Outputs |
|---|---|
| [Recover and pair fits](../../simulate/analysisScripts/divisionModelComparison/pairInputs.R) | `diagnostics-*.csv` for the missing fit, `fits.csv` with each source, `fit-coverage.csv` and `pairs.csv` including failed pairs |
| [Estimate and transfer coefficients](../../simulate/analysisScripts/divisionModelComparison/pairCalibration.R) | `calibration.csv`, `shifts.csv`, `by-*.csv` grouped by design and evidence, `matched-design.csv`, `test-predictions.csv` and `transfer.csv` |
| Same calibration functions | `marginal-ranks.csv`, `partial-ranks.csv` with bootstrap intervals, `regressions.csv`, `predictions.csv` and `prediction-errors.csv` |
| [Replay and check target scores](../../simulate/analysisScripts/divisionModelComparison/pairReplay.R) | Under `replay/`, `selection.csv`, `draws.csv`, `draw-input.tsv`, `draw-output.tsv`, `replay-checks.csv`, `directions.csv`, `datasets.csv`, `acceptance.csv`, `weighted.csv`, `target-check.csv` and `target-recheck.csv` |
| [Draw both figures](../../simulate/analysisScripts/divisionModelComparison/pairPlots.R) | `division-model-pair-effects.png` and `replay/division-model-pair-replay.png`. Both output directories include `versions.txt`. |

The file `pairs.csv` uses `pass` to identify eligible comparisons. In the replay summaries `bare` changes the selector, `times` also translates all internal heights and `joint` adds λ scaling. Probabilities are on the zero-to-one scale. `target-check.csv` covers all directions. The subset re-evaluated in a fresh process also has input and output tables under `replay/target/`.

We checked all 2,377 previously linked six-cell fits against the earlier analysis. Their diagnostic decisions and SS scores agreed exactly. The 750 three-cell C/D and D/S comparisons also reproduced the earlier diagnostic decisions and both observed shifts. The new replay used 1,404 distinct chain logs from 654 fixed fits, with the same seeds as the archived selections where available.

### Cloning reconstruction accuracy

Run the [Cloning comparison](../../simulate/analysisScripts/divisionModelComparison/runCloningAccuracy.R) independently from the PHYFUM repository root. It reads the existing CSV exports directly. No archive mount, trace processing, distance calculation or PHYFUM run is needed.

```bash
study_root="$HOME/Documents/Ciencia/Postdoc/projects/flipFlop"
results_dir="$(mktemp -d)"
Rscript --vanilla simulate/analysisScripts/divisionModelComparison/runCloningAccuracy.R \
    "$study_root" "$results_dir"
```

The driver uses `divisionModels/analyses/all_Sidentity_Eidentity_{Summary,Detailed}.csv` and the per-run `_summary.csv`, `_detailed.csv` and `_divisionModel.csv` files under `sampleDivisionModelTest/analysis_{MCMC,MC3}/analysis_Sidentity_EdivisionModelAveraged/`. It reads available `_MCC.tree` files only to flag negative edges. The main results use the saved `wRFdist` throughout. The earlier check of the fixed chain lists and means used the mounted archive and is separate from this comparison.

The [reconstruction functions](../../simulate/analysisScripts/divisionModelComparison/reconstruction.R) write the following files under `$results_dir/cloning-accuracy`.

| Files | Contents |
|---|---|
| `scores.csv`, `rates.csv`, `rate-summary.csv` | Per-fit errors and diagnostics, individual estimates and truths, signed errors and sensitivity to posterior medians |
| `paired.csv`, `large-losses.csv` | Each sampled fit beside its fixed reference, including model support and within-dataset changes, and the subset crossing the middle cutoffs |
| `errors.csv`, `tests.csv`, `grid-intervals.csv` | Error distributions, regressions and signed-rank tests, and paired changes resampled by rate triple |
| `risk.csv` | Counts of losses and gains by cutoff, convergence screen, rate group and selector behavior |
| `division-model-cloning-accuracy.png`, `versions.txt` | Paired scatterplots and R session information |

In these files `allPass` requires all three fits to pass. `fixedScreened` requires only fixed Cloning to pass and omits Case 1. `screenedAll` removes Case 1 from `allPass`. A positive `Diff` is an increase in error. `largestIncrease` takes the maximum of the three paired rate changes. `maximumDiff` compares the worst rate errors, which can involve different rates in the two fits.

### Sampled-model trajectories

The [sampled-trace driver](../../simulate/analysisScripts/divisionModelComparison/runSampledTraces.R) is independent of the earlier likelihood experiments. It recreates the reference screens and calibration from the saved study exports, reads the two run archives after extraction and writes to `$results_dir/sampled-traces`. Run the following from the PHYFUM repository root. The two extracted archives together need about 12 GB of scratch space.

```bash
study_root="$HOME/Documents/Ciencia/Postdoc/projects/flipFlop"
results_dir="$(mktemp -d)"
archives="$study_root/divisionModels/downloadtemp"
traces="$(mktemp -d)"
tar -xzf "$archives/runs_MCMC.tar.gz" -C "$traces"
tar -xzf "$archives/runs_MC3.tar.gz" -C "$traces"
Rscript --vanilla simulate/analysisScripts/divisionModelComparison/runSampledTraces.R \
    "$study_root" "$traces" "$results_dir"
```

The three-argument command covers all sampled-trace diagnostics without running the PHYFUM likelihood. To include the 128-state conflict check, set `archive` as described under “Opening the fixed-fit archive” and use this command in place of the last command above.

```bash
Rscript --vanilla simulate/analysisScripts/divisionModelComparison/runSampledTraces.R \
    "$study_root" "$traces" "$results_dir" "$archive"
```

### Earlier summary and fixed-model analyses

To reproduce the original summary comparison and [conditional mode analysis](../../simulate/analysisScripts/divisionModelComparison/run.R), define `study_root` and `results_dir` as above and run

```bash
Rscript --vanilla simulate/analysisScripts/divisionModelComparison/run.R \
    "$study_root" "$results_dir"
```

Then set `archive` as described under “Opening the fixed-fit archive” and run the [trace analysis](../../simulate/analysisScripts/divisionModelComparison/runTraces.R) and the [three-cell prediction test](../../simulate/analysisScripts/divisionModelComparison/runSizeTransfer.R) in the same shell. The trace analysis consumes the summary outputs and writes into `$results_dir/traces`. The prediction test reads the fixed-model inputs directly and writes into `$results_dir/size-transfer`. To repeat only the prediction test, define `study_root`, `archive` and `results_dir` and skip both `run.R` and `runTraces.R`.

```bash
Rscript --vanilla simulate/analysisScripts/divisionModelComparison/runTraces.R \
    "$study_root" "$archive" "$results_dir"
Rscript --vanilla simulate/analysisScripts/divisionModelComparison/runSizeTransfer.R \
    "$study_root" "$archive" "$results_dir"
```

The runs used R 4.6.1, data.table 1.18.6.1, ggplot2 4.0.3, ape 5.8.1, ragg 1.5.2, rstan 2.32.7, ratarmount 1.3.0 and OpenJDK 27.0.1.1. The shell wrapper uses Bash, `split`, `javac` and `java`. It compiles against this checkout's `src` and `lib` and launches up to four separate JVMs with 512 MiB heap limits. The PHYFUM likelihood source was at `36a62fee4e09`. No sampler code was changed.

**Inputs relative to the study root**

- `sampleDivisionModelTest/analysis_MCMC` and `sampleDivisionModelTest/analysis_MC3` each contain `analysis_S<model>_EdivisionModelAveraged/<run>/`. We used `<run>_divisionModel.csv` and `<run>_detailed.csv`, plus `<run>_MCC.tree` for the MC3 probe.
- Extracted `divisionModels/downloadtemp/runs_{MCMC,MC3}.tar.gz` files contain `runs_<method>/runs_S<simulation>_EdivisionModelAveraged/{666,999}/` with paired `.log` and `.trees` files. We used the sibling `ologs/flipflopbeast_*.out` job files and the ordinary MCMC `.ops` files. The archive includes some failed TreeAnnotator calls after sampling. We used the complete tree histories for all topology and height calculations in this comparison.
- `divisionModels/analyses/` contains `all_S<simulation>_E<fit>_Detailed.csv`, `all_S<simulation>_E<fit>_Summary.csv` and `mle_S<simulation>_E<fit>.csv` for each of the 16 combinations.
- `divisionModels/simulatedData/{fission,split}/<simulation>/<simulation>.6cells.xml` supplies the alignments for the conditional probe.
- Within the mounted archive, `divisionModels/runs_S<simulation>_E<fit>/<seed>/` contains fixed-model logs and trees. We used `data/xml_S<simulation>_Eidentity/` for the common alignment of each dataset at either stem-cell count and `analysis_*_ChainPick/` for retained seed lists. Only the three-cell mixing comparison pairs `runs_S{identity,split}_Esplit` with `alt/runs_S{identity,split}_Esplit_mc3`, including their `ologs` job outputs and corresponding `analysis_` folders.

| Reusable code | Main output files |
|---|---|
| [Read and validate exports](../../simulate/analysisScripts/divisionModelComparison/readRuns.R) | `fixed-inputs.csv`, `fixed-scores.csv`, `posterior-counts.csv` |
| [Compare fits and samplers](../../simulate/analysisScripts/divisionModelComparison/compare.R) | `runs.csv`, `diagnostics.csv`, `paired-outcomes.csv`, `parameter-diagnostics.csv`, `without-RF.csv`, `rate-grid.csv`, `rate-levels.csv` |
| Same comparison functions | `confusion.csv`, `matched-calls.csv`, `agreement.csv`, `accuracy-subsets.csv`, `opposite-models.csv`, `opposite-fixed.csv` |
| Same parameter functions | `fixed-comparisons.csv`, `fixed-bias.csv`, `sampled-bias.csv`, `parameter-shifts.csv` |
| [Recreate figures](../../simulate/analysisScripts/divisionModelComparison/plots.R) | `division-model-accuracy.png` and `division-model-diagnostics.png` |
| [Calibrate and summarize](../../simulate/analysisScripts/divisionModelComparison/probe.R) and [run the Java probe](../../simulate/analysisScripts/divisionModelComparison/profile.sh) | `calibration.csv`, `probe-input.tsv`, `probe-output.tsv`, `probe-directions.csv`, `probe-pairs.csv` and `probe-summary.csv` |
| [Check switching bounds and fixed-model mixing](../../simulate/analysisScripts/divisionModelComparison/fixedMixing.R) | `switch-bounds.csv`, `switch-summary.csv`, `pair-visits.csv`, `pair-visit-summary.csv` and `three-cell-*.csv` |
| [Match draws and trees](../../simulate/analysisScripts/divisionModelComparison/traceInputs.R) | `trace-calibration.csv`, `draws.csv`, `draw-input.tsv` and `state-input.tsv` |
| [Audit replay and summarize proposals](../../simulate/analysisScripts/divisionModelComparison/traceScores.R) | `conflict-*.csv`, `replay-checks.csv`, `precision-checks.csv`, `reverse-checks.csv`, `acceptance-*.csv`, `draw-output.tsv`, `state-output.tsv` and `division-model-acceptance.png` |
| [Derive and test size-dependent coefficients](../../simulate/analysisScripts/divisionModelComparison/sizeTransfer.R) | `predictions.csv`, `coverage.csv`, `cohorts.csv`, `comparisons.csv`, `shifts.csv`, `plans.csv`, `terminal-*.csv`, `directions.csv`, `datasets.csv`, `acceptance.csv`, `acceptance-by-truth.csv`, `paired-gains.csv` and `division-model-size-transfer.png` |
| [Read sampled jobs and check the four conflicts](../../simulate/analysisScripts/divisionModelComparison/sampledInputs.R) | `reference/`, `calibration.csv` and optional `replay/{chains,conflicts,replay-checks}.csv` |
| [Reconstruct ordered histories](../../simulate/analysisScripts/divisionModelComparison/sampledMixing.R) | `chains.csv`, `visits.csv`, `edges.csv`, `trees.csv`, `indicators.csv`, `continuous.csv`, `conditional.csv`, `conflict-history.csv` and `conflict-heights.csv` |
| [Pair the sampled runs](../../simulate/analysisScripts/divisionModelComparison/sampledSummary.R) | `sampled-runs.csv`, `switch-*.csv`, `residence.csv`, `indicator-comparison.csv`, `indicator-status.csv`, `indicator-parameter-ess.csv`, `paired-indicators.csv`, `continuous-comparison.csv`, `topology-overlap.csv`, `conditional-shifts.csv`, `grid-sensitivity.csv` and `division-model-switching.png` |
| [Recover cold-chain positions and exchange opportunities](../../simulate/analysisScripts/divisionModelComparison/sampledExchange.R) | `cold-history.csv`, `cold-summary.csv`, `exchange-intervals.csv` and `exchange-rates.csv` |

The size test stores chain, draw and replay records in `CD/` (primary), `CDextra/` (additional close C/D pairs) and `DS/` (all close D/S pairs). In the acceptance tables, `bare` changes only the selector, `six` uses the unchanged six-cell coefficients, `theory` uses the extrapolation, `path` uses the direct additive change and `local` estimates both coefficients from the other three-cell settings. In combinations such as `localSixK`, the first term identifies the height shift and the second identifies the multiplier. A `Height` suffix leaves λ unchanged. Probabilities in these files range from zero to one.

The trace directory keeps the additional evaluations under `precision/`, `reverse/` and `conflicts/`. Each has its own input rows and scores. In `conflict-proposals.csv`, `method` identifies which sampler favored the starting model. All its source states came from fixed-model chains.

We independently compared the 16 Figure 3 cells with the complete SS calculation in `divisionModels/scripts/figure3.R` and the 96 sampled cells with `sampleDivisionModelTest/scripts/SampleDivisionModelAnalysis.R`. All agreed to within 10⁻¹². The unrounded proportions, fractional votes and row denominators are in `confusion.csv`.

## Appendix · Votes behind the original matrices

Each column names the simulated model. Read each cell as the votes for **C / D / S / B** in that order. Bold counts are correct calls. Divide by the sum of the four entries to obtain the corresponding row of the confusion matrix. Fractional counts come from tied pooled modes.

| Analysis | Simulated C | Simulated D | Simulated S | Simulated B |
|---|---|---|---|---|
| Figure 3 SS | **90** / 31 / 6 / 1 | 20 / **80** / 16 / 0 | 3 / 18 / **92** / 4 | 2 / 1 / 9 / **114** |
| MCMC unfiltered | **91** / 43.5 / 6.5 / 9 | 24 / **91** / 31.5 / 3.5 | 3 / 10.5 / **126.5** / 10 | 1 / 0 / 11 / **138** |
| MC3 unfiltered | **109** / 31 / 7 / 3 | 28 / **94** / 28 / 0 | 3 / 14 / **127** / 6 | 1 / 0 / 9 / **140** |
| MCMC filtered | **75** / 36 / 6 / 4 | 21 / **74** / 24 / 1 | 3 / 10 / **109** / 8 | 1 / 0 / 6 / **132** |
| MC3 filtered | **93** / 29 / 7 / 3 | 23 / **84** / 24 / 0 | 3 / 14 / **119** / 4 | 1 / 0 / 7 / **138** |
| MCMC paired | **71** / 32 / 6 / 4 | 21 / **70** / 24 / 0 | 3 / 10 / **108** / 7 | 1 / 0 / 6 / **131** |
| MC3 paired | **77** / 26 / 7 / 3 | 20 / **72** / 23 / 0 | 3 / 13 / **108** / 4 | 1 / 0 / 6 / **131** |
