# Sampling the crypt-division model in PHYFUM

## What changed with MC3

**MC3 reduced severe convergence problems when sampling the division model with six stem cells.** On the same 600 simulated datasets, 549 MC3 runs (91.5%) and 510 MCMC runs (85.0%) passed the Figure 3 diagnostic thresholds. The median minimum bulk ESS was essentially unchanged. The improvement was concentrated in the lower tail of ESS and in datasets where two chains produced very different division-model frequencies.

**The archive changes what we can check.** It contains the fixed-model posterior trajectories. The sampled-model study still has only counts and summaries. Its counts establish that 833 MC3 chains and 789 MCMC chains out of 1,200 each changed recorded model at least once. The order of those changes is unavailable. In a separate three-cell experiment that held Split-double fixed, MCMC passed more often than MC3 (277 versus 250 of 300). The two designs answer different questions.

**A few cases explain most of the accuracy difference between samplers.** Among 494 datasets passing both screens, MC3 made eight more correct calls. Seven came from datasets where each sampler recorded only one model and the two samplers completely disagreed. The original five such cases were the ones also eligible for the three-method comparison. All seven passed both screens, so they explain none of the 39 additional passes.

**The most promising move changes the model, all four internal heights and λ together.** Across 168 close Cloning/Double-split and Double-split/Split-double comparisons, mean predicted acceptance rose from 20.1% for a model change alone to 56.3% with the height shift and 66.0% with both adjustments. The joint move also gave a plausible route out of four severe disagreements. These are conditional predictions from fixed-model posterior draws. Measuring gains in switching, ESS per unit cost or accuracy requires runs with the operator.

## Datasets and comparisons

The unit of comparison was one simulated dataset, including its generating model and replicate. For each model the study crossed five replacement rates (λ = 0.5, 0.75, 1, 1.25, 1.5), ten paired methylation and demethylation settings (μ, γ) and three replicates. Each dataset had five tips and six stem cells per crypt. We matched the runs by generating model and all eleven exported simulation fields, including λ, μ, γ, the error parameters and replicate. No run was matched by file order.

| Code | Generating or fitted model | Directory label | PHYFUM selector |
|---|---|---|---:|
| C | Cloning | `identity` | 0 |
| D | Double-split | `fission` | 2 |
| S | Split-double | `split` | 3 |
| B | Budding | `budding` | 1 |

MCMC and Metropolis-coupled MCMC (MC3, also called MCMCMC) sampled one global division-model selector. We read the individual per-run model counts and detailed summaries once, avoiding duplicate combined exports. Every MCMC run contributed two sets of 9,001 retained draws and every MC3 run two sets of 9,000. We checked chain counts against the pooled counts and reported probabilities. The two exports represent the two replicate chains used for diagnostics. They do not describe transitions between temperatures.

The Figure 3 comparison used four separate fixed-model fits for each dataset. We recovered their diagnostic summaries and stepping-stone (SS) log marginal likelihoods. Of 2,400 expected fits, 2,377 could be linked. The Cloning fits lacked replicate identifiers for 11 D and 11 S datasets, and one D-on-D fit was unmatched. We left these unresolved. Among the 600 datasets, 487 had all four linked fits passing the reference filter.

| Analysis set | C | D | S | B | Total |
|---|---:|---:|---:|---:|---:|
| All paired inputs | 150 | 150 | 150 | 150 | 600 |
| MCMC passes | 121 | 120 | 130 | 139 | 510 |
| MC3 passes | 132 | 131 | 140 | 146 | 549 |
| Both samplers pass | 113 | 115 | 128 | 138 | 494 |
| All four fixed fits pass, as in Figure 3 | 128 | 116 | 117 | 126 | 487 |
| All three methods eligible | 98 | 91 | 102 | 121 | 412 |

Every intersection was calculated separately for each generating model. An invalid fit for one generating model leaves the same rate combination and replicate under the other generating models eligible.

The new `divisionModels.tar.gz` archive contains the 16 generating-model × fixed-fit combinations, their XMLs, run logs, trees and analysis exports. Its two `alt/runs_*_mc3` groups contain three-cell runs with Split-double fixed. There are no `divisionModelAveraged` paths. The archived parameter logs used below lack the selector column. The two `sampleDivisionModelTest/analysis_*.tar.gz` files contain posterior summaries, figures and MCC trees. We therefore kept three sources separate.

| Source | What we can measure |
|---|---|
| Six-cell sampled-model counts, 600 paired datasets | Model recovery, agreement across chains, presence or absence of recorded changes |
| Three-cell fixed Split-double logs, 300 paired datasets | Continuous-parameter mixing, convergence and elapsed time with and without coupling |
| Six-cell fixed-model log and tree draws | Proposal acceptance probabilities conditional on model, plus checks on the seven conflicts |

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

For a chain of length n with K occupied models and largest count m, the possible number of adjacent changes ranges from K − 1 to min(n − 1, 2(n − m)). Grouping equal states attains the lower bound. Alternating the most common state with other states, or interleaving all states if feasible, attains the upper bound. Summed over all chains, the counts allow anywhere from 1,540 to 4,193,358 changes for MCMC and 1,582 to 4,305,340 for MC3. We cannot recover switch rates, residence times, autocorrelation of model indicators or the role of temperature swaps from the counts.

### Dependence on the simulated rates

![Failures and chain disagreements by relative methylation rate](division-model-diagnostics.png)

*Each pair of bars covers the same 60 datasets. We ranked the ten μ settings within each λ and show the median μ/λ for each rank. The horizontal spacing denotes ranks. The paired γ settings changed with μ, so their effects cannot be separated here.*

At the highest level (μ/λ = 0.10, γ/λ = 0.125), MC3 passed **52/60** and MCMC **31/60**. Chain MAP disagreements fell from 25 to 4 and TV above 0.5 from 22 to 0. This level accounted for 21 of the 39 net additional passes. Across the other 540 datasets MC3 still passed 497 versus 479 (+3.3 percentage points), and severe TV disagreements fell from 16 to 5.

Across the 50 exact (λ, μ, γ) settings, MC3 had fewer failures at 24, the same number at 20 and more at 6. Dropping any one setting left a gain of 5.6–7.0 percentage points. These are descriptive comparisons over a balanced simulation grid. The highest-rate subgroup was identified while examining the results. We have no timing or heated-chain workload measurements from which to estimate efficiency per CPU-hour.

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

The two jobs' summed elapsed times had a median of 54.6 minutes for MCMC and 62.9 for MC3. The median paired time ratio was 1.142. The corresponding ratio of minimum bulk ESS per summed elapsed minute was 0.866. Hardware allocation and CPU-hours were unavailable. These timings apply only to this fixed-model comparison. Stem-cell count, model selection and coupling configuration differ or are unverified across experiments, so the reversal in pass rates cannot be attributed to any one factor.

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

### What the sampled counts add

In the 96 C/D comparisons, both independent chains recorded both models in 93 MCMC and 95 MC3 runs. That was true for all 72 D/S comparisons with both methods. Thus the main opportunity here is to increase movement between models already visited. Counts provide no direct evidence that those visits involved frequent transitions.

We also weighted the two directions by each sampler's pooled frequency of the source model, renormalized within the pair. We still weighted datasets equally. With MCMC frequencies the selector, heights and joint means were 17.8%, 48.3% and 56.8%. With MC3 frequencies they were 17.9%, 48.0% and 56.5%. The advantage persists when starting more often from the dominant model. Both projections use the same fixed-model draws, so their small difference comes entirely from the weights.

### Could the move help with severe disagreements?

None of the seven exclusive conflicts entered the close-pair analysis. Four involved C and D, so we tested them separately with the same calibration rule, excluding each test rate triple from training. The three remaining conflicts involved Budding, for which we have no calibrated move. The four comparisons contributed 480 further draws from 20 fixed-model chains. The table shows proposals **from the model MCMC favored to the one MC3 favored**. Each row starts from the corresponding fixed fit. In all four cases the destination was also the generating model.

| Case | Change | Source draws | Selector alone | + all heights | + λ and all heights |
|---|---|---:|---:|---:|---:|
| 1 | D → C | 48 | <10⁻⁹% | 100.0% | **100.0%** |
| 2 | D → C | 48 | <10⁻⁹% | 15.2% | **38.1%** |
| 3 | C → D | 72 | <10⁻⁹% | 49.6% | **77.5%** |
| 6 | D → C | 48 | <10⁻⁹% | 51.3% | **68.7%** |

These four cases give the clearest reason to try the operator. A direct selector change had negligible predicted acceptance in every case. Moving the internal nodes made the change plausible, and changing λ helped further in three. For all nine source chains in the table, median λ was within 1% and median log likelihood within 0.17 units of the corresponding MCMC summary. That agreement supports using these draws as proxies, although we cannot check whether the joint distributions or topologies matched. This test cannot establish whether the sampled chains would have escaped or how often they attempted these transitions.

The reverse joint probabilities averaged below 0.003% in each case. Interpret the first row with particular care. All 72 reverse starting draws came from the poorly explored fixed Cloning region described above. The proposed shift crossed a tree bound for every one. They tell us little about the reverse move from the high-likelihood MC3 region. We passed the original log parameter strings to the evaluator for all four conflicts because that Cloning fit was sensitive to decimal conversion. All 480 source log likelihoods agreed within 2.2 × 10⁻⁶. Two auxiliary proposals (λ alone and λ with the root) produced undefined scores on eight of those Cloning draws. We omitted both auxiliary comparisons throughout this separate test. The three reported moves had defined scores or an explicit tree-bound rejection on every draw.

## What remains for the sampled-model traces

1. Match each sampler log and tree trace by simulation, seed and row, preserving repeated state IDs. Verify the four model counts after burn-in. Inspect the seven conflicts for persistent differences in λ, likelihood, topology and internal heights.
2. Compute per-model indicator ESS and R̂ where estimable, flag constant chains separately and measure the recorded transition counts and residence times. Distinguish changes caused by temperature swaps from local changes when the swap records allow it. Thinned states cannot identify all accepted proposals.
3. Compare the current selector operator, height translation and joint move in independent runs. Record actual changes by direction, swaps, indicator ESS per CPU-hour and accuracy on the full grid, including the high-rate settings. A proposal must preserve the original target and keep all four models reachable.

## Reproduction

Run the [step-by-step driver](../../simulate/analysisScripts/divisionModelComparison/run.R) from the PHYFUM repository root. The first argument names the directory containing both study folders. The second is the output directory. The driver reads the study files without editing them. It writes the tables, figures and software versions to the output directory.

```bash
study_root="$HOME/Documents/Ciencia/Postdoc/projects/flipFlop"
results_dir="$(mktemp -d)"
Rscript --vanilla simulate/analysisScripts/divisionModelComparison/run.R \
    "$study_root" "$results_dir"
```

Then run the [trace analysis](../../simulate/analysisScripts/divisionModelComparison/runTraces.R) in the same shell. For an existing mount, supply its inner `divisionModels` directory and skip the mount and unmount steps. The trace driver consumes the summary outputs and writes into `$results_dir/traces`. It fixes the sampling and resampling seeds separately.

```bash
archive="$study_root/divisionModels/downloadtemp/divisionModels.tar.gz"
mount_dir="$(mktemp -d)"
ratarmount -P 4 --index-file "$results_dir/archive.sqlite" "$archive" "$mount_dir"
Rscript --vanilla simulate/analysisScripts/divisionModelComparison/runTraces.R \
    "$study_root" "$mount_dir/divisionModels" "$results_dir"
ratarmount -u "$mount_dir"
```

The runs used R 4.6.1, data.table 1.18.6.1, ggplot2 4.0.3, ape 5.8.1, ragg 1.5.2, rstan 2.32.7, ratarmount 1.3.0 and OpenJDK 27.0.1.1. The shell wrapper uses Bash, `split`, `javac` and `java`. It compiles against this checkout's `src` and `lib` and launches up to four separate JVMs with 512 MiB heap limits. The PHYFUM likelihood source was at `36a62fee4e09`. No sampler code was changed.

**Inputs relative to the study root**

- `sampleDivisionModelTest/analysis_MCMC` and `sampleDivisionModelTest/analysis_MC3` each contain `analysis_S<model>_EdivisionModelAveraged/<run>/`. We used `<run>_divisionModel.csv` and `<run>_detailed.csv`, plus `<run>_MCC.tree` for the MC3 probe.
- `divisionModels/analyses/` contains `all_S<simulation>_E<fit>_Detailed.csv`, `all_S<simulation>_E<fit>_Summary.csv` and `mle_S<simulation>_E<fit>.csv` for each of the 16 combinations.
- `divisionModels/simulatedData/{fission,split}/<simulation>/<simulation>.6cells.xml` supplies the alignments for the conditional probe.
- Within the mounted archive, `divisionModels/runs_S<simulation>_E<fit>/<seed>/` contains fixed-model logs and trees. We used `data/xml_S<simulation>_Eidentity/` for the common alignment of each six-cell dataset and `analysis_*_ChainPick/` for retained seed lists. The three-cell comparison pairs `runs_S{identity,split}_Esplit` with `alt/runs_S{identity,split}_Esplit_mc3`, including their `ologs` job outputs and corresponding `analysis_` folders.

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
