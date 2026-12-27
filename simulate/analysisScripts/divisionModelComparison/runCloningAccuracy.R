#!/usr/bin/env Rscript
# Compare reconstruction under fixed Cloning and the two model samplers, using saved outputs.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L)
  stop("Usage: Rscript --vanilla runCloningAccuracy.R <flipFlop directory> <output directory>")
root <- normalizePath(args[1],mustWork=TRUE)
out <- file.path(args[2],"cloning-accuracy")
if(!dir.exists(out)) dir.create(out,recursive=TRUE)
out <- normalizePath(out,mustWork=TRUE)
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))))
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
setDTthreads(1L)
source(file.path(here,"readRuns.R"))
source(file.path(here,"reconstruction.R"))

# 1. Match the Cloning simulations at S = 6. Flag the highest μ/λ setting for each λ
# and the fixed Cloning fit identified independently in Case 1 of the trace analysis.
fits <- readReconstruction(root,"C",6L)
scores <- fits$scores
design <- scores[method=="fixed",.(replicates=.N,complete=setequal(replicate,1:3)),by=grid]
if(nrow(design)!=50L || any(design$replicates!=3L | !design$complete) || any(scores$nleaves!=5L))
  stop("Expected 50 Cloning rate triples, each with three five-tip replicates")
scores[,highest:=flipflop.mu==max(flipflop.mu),by=flipflop.lambda]
scores[,knownPoor:=flipflop.lambda==.5 & flipflop.mu==.00421 & flipflop.gamma==.00471 & replicate==2]
if(scores[method=="fixed" & knownPoor,.N]!=1L) stop("Could not identify Case 1 uniquely")
fwrite(scores,file.path(out,"scores.csv"))
fwrite(fits$rates,file.path(out,"rates.csv"))

# 2. Keep all matched datasets for the primary comparison, including failed fits.
metrics <- c("wRFdist","lambda","mu","gamma","average","maximum")
paired <- pairedErrors(scores,metrics)
fwrite(paired,file.path(out,"paired.csv"))
groups <- reconstructionSets(paired)
errors <- describeReconstruction(groups,metrics,out)
rateSummary(fits$rates,out)

# 3. Count excess error at several tolerances and keep the cases at the middle cutoffs.
# Tree cutoffs use normalized wRF units. Rate cutoffs use percentage points of absolute error.
thresholds <- data.table(tree=c(.02,.05,.10),rate=c(5,10,20))
risks <- reconstructionRisk(groups,thresholds,out)
losses <- paired[wRFdistDiff>thresholds$tree[2] | largestIncrease>thresholds$rate[2]]
fwrite(losses[order(method,-wRFdistDiff)],file.path(out,"large-losses.csv"))

# 4. Resample rate triples together with their replicates to assess sensitivity to the grid.
set.seed(20261227)
intervals <- reconstructionIntervals(groups,metrics,5000L,out)
plotReconstruction(paired,out)
writeLines(capture.output(sessionInfo()),file.path(out,"versions.txt"))
print(errors[cohort=="all",.(method,measure,n,fixedMedian,sampledMedian,medianDelta)])
print(risks[treeCutoff==.05 & cohort %in% c("all","sampledPass","allPass"),
            .(cohort,method,n,treeLoss,anyRateLoss,eitherLoss)])
message("Results written to ",out)
