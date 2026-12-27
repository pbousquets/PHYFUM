#!/usr/bin/env Rscript
# Reproduce the six-cell sampled trace analysis independently. The last argument is needed
# only for the small check of the previous proposal at the four Cloning/Double-split conflicts.
args <- commandArgs(trailingOnly=TRUE)
if(!length(args) %in% 3:4)
  stop("Usage: Rscript --vanilla runSampledTraces.R <flipFlop> <parent of runs_MCMC and runs_MC3> <output> [mounted divisionModels]")
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))))
root <- normalizePath(args[1],mustWork=TRUE)
inputs <- normalizePath(args[2],mustWork=TRUE)
out <- file.path(args[3],"sampled-traces")
if(!dir.exists(out)) dir.create(out,recursive=TRUE)
out <- normalizePath(out,mustWork=TRUE)
summaries <- file.path(out,"reference")
if(!dir.exists(summaries)) dir.create(summaries)
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  invisible(loadNamespace("rstan"))
  invisible(loadNamespace("ape"))
})
setDTthreads(1L)
for(f in c("readRuns.R","compare.R","probe.R","plots.R","traceInputs.R","traceScores.R",
           "fixedMixing.R","sampledInputs.R","sampledMixing.R","sampledSummary.R","sampledExchange.R"))
  source(file.path(here,f))

# 1. Use all sampled runs before filtering. Recreate the original fixed-fit comparison
# sets for the later within-model checks, without evaluating any likelihoods.
sampled <- readSamplers(file.path(root,"sampleDivisionModelTest"))
fixed <- readFixed(file.path(root,"divisionModels","analyses"),sampled$runs)
accuracy <- compareAccuracy(sampled,fixed,summaries)
runs <- compareRuns(sampled,accuracy$calls$id,summaries)$runs
inspectConflicts(sampled,fixed,runs,summaries)
seeds <- c("666","999")
burnin <- .10
plans <- samplePlans(root,summaries)
fwrite(plans,file.path(out,"calibration.csv"))

# 2. Reconstruct each retained chain and match trees before counting switches.
# Process independent groups using up to three workers on Unix.
workers <- if(.Platform$OS.type=="unix") 3L else 1L
x <- readSampledTraces(inputs,runs,seeds,burnin,out,workers)
checkSampledTraces(x,sampled$details,summaries,out)

# 3. Compare the matched samplers, including their timing and topologies.
z <- sampledRuns(x,runs,plans,out)
sc <- switchSummaries(z,out)
ic <- indicatorComparison(x,z,out)
indicatorParameterESS(ic$pairs,sampled$details,out)
print(sc$paired)
print(ic$summary)
print(sampledResidence(x,z,out))
print(exchangeWindows(x,out))
print(exchangeHistory(inputs,runs,seeds,x,out))
set.seed(20261228L)
print(sampledUncertainty(sc,ic,2000L,out))
plotSampledMixing(sc,ic,out)

# 4. Inspect conditional shifts and the seven disagreements using the actual histories.
print(sampledShifts(x,plans,out))
print(conflictHistories(inputs,summaries,seeds,burnin,out))

# 5. Optional replay, limited to eight stratified draws per chain with existing coefficients.
if(length(args)==4L){
  archive <- normalizePath(args[4],mustWork=TRUE)
  set.seed(20261227L)
  print(sampleConflictReplay(inputs,archive,plans,seeds,burnin,8L,here,out))
}
writeLines(capture.output(sessionInfo()),file.path(out,"versions.txt"))
message("Sampled trace results written to ",out)
