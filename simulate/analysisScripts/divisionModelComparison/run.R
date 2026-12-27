#!/usr/bin/env Rscript
# Reproduce the division-model comparison from the existing run exports and alignments.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L)
  stop("Usage: Rscript --vanilla run.R <flipFlop directory> <output directory>")
root <- normalizePath(args[1],mustWork=TRUE)
if(!dir.exists(args[2])) dir.create(args[2],recursive=TRUE)
out <- normalizePath(args[2],mustWork=TRUE)
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))))
study <- file.path(root,"sampleDivisionModelTest")
reference <- file.path(root,"divisionModels")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
source(file.path(here,"readRuns.R"))
source(file.path(here,"compare.R"))
source(file.path(here,"probe.R"))
source(file.path(here,"plots.R"))

# 1. Pair MCMC with MC3 by simulation. Recover all four Figure 3 alternatives separately.
sampled <- readSamplers(study)
fixed <- readFixed(file.path(reference,"analyses"),sampled$runs)

# 2. Compare classification and chain diagnostics. Start the mixing analysis before filtering.
accuracy <- compareAccuracy(sampled,fixed,out)
diagnostic <- compareRuns(sampled,accuracy$calls$id,out)
compareSubsets(sampled,diagnostic$runs,out)
inspectConflicts(sampled,fixed,diagnostic$runs,out)
plotDiagnostics(diagnostic$grid,out)
plotMatrices(accuracy$matrices,out)

# 3. Compare parameter estimates within each simulation and identify close SS pairs.
closeFits <- compareEstimates(sampled,fixed,accuracy$top,out)

# 4. Predict the two local proposals using other rate settings, then test both directions.
prepareProbe(study,reference,sampled,closeFits,out)
if(system2("bash",shQuote(c(file.path(here,"profile.sh"),out)))!=0)
  stop("The conditional likelihood evaluation failed")
directions <- summarizeProbe(out)
writeLines(c(capture.output(sessionInfo()),system2("java","-version",stdout=TRUE,stderr=TRUE)),
           file.path(out,"versions.txt"))
message("Results written to ",out)
