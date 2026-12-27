#!/usr/bin/env Rscript
# After runPairCalibration.R, replay the frozen coefficients on a small S=3 sample.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L)
  stop("Usage: Rscript --vanilla runPairReplay.R <archive directory> <output>")
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))))
archive <- normalizePath(args[1],mustWork=TRUE)
results <- normalizePath(file.path(args[2],"pair-calibration"),mustWork=TRUE)
out <- file.path(results,"replay")
if(!dir.exists(out)) dir.create(out)
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
setDTthreads(1L)
for(file in c("readRuns.R","traceInputs.R","sizeTransfer.R","traceScores.R","pairReplay.R","pairPlots.R"))
  source(file.path(here,file))

# 1. Use S=6 coefficients from the complete calibration, including for evidence-poor pairs.
fits <- fread(file.path(results,"fits.csv"))
test <- fread(file.path(results,"pairs.csv"))[cells==3 & pass==TRUE]
calibration <- fread(file.path(results,"calibration.csv"))
set.seed(20261227)
plans <- replaySample(test,calibration,limit=20L)

# 2. Take one random draw from each half of each retained chain in both directions.
set.seed(20261228)
burnin <- .10
preparePairReplay(plans,fits,archive,drawCount=2L,burnin=burnin,out=out)

# 3. The draw mode evaluates fixed proposals only. It never launches or tunes a sampler.
scoreInputs(here,out,"draw")
scores <- readReplays(out,conflicts=FALSE)
print(summarizePairReplay(scores,out))
checkTargetFits(scores,here,out,burnin)
plotPairReplay(out)
writeLines(c(capture.output(sessionInfo()),system2("java","-version",stdout=TRUE,stderr=TRUE)),
           file.path(out,"versions.txt"))
message("Results written to ",out)
