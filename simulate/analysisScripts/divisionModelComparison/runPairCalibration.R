#!/usr/bin/env Rscript
# Estimate all six transformations at S=6 and test them on fixed-fit medians at S=3.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=3L)
  stop("Usage: Rscript --vanilla runPairCalibration.R <flipFlop> <archive directory> <output>")
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))))
folder <- normalizePath(file.path(args[1],"divisionModels","analyses"),mustWork=TRUE)
archive <- normalizePath(args[2],mustWork=TRUE)
out <- file.path(args[3],"pair-calibration")
if(!dir.exists(out)) dir.create(out,recursive=TRUE)
out <- normalizePath(out,mustWork=TRUE)
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
setDTthreads(1L)
for(file in c("readRuns.R","traceInputs.R","pairInputs.R","pairCalibration.R","pairPlots.R"))
  source(file.path(here,file))

# 1. Recover 22 replicate IDs from per-run filenames and one absent export from raw draws.
# These repairs are confined to this analysis. The original Figure 3 cohorts stay intact.
trainSize <- 6L
testSize <- 3L
recoveries <- data.table(simulation="sim_6_1.25_0.00443_0.00493_100_5_1",
                         truth="D",fit="D",chains=3L,burnin=.10)
fits <- readPairFits(folder,archive,c(trainSize,testSize),recoveries,out)
if(fits[cells==trainSize,.N]!=2400L || fits[cells==testSize,.N]!=2100L ||
   any(fits[,.N,by=.(cells,truth,fit)]$N!=150L)) stop("Check fixed-fit coverage")
pairs <- makePairData(fits,out)

# 2. Estimate constant shifts with every passing pair, whether or not SS was available.
coefficients <- compareSizes(pairs,trainSize,testSize,out)
print(coefficients[,.(pair,n,k,b)])
print(fread(file.path(out,"transfer.csv"))[cohort=="all",.(pair,n,kTarget,bTarget,fold,bAbs)])

# 3. Describe associations with rates and evidence, then hold out complete rate triples.
set.seed(20261229)
effects <- pairAssociations(pairs,1000L,out)
errors <- predictShifts(pairs,trainSize,testSize,out)
plotPairEffects(effects,out)
writeLines(capture.output(sessionInfo()),file.path(out,"versions.txt"))
message("Results written to ",out)
