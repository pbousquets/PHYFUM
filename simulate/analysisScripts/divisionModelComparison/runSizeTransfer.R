#!/usr/bin/env Rscript
# Run independently using the same study root, archive and output directory as runTraces.R.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=3L)
  stop("Usage: Rscript --vanilla runSizeTransfer.R <flipFlop> <mounted divisionModels> <output>")
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))))
folder <- normalizePath(file.path(args[1],"divisionModels","analyses"),mustWork=TRUE)
archive <- normalizePath(args[2],mustWork=TRUE)
out <- file.path(args[3],"size-transfer")
if(!dir.exists(out)) dir.create(out,recursive=TRUE)
out <- normalizePath(out,mustWork=TRUE)
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
setDTthreads(1L)
for(f in c("readRuns.R","traceInputs.R","traceScores.R","sizeTransfer.R","plots.R"))
  source(file.path(here,f))

# 1. Keep the original S=6 estimates fixed. Neither transfer coefficient uses S=3 outcomes.
testSize <- 3L
reference <- data.table(pair=c("CD","DS"),k6=c(.968,.956),b6=c(.233,.303))
predictions <- sizePredictions(c(3:8,12,20),reference)
fwrite(predictions,file.path(out,"predictions.csv"))

# 2. Link all fixed fits, screen each pair and keep the original top-two rule separately.
cal <- sizeFits(folder,archive,testSize,predictions[cells==testSize],out)
summarizeSizeShifts(cal$comparisons,out)

# 3. Extract 24 retained draws per chain from both sides of each close pair. Separate
# batches bound peak memory and use distinct seeds for independent stratified sampling.
cal$plans[,batch:=fifelse(pair=="DS","DS",fifelse(primary,"CD","CDextra"))]
seeds <- c(DS=20261229L,CD=20261230L,CDextra=20261231L)
seeds <- seeds[names(seeds) %in% cal$plans$batch]
for(group in names(seeds)){
  set.seed(seeds[group])
  writeSizeInputs(cal,archive,group,24L,.10,testSize,out)
  scoreInputs(here,file.path(out,group),"size")
}

# 4. Compare cold-chain probabilities on matched draws. Resample whole generating rate triples.
summarizeTerminals(cal,names(seeds),out)
set.seed(20270101)
pairs <- summarizeSizeTest(cal,names(seeds),out,2000L)
plotSizeTransfer(pairs,out)
writeLines(c(capture.output(sessionInfo()),system2("java","-version",stdout=TRUE,stderr=TRUE)),
           file.path(out,"versions.txt"))
message("Size transfer results written to ",out)
