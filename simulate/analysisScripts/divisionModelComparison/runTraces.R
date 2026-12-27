#!/usr/bin/env Rscript
# Follow run.R with the same study root and results directory, plus the mounted archive.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=3L)
  stop("Usage: Rscript --vanilla runTraces.R <flipFlop> <mounted divisionModels> <run.R output>")
root <- normalizePath(args[1],mustWork=TRUE)
archive <- normalizePath(args[2],mustWork=TRUE)
summaries <- normalizePath(args[3],mustWork=TRUE)
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))))
if(!file.exists(file.path(summaries,"posterior-counts.csv"))) stop("Run run.R first")
if(!dir.exists(file.path(archive,"runs_Sidentity_Eidentity"))) stop("Check the archive directory")
out <- file.path(summaries,"traces")
if(!dir.exists(out)) dir.create(out)
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
setDTthreads(1L)
for(script in c("readRuns.R","compare.R","probe.R","plots.R","traceInputs.R","fixedMixing.R","traceScores.R"))
  source(file.path(here,script))
burnin <- 0.10
drawsPerChain <- 24L

# 1. Extract the switching information identified by the sampled six-cell count tables.
calibration <- traceCalibration(root,summaries)
fwrite(calibration$plans,file.path(out,"trace-calibration.csv"))
print(switchBounds(summaries,out))
pairVisits(summaries,calibration$plans,out)

# 2. Keep the fixed three-cell comparison entirely separate from the sampled study.
series <- list()
for(m in c("MCMC","MC3")) for(truth in c("C","S"))
  series[[paste(truth,m)]] <- readFixedMixing(archive,truth,m,burnin)
summarizeMixing(rbindlist(series),out)

# 3. Score the MCC and median states for the exclusive calls on the archived alignments.
conflicts <- conflictInputs(root,archive,summaries,out,burnin)
scoreInputs(here,out,"state")
compareConflicts(conflicts,out)

# 4. Evaluate proposals from actual fixed-fit draws. The calibration excludes each test grid point.
set.seed(20261226)
draws <- fixedDraws(archive,calibration,drawsPerChain,burnin)
writeDraws(draws,out)
scoreInputs(here,out,"draw")
checkPrecision(draws,here,out)
checkReverse(draws,here,out)
set.seed(20261227)
pairs <- summarizeDraws(out,calibration$plans)
occupancySensitivity(summaries,out)
plotAcceptance(pairs,out)

# 5. Test the same move separately for complete sampler disagreements it can address.
# Keep both directions, identifying the sampler whose exclusive model was the source.
challenge <- traceCalibration(root,summaries,conflicts=TRUE)
if(!is.null(challenge)){
  path <- file.path(out,"conflicts")
  if(!dir.exists(path)) dir.create(path)
  fwrite(challenge$plans,file.path(path,"trace-calibration.csv"))
  set.seed(20261228)
  writeDraws(fixedDraws(archive,challenge,drawsPerChain,burnin,keepLogText=TRUE),path)
  scoreInputs(here,path,"draw")
  directions <- summarizeDraws(path,challenge$plans,conflicts=TRUE)
  calls <- fread(file.path(summaries,"opposite-models.csv"))[,.(id,from=winner,method)]
  results <- merge(directions,calls,by=c("id","from"))
  if(nrow(results)!=nrow(directions)) stop("Missing conflict directions")
  fwrite(results,file.path(out,"conflict-proposals.csv"))
}
writeLines(c(capture.output(sessionInfo()),system2("java","-version",stdout=TRUE,stderr=TRUE)),
           file.path(out,"versions.txt"))
message("Trace results written to ",out)
