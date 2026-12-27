# Draw without replacement within each evidence band, independent of the observed shifts.
# Use the same two coefficients estimated from all converged training pairs everywhere.
replaySample <- function(test,calibration,limit){
  pool <- test[,.(id,truth,pair,band,delta,gap,simCells=cells,flipflop.lambda,
                  flipflop.mu,flipflop.gamma,errorModel.kappaScale,nleaves,replicate)]
  setorder(pool,pair,id)
  selected <- pool[, .SD[sample.int(.N,min(limit,.N))],by=.(pair,band)]
  counts <- pool[,.(eligible=.N),by=.(pair,band)]
  plans <- merge(merge(selected,counts,by=c("pair","band")),calibration[,.(pair,k,b)],by="pair")
  setnames(plans,"simCells","alignment.stemCells")
  if(nrow(plans)!=nrow(selected) || !setequal(plans$pair,calibration$pair))
    stop("A calibration pair is missing from the replay")
  setorder(plans,id,pair)
  plans[]
}

# Read both directions of each selected comparison from the retained fixed chains.
# Match every state to the tree at the same row. Check lambda and stem medians
# against the detailed export, then retain the original parameter strings for Java.
preparePairReplay <- function(plans,fits,archive,drawCount,burnin,out){
  cells <- unique(plans$alignment.stemCells)
  if(length(cells)!=1L) stop("Replay one stem-cell count at a time")
  tags <- rbindlist(lapply(unique(plans$truth),alignmentTags,archive=archive,cells=cells))
  z <- merge(plans,tags,by=c("truth",simParams[1:7]),all.x=TRUE)
  if(nrow(z)!=nrow(plans) || anyNA(z$tag)) stop("Could not match all target alignments")
  setorder(z,id,pair)
  fwrite(z,file.path(out,"selection.csv"))
  cal <- list(plans=z,medians=fits[,.(id,fit,reference=rate,stem)])
  draws <- fixedDraws(archive,cal,drawCount,burnin,keepLogText=TRUE,cells=cells)
  writeDraws(draws,out,cells=cells)
}

# Average conditional acceptance over draws, seeds and directions with equal weight
# at each stage. Keep the two directions visible when one has negligible probability.
summarizePairReplay <- function(scores,out){
  # Preserve raw log ratios for the independent target-likelihood check.
  z <- copy(scores)
  plans <- fread(file.path(out,"selection.csv"))
  moves <- c("bare","times","joint")
  if(any(!is.finite(z$times) & z$times!=-Inf) || any(!is.finite(z$joint) & z$joint!=-Inf))
    stop("Invalid replay probability")
  z[,(moves):=lapply(.SD,function(r) exp(pmin(0,r))),.SDcols=moves]
  chain <- z[,c(list(draws=.N),lapply(.SD,mean)),by=.(pair,id,from,to,seed),.SDcols=moves]
  dir <- chain[,c(list(chains=.N,draws=sum(draws)),lapply(.SD,mean)),
               by=.(pair,id,from,to),.SDcols=moves]
  dir <- merge(dir,plans[,.(pair,id,truth,band,gap,delta,eligible)],by=c("pair","id"))
  if(nrow(dir)!=2L*nrow(plans) || any(dir[,.N,by=.(pair,id)]$N!=2L) || any(dir$chains<2))
    stop("Unpaired directions in replay")
  dir[,towardsHigher:=ifelse(from==substr(pair,1,1),delta>0,delta<0)]
  fwrite(dir,file.path(out,"directions.csv"))
  per <- dir[,c(list(draws=sum(draws),bothBetter=all(joint>bare),
                minBare=min(bare),minJoint=min(joint)),lapply(.SD,mean)),
             by=.(pair,id,truth,band,eligible),.SDcols=moves]
  fwrite(per,file.path(out,"datasets.csv"))
  tab <- per[,.(tested=.N,draws=sum(draws),bare=mean(bare),times=mean(times),
                joint=mean(joint),minBare=mean(minBare),minJoint=mean(minJoint),
                jointWins=sum(joint>bare),bothBetter=sum(bothBetter)),
             by=.(pair,band,eligible)]
  fwrite(tab,file.path(out,"acceptance.csv"))
  # Undo unequal sampling fractions by weighting each stratum by its population size.
  overall <- tab[,c(list(available=sum(eligible),tested=sum(tested),draws=sum(draws)),
              lapply(.SD,weighted.mean,w=eligible)),by=pair,.SDcols=c(moves,"minBare","minJoint")]
  fwrite(overall,file.path(out,"weighted.csv"))
  overall
}

# A selector-only proposal changes the likelihood and leaves all prior terms fixed.
# Compare the best such state with the highest log likelihood retained by the target fit.
# Use the target chains actually selected for the study, including every retained row.
checkTargetFits <- function(z,here,out,burnin){
  logs <- unique(z[,.(id,to=from,logFile)])
  logs[,peak:=vapply(logFile,function(path){
    chain <- fread(path,skip="state\t",select=c("state","likelihood"),nThread=1)
    chain[state>=max(state)*burnin,max(likelihood)]
  },numeric(1))]
  peaks <- logs[,.(bestRetained=max(peak)),by=.(id,to)]
  best <- z[,.(index=index[which.max(initialLL+bare)],candidate=max(initialLL+bare)),
            by=.(id,pair,from,to)]
  audit <- merge(fread(file.path(out,"directions.csv")),best,by=c("id","pair","from","to"))
  audit <- merge(audit,peaks,by=c("id","to"))
  if(nrow(audit)!=nrow(best)) stop("Unmatched target chains")
  audit[,gain:=candidate-bestRetained]
  fwrite(audit,file.path(out,"target-check.csv"))
  # Reinitialize PHYFUM directly under the destination selector on each flagged state.
  # Keep the original log strings and tree. This cross-check does not use the MH ratio.
  flags <- audit[gain>100]
  if(!nrow(flags)) return(invisible(NULL))
  path <- file.path(out,"target")
  if(!dir.exists(path)) dir.create(path)
  raw <- fread(file.path(out,"draw-input.tsv"),colClasses="character",header=FALSE)
  raw <- raw[match(flags$index,as.integer(V1))]
  raw[,V12:=flags$to]
  fwrite(raw,file.path(path,"draw-input.tsv"),sep="\t",quote=FALSE,col.names=FALSE)
  scoreInputs(here,path,"draw")
  recheck <- fread(file.path(path,"draw-output.tsv"),header=FALSE,select=c(1,2,4),
                   col.names=c("index","to","replayed"))
  direct <- merge(flags,recheck,by=c("index","to"))
  if(nrow(direct)!=nrow(flags) || any(!is.finite(direct$replayed)) ||
     any(abs(direct$replayed-direct$candidate)>1e-3)) stop("Could not verify target scores")
  fwrite(direct,file.path(out,"target-recheck.csv"))
}
