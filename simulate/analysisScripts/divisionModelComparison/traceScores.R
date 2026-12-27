# Run the same likelihood implementation for the old conditional modes and the new states.
scoreInputs <- function(here,out,mode){
  status <- system2("bash",shQuote(c(file.path(here,"profile.sh"),out,mode)))
  if(status!=0) stop("Failed PHYFUM evaluation for ",mode)
}

# Independently construct two proposed trees per direction in ape. Translating all heights
# changes only the pendant lengths in Newick. Re-evaluate the inverse in a fresh JVM.
checkReverse <- function(draws,here,out){
  scores <- fread(file.path(out,"draw-output.tsv"),header=FALSE,select=c(1,10,15),
                  col.names=c("index","base","ratio"))
  x <- merge(draws,scores,by="index")
  z <- x[is.finite(ratio),head(.SD,2L),by=.(pair,from)]
  if(uniqueN(z,by=c("pair","from"))!=uniqueN(x,by=c("pair","from")))
    stop("No valid joint proposal for a direction")
  z[,forward:=from==substr(pair,1,1)]
  z[,scale:=ifelse(forward,k,1/k)]
  z[,shift:=ifelse(forward,-b,b)/(lambda*sqrt(scale))]
  for(i in seq_len(nrow(z))){
    tree <- ape::read.tree(text=z$tree[i])
    pendant <- tree$edge[,2]<=length(tree$tip.label)
    tree$edge.length[pendant] <- tree$edge.length[pendant]+z$shift[i]
    set(z,i,"tree",ape::write.tree(tree,digits=16))
  }
  z[,`:=`(original=index,likelihood=NA_real_,from=ifelse(forward,substr(pair,2,2),substr(pair,1,1)),
           lambda=lambda*scale,treeModel.rootHeight=treeModel.rootHeight+shift)]
  path <- file.path(out,"reverse")
  if(!dir.exists(path)) dir.create(path)
  writeDraws(z,path)
  scoreInputs(here,path,"draw")
  back <- fread(file.path(path,"draw-output.tsv"),header=FALSE,select=c(1,10,15),
                col.names=c("index","newBase","reverse"))
  test <- merge(z,back,by="index")[,.(original,pair,ratio,reverse,
              cancellation=abs(ratio+reverse),jacobianError=abs(ratio-(newBase-base+log(scale))))]
  fwrite(test,file.path(out,"reverse-checks.csv"))
  if(nrow(test)!=nrow(z) || max(test$cancellation,test$jacobianError)>1e-6)
    stop("Joint move did not reverse, see reverse-checks.csv")
}

# Attach the cold, fixed-model score of the constructed states to the corresponding chains.
compareConflicts <- function(inputs,out){
  x <- fread(file.path(out,"state-output.tsv"),header=FALSE,col.names=c("index","constructedLL"))
  checkKey(x,"index","conflict replay")
  if(!setequal(c(inputs$chains$index,inputs$checks$index),x$index) ||
     any(!is.finite(x$constructedLL))) stop("Incomplete state replay")
  checks <- merge(inputs$checks,x,by="index")
  setnames(checks,"constructedLL","replayedLL")
  checks[,error:=abs(likelihood-replayedLL)]
  fwrite(checks,file.path(out,"conflict-replays.csv"))
  if(any(checks$error>1e-3)) stop("Conflict likelihood mismatch, see conflict-replays.csv")
  z <- merge(inputs$chains,x,by="index")
  fwrite(z,file.path(out,"conflict-chains.csv"))
  summary <- z[,.(chains=.N,draws=sum(n),medianChainLL=median(medianLL),bestLL=max(maxLL),
                  reported=first(median.likelihood),constructed=first(constructedLL),
                  aboveBest=first(constructedLL)-max(maxLL)),by=.(id,truth,method,winner)]
  fwrite(summary,file.path(out,"conflict-comparison.csv"))
}

# Verify the varying prior terms, the common translation, its inverse and the tree bounds.
# The second oldest height must remain below the root for a root-only move.
checkTransformation <- function(x){
  heights <- as.matrix(x[,paste0("height",1:4),with=FALSE])
  ordered <- t(apply(heights,1,sort))
  q <- x$initialLL-x$lambda^2/2-drop(ordered %*% c(4,3,2,1))/x$pop
  if(max(abs(q-x$base))>1e-6) stop("Log target differs from conditional prior calculation")
  forward <- x$from==substr(x$pair,1,1)
  scale <- ifelse(forward,x$k,1/x$k)
  newRate <- x$lambda*scale
  b <- ifelse(forward,-x$b,x$b)
  shift <- b/sqrt(x$lambda*newRate)
  restored <- ordered+shift-b/sqrt(newRate*(newRate/scale))
  if(max(abs(restored-ordered),abs(newRate/scale-x$lambda))>1e-10)
    stop("The joint map did not invert")
  rejectJoint <- ordered[,1]+shift<=0 | ordered[,4]+shift>=45
  rejectTimes <- ordered[,1]+b/x$lambda<=0 | ordered[,4]+b/x$lambda>=45
  rejectRoot <- ordered[,4]+shift<=ordered[,3] | ordered[,4]+shift>=45
  if(any(rejectJoint!=(x$joint == -Inf)) || any(rejectTimes!=(x$times == -Inf)) ||
     any(rejectRoot!=(x$rootRate == -Inf),na.rm=TRUE))
    stop("Unexpected proposal outside the tree bounds")
}

# Check source replay on every draw before calculating any aggregate. A log-likelihood
# discrepancy of 0.001 in the source alone corresponds to about 0.1% on the ratio scale.
readReplays <- function(out,conflicts){
  input <- fread(file.path(out,"draws.csv"))
  cols <- c("index","from","to","initialLL","initialRate",paste0("height",1:4),
            "base","bare","rate","rootRate","times","joint")
  scores <- fread(file.path(out,"draw-output.tsv"),header=FALSE,col.names=cols)
  checkKey(input,"index","input draw")
  checkKey(scores,"index","replayed draw")
  x <- merge(input,scores,by=c("index","from"))
  # A few auxiliary rate and root scores are undefined in one poorly explored fit.
  # The conflict analysis uses only selector, all heights and joint. Never count a
  # numerical failure as a rejection or allow it in a move being summarized.
  required <- if(conflicts) setdiff(cols,c("rate","rootRate")) else cols
  if(nrow(x)!=nrow(input) || nrow(x)!=nrow(scores) || anyNA(scores[,..required]) ||
     any(abs(x$initialRate-x$lambda)>1e-10) || any(!is.finite(x$bare)) ||
     !all(paste0(x$from,x$to)==x$pair | paste0(x$to,x$from)==x$pair))
    stop("Incomplete or mismatched fixed trace replay")
  x[,error:=abs(likelihood-initialLL)]
  audit <- x[,.(draws=.N,medianError=median(error),maxError=max(error),
                above1eMinus5=sum(error>1e-5),above1eMinus3=sum(error>1e-3),
                undefinedRate=sum(is.na(rate)),undefinedRoot=sum(is.na(rootRate)),
                rootRejected=sum(rootRate == -Inf,na.rm=TRUE),jointRejected=sum(joint == -Inf),
                timesRejected=sum(times == -Inf)),by=.(pair,from)]
  fwrite(audit,file.path(out,"replay-checks.csv"))
  if(any(!is.finite(x$error) | x$error>1e-3)) stop("Check replay-checks.csv and the alignment inputs")
  checkTransformation(x)
  x
}

# Recalculate draws with discrepancies above 1e-5 using the original parameter strings.
# Compare the acceptance probabilities including rejections, preserving the original scores.
checkPrecision <- function(draws,here,out){
  old <- readReplays(out,FALSE)[error>1e-5]
  if(!nrow(old)) return(invisible(NULL))
  path <- file.path(out,"precision")
  if(!dir.exists(path)) dir.create(path)
  z <- copy(draws[index %in% old$index])
  z[,original:=index]
  z <- rbindlist(lapply(split(z,by="logFile"),function(group){
    useLoggedText(group,group$logFile[1])
  }))
  writeDraws(z,path)
  scoreInputs(here,path,"draw")
  new <- readReplays(path,FALSE)
  old <- old[match(new$original,index)]
  moves <- c("bare","rate","rootRate","times","joint")
  delta <- abs(exp(pmin(as.matrix(old[,..moves]),0))-exp(pmin(as.matrix(new[,..moves]),0)))
  test <- data.table(index=new$original,firstError=old$error,textError=new$error,
                     maxAcceptanceChange=apply(delta,1,max))
  fwrite(test,file.path(out,"precision-checks.csv"))
  if(any(test$textError>1e-5)) stop("Original parameter text failed replay, see precision-checks.csv")
}

# Match the full analysis weights for sensitivity to the replay cutoff and subsampling.
drawSensitivity <- function(x,moves){
  x[,stratum:=frank(rowNumber),by=.(id,from,seed)]
  sets <- list(all=x,strict=x[error<=1e-5],odd=x[stratum%%2==1],even=x[stratum%%2==0])
  chains <- rbindlist(sets,idcol="subset")[,c(list(draws=.N),lapply(.SD,mean)),
            by=.(subset,id,from,seed),.SDcols=moves]
  if(any(chains[,.N,by=.(id,from,seed)]$N!=length(sets)))
    stop("A replay sensitivity check lost an entire chain")
  directions <- chains[,c(list(draws=sum(draws)),lapply(.SD,mean)),
                       by=.(subset,id,from),.SDcols=moves]
  directions[,.(draws=sum(draws),bare=mean(bare),times=mean(times),joint=mean(joint),
                 gain=mean(joint-bare),increment=mean(joint-times)),by=subset]
}

# Resample whole rate triples to keep both directions, replicates and generating models together.
# These intervals describe sensitivity to grid composition, conditional on the fitted moves.
gridSensitivity <- function(pairs, repeats){
  groups <- pairs[,.(n=.N,vsBare=sum(joint-bare),vsTimes=sum(joint-times)),by=rateCols]
  estimates <- replicate(repeats,{
    z <- groups[sample.int(nrow(groups),replace=TRUE)]
    c(sum(z$vsBare),sum(z$vsTimes))/sum(z$n)
  })
  data.table(contrast=c("joint - selector","joint - heights"),settings=nrow(groups),
             mean=c(mean(pairs$joint-pairs$bare),mean(pairs$joint-pairs$times)),
             low=apply(estimates,1,quantile,.025),high=apply(estimates,1,quantile,.975))
}

# Vary the relative frequencies of the two source models, conditioning on the tested pair.
# These are projections using fixed-fit draws, not measured acceptance rates in either sampler.
occupancySensitivity <- function(summaries,out){
  directions <- fread(file.path(out,"acceptance-directions.csv"))
  p <- fread(file.path(summaries,"posterior-counts.csv"))
  x <- merge(directions,p[,.(id,from=fit,method,n)],by=c("id","from"),allow.cartesian=TRUE)
  if(nrow(x)!=2*nrow(directions)) stop("Missing sampled-model frequencies")
  byRun <- x[,.(mass=sum(n),bare=weighted.mean(bare,n),times=weighted.mean(times,n),
                joint=weighted.mean(joint,n)),by=.(id,method,pair)]
  if(any(byRun$mass==0)) stop("A tested pair has no sampled draws")
  table <- rbind(byRun,copy(byRun)[,pair:="all"])[,
    .(datasets=.N,bare=mean(bare),times=mean(times),joint=mean(joint)),by=.(method,pair)]
  fwrite(table,file.path(out,"acceptance-occupancy.csv"))
}

# Average acceptances within chain, within direction and then across the two directions.
# This gives each simulation one vote even if the chain picker retained different counts.
summarizeDraws <- function(out,plans,repeats=2000L,conflicts=FALSE){
  x <- readReplays(out,conflicts)
  moves <- if(conflicts) c("bare","times","joint") else c("bare","rate","rootRate","times","joint")
  # alpha = min(1, exp(log ratio)). An invalid height yields -Inf and contributes zero.
  for(move in moves) set(x,j=move,value=exp(pmin(0,x[[move]])))
  if(!conflicts) fwrite(drawSensitivity(x,moves),file.path(out,"acceptance-sensitivity.csv"))
  chains <- x[,c(list(draws=.N),lapply(.SD,mean)),by=.(id,pair,from,to,seed),.SDcols=moves]
  directions <- chains[,c(list(chains=.N,draws=sum(draws)),lapply(.SD,mean)),
                        by=.(id,pair,from,to),.SDcols=moves]
  if(any(directions[,.N,by=id]$N!=2L) || !setequal(directions$id,plans$id))
    stop("Reference directions do not cover all calibrated pairs")
  # For exclusive conflicts, opposite directions describe different regions of the posterior.
  # Keep each direction separate and skip the close-pair resampling.
  if(conflicts) return(directions)
  pairs <- directions[,c(list(chains=sum(chains),draws=sum(draws),
                              beatsBareBoth=all(joint>bare),beatsTimesBoth=all(joint>times),
                              minimumBare=min(bare),minimumJoint=min(joint)),
                         lapply(.SD,mean)),by=.(id,pair),.SDcols=moves]
  pairs <- merge(pairs,plans,by=c("id","pair"))
  fwrite(chains,file.path(out,"acceptance-chains.csv"))
  fwrite(directions,file.path(out,"acceptance-directions.csv"))
  fwrite(pairs,file.path(out,"acceptance-datasets.csv"))
  table <- rbind(pairs,copy(pairs)[,pair:="all"])[,
    .(datasets=.N,chains=sum(chains),draws=sum(draws),bare=mean(bare),rate=mean(rate),
      rootRate=mean(rootRate),times=mean(times),joint=mean(joint),
      gain=mean(joint-bare),increment=mean(joint-times),medianGain=median(joint-bare),
      jointBeatsBare=sum(joint>bare),jointBeatsTimes=sum(joint>times),
      beatsBareBoth=sum(beatsBareBoth),beatsTimesBoth=sum(beatsTimesBoth),
      weakerBare=mean(minimumBare),weakerJoint=mean(minimumJoint)),by=pair]
  fwrite(table,file.path(out,"acceptance-summary.csv"))
  fwrite(gridSensitivity(pairs,repeats),file.path(out,"acceptance-grid.csv"))
  print(table)
  pairs
}
