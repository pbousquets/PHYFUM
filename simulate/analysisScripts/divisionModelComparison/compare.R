# Compare paired runs and fixed-model fits. Each file is written in the results directory.

# Report run-level diagnostics for one cohort, leaving all thresholds explicit.
describeRuns <- function(x, cohort){
  x[,.(cohort=cohort,n=.N,passed=sum(pass),rFail=sum(maxRhat>1.05),bulkFail=sum(minBulk<200),
       rFailOnly=sum(maxRhat>1.05 & minBulk>=200),tvAboveHalfPassing=sum(tv>.5 & pass),
       tailBelow200=sum(minTail<200),r50=median(maxRhat),r90=quantile(maxRhat,.90),
       bulk10=quantile(minBulk,.10),bulk50=median(minBulk),tail10=quantile(minTail,.10),
       tail50=median(minTail),tv50=median(tv),tv90=quantile(tv,.90),tvAboveHalf=sum(tv>.5),
       disjoint=sum(disjoint),differentMAP=sum(different),oneModel=sum(single)),
    by=method]
}

# Summarize paired wins and losses. Exclude ties from both directional counts.
passTable <- function(x){
  x[,.(n=.N,MCMC=sum(pass_MCMC),MC3=sum(pass_MC3),
       both=sum(pass_MCMC & pass_MC3),onlyMCMC=sum(pass_MCMC & !pass_MC3),
       onlyMC3=sum(!pass_MCMC & pass_MC3),neither=sum(!pass_MCMC & !pass_MC3),
       gainPP=100*mean(pass_MC3-pass_MCMC),betterBulk=sum(minBulk_MC3>minBulk_MCMC),
       bulkRatio=median(minBulk_MC3/minBulk_MCMC),betterTail=sum(minTail_MC3>minTail_MCMC),
       lowerRhat=sum(maxRhat_MC3<maxRhat_MCMC),lowerTV=sum(tv_MC3<tv_MCMC),
       sameTV=sum(tv_MC3==tv_MCMC))]
}

# Compare two chains within a sampler separately from disagreement between samplers.
compareRuns <- function(sample, commonIDs, out){
  runs <- copy(sample$runs)
  runs[,level:=frank(flipflop.mu,ties.method="dense"),by=flipflop.lambda]
  runs[,highest:=level==max(level),by=flipflop.lambda]
  runs[,common:=id %in% commonIDs]
  runs[,opposite:=all(single) && uniqueN(winner)>1L,by=id]
  runs[,extreme:=common & opposite]
  fwrite(runs,file.path(out,"runs.csv"))
  w <- dcast(runs,id+truth+level+highest+flipflop.lambda+common+extreme+opposite+both~method,
             value.var=c("pass","maxRhat","minBulk","minTail","tv","different","winner"))
  sets <- list(all=w,paired=w[both==TRUE],common=w[common==TRUE],outsidePair=w[both==FALSE],
               withoutExtreme=w[extreme==FALSE],withoutOpposite=w[opposite==FALSE],
               highest=w[highest==TRUE],otherRates=w[highest==FALSE])
  for(code in names(modelNames)) sets[[code]] <- w[truth==code]
  overview <- paired <- list()
  for(name in names(sets)){
    paired[[name]] <- passTable(sets[[name]])
    overview[[name]] <- describeRuns(runs[id %in% sets[[name]]$id],name)
  }
  paired <- rbindlist(paired,idcol="cohort")
  overview <- rbindlist(overview)
  fwrite(paired,file.path(out,"paired-outcomes.csv"))
  fwrite(overview,file.path(out,"diagnostics.csv"))
  grid <- runs[,.(n=.N,muRatio=median(flipflop.mu/flipflop.lambda),
                   gammaRatio=median(flipflop.gamma/flipflop.lambda),fail=sum(!pass),
                   differentMAP=sum(different),tvAboveHalf=sum(tv>.5)),by=.(level,method)]
  fwrite(grid[order(level,method)],file.path(out,"rate-levels.csv"))
  # Check whether a single rate combination drives the pooled result. Each setting spans
  # all simulated models and replicates with that exact triple of generating rates.
  gridPairs <- runs[,.(n=.N/2,failMCMC=sum(!pass & method=="MCMC"),failMC3=sum(!pass & method=="MC3")),
                    by=rateCols]
  gridPairs[,gain:=failMCMC-failMC3]
  gridPairs[,gainWithoutSettingPP:=100*(sum(gain)-gain)/(sum(n)-n)]
  fwrite(gridPairs,file.path(out,"rate-grid.csv"))
  byParam <- sample$details[,.(runs=.N,nR=sum(is.finite(Rhat)),nBulk=sum(is.finite(essB)),
                              nTail=sum(is.finite(essT)),rFail=sum(Rhat>1.05,na.rm=TRUE),
                              bulkFail=sum(essB<200,na.rm=TRUE),tailBelow200=sum(essT<200,na.rm=TRUE),
                              bulk50=median(essB,na.rm=TRUE),tail50=median(essT,na.rm=TRUE)),
                          by=.(method,param)]
  fwrite(byParam,file.path(out,"parameter-diagnostics.csv"))
  # Test sensitivity to a topology distance that is frequently constant across draws.
  noRF <- sample$details[param!="normalized.RF",
                        .(pass=max(Rhat,na.rm=TRUE)<=1.05 && min(essB,na.rm=TRUE)>=200),
                        by=.(id,method)]
  noRF <- merge(noRF,runs[,.(id,method,original=pass)],by=c("id","method"))
  fwrite(noRF[,.(passed=sum(pass),changed=sum(pass!=original),n=.N),by=method],
         file.path(out,"without-RF.csv"))
  print(paired)
  list(grid=grid,runs=runs)
}

# Normalize within the generating model. An absent row has no denominator.
confusion <- function(x, name){
  codes <- names(modelNames)
  votes <- xtabs(weight~truth+fit,data=x[,.(weight,truth=factor(truth,codes),fit=factor(fit,codes))])
  total <- rowSums(votes)
  ans <- as.data.table(as.table(votes))
  setnames(ans,"N","votes")
  ans[,`:=`(version=name,n=as.numeric(total[as.character(truth)]))]
  ans[,proportion:=fifelse(n>0,votes/n,NA_real_)]
  ans
}

# Convert log marginal likelihoods to model probabilities under equal model priors.
probabilities <- function(logEvidence){
  x <- exp(logEvidence-max(logEvidence))
  x/sum(x)
}

# Reproduce the reference alternatives and the six sampled matrices, then compare all three methods.
compareAccuracy <- function(sample, fixed, out){
  a <- copy(fixed$scores)
  f <- a[complete==TRUE]
  # The reference contains a -Inf HME score. It contributes no vote against a finite score.
  if(any(!is.finite(f$ps) | is.na(f$hme) | f$hme==Inf) ||
     any(f[,all(hme == -Inf),by=id]$V1)) stop("Missing reference evidence")
  f[,weight:=mapWeight(ss),by=id]
  p <- merge(sample$counts,sample$runs[,.(id,method,pass,both,alignment.stemCells)],by=c("id","method"))
  commonIDs <- intersect(f$id,p[both==TRUE,id])
  if(!length(commonIDs)) stop("No complete cases passing all three methods")
  allValid <- a[pass==TRUE][,weight:=mapWeight(ss),by=id]
  trust <- copy(a)[,weight:=mapWeight(ifelse(pass,ss,-Inf)),by=id]
  hme <- copy(f)[,weight:=mapWeight(hme),by=id]
  matrices <- list(confusion(f,"Figure3"),confusion(allValid,"SS_available_valid"),
                   confusion(trust,"SS_invalid_minus_infinity"),confusion(hme,"HME_complete"),
                   confusion(f[id %in% commonIDs],"SS_common"))
  for(m in c("MCMC","MC3")){
    q <- p[method==m]
    matrices <- c(matrices,list(confusion(q,paste0(m,"_unfiltered")),
        confusion(q[pass==TRUE & alignment.stemCells!=3],paste0(m,"_filtered")),
        confusion(q[both==TRUE & alignment.stemCells!=3],paste0(m,"_paired")),
        confusion(q[id %in% commonIDs],paste0(m,"_common"))))
  }
  matrices <- rbindlist(matrices)
  stopifnot(all(abs(matrices[n>0,sum(proportion),by=.(version,truth)]$V1-1)<1e-10))
  fwrite(matrices,file.path(out,"confusion.csv"))
  fwrite(fixed$audit,file.path(out,"fixed-inputs.csv"))
  fwrite(a,file.path(out,"fixed-scores.csv"))
  fwrite(p,file.path(out,"posterior-counts.csv"))
  # The top two SS models define the close comparisons, independent of sampled model counts.
  top <- f[order(-ss,fit),.(ssWinner=paste(sort(fit[weight>0]),collapse="|"),
                            pair=paste(names(modelNames)[names(modelNames) %in% fit[1:2]],collapse=""),
                            gap=ss[1]-ss[2]),by=.(id,truth)]
  top[,common:=id %in% commonIDs]
  fwrite(top,file.path(out,"fixed-comparisons.csv"))
  pp <- dcast(p[id %in% commonIDs],id+fit~method,value.var=c("prob","weight"))
  pp <- merge(pp,f,by=c("id","fit"))
  pp[,`:=`(pSS=probabilities(ss),pPS=probabilities(ps),weightPS=mapWeight(ps)),by=id]
  results <- pp[,.(MCMC=paste(sort(fit[weight_MCMC>0]),collapse="|"),
                   MC3=paste(sort(fit[weight_MC3>0]),collapse="|"),
                   psWinner=paste(sort(fit[ps==max(ps)]),collapse="|"),
                   tvMCMC_SS=sum(abs(prob_MCMC-pSS))/2,tvMC3_SS=sum(abs(prob_MC3-pSS))/2,
                   tvSS_PS=sum(abs(pSS-pPS))/2,
                   tvBetween=sum(abs(prob_MCMC-prob_MC3))/2,
                   ssCorrect=weight[fit==truth],psCorrect=weightPS[fit==truth],mCorrect=weight_MCMC[fit==truth],
                   hCorrect=weight_MC3[fit==truth]),by=.(id,truth)]
  results <- merge(results,top[common==TRUE],by=c("id","truth"))
  fwrite(results,file.path(out,"matched-calls.csv"))
  agreement <- rbind(results,copy(results)[,truth:="all"])[,
    .(n=.N,ss=sum(ssCorrect),mcmc=sum(mCorrect),mc3=sum(hCorrect),agree=sum(MCMC==MC3),
      mOnlyCorrect=sum(mCorrect>hCorrect),hOnlyCorrect=sum(mCorrect<hCorrect),
      psCorrect=sum(psCorrect),
      bothAgainstSS=sum(MCMC==MC3 & MCMC!=ssWinner),
      gapBelowOne=sum(MCMC==MC3 & MCMC!=ssWinner & gap<1),psDiffers=sum(psWinner!=ssWinner),
      medianTV=median(tvBetween),q90TV=quantile(tvBetween,.9),largeTV=sum(tvBetween>.2),
      medianMCMC_SS=median(tvMCMC_SS),medianMC3_SS=median(tvMC3_SS),medianSS_PS=median(tvSS_PS)),
    by=truth]
  fwrite(agreement,file.path(out,"agreement.csv"))
  list(top=top,matrices=matrices,calls=results)
}

# For each fit compare the posterior median with the simulation input where units agree.
parameterEstimates <- function(d){
  estimates <- copy(d[param %in% paramNames])
  estimates[,par:=names(paramNames)[match(param,paramNames)]]
  estimates[,trueValue:=NA_real_]
  for(n in setdiff(paramNames,c("luca_branch","constant.popSize")))
    estimates[param==n,trueValue:=get(n)]
  estimates[,`:=`(errorPct=100*(median/trueValue-1),width=HDIUpper-HDILower)]
  if(any(!is.finite(estimates$width) | estimates$width<=0)) stop("Missing or zero interval width")
  estimates
}

# Within a dataset, measure B minus A and B/A using the two fixed-model posteriors.
pairEstimates <- function(z, pairCode){
  cols <- c("id","truth","par","median","width","HDIUpper","HDILower")
  x <- merge(z[fit==substr(pairCode,1,1),..cols],z[fit==substr(pairCode,2,2),..cols],
             by=c("id","truth","par"),suffixes=c("A","B"))
  x[,`:=`(comparison=pairCode,ratio=medianB/medianA,change=medianB-medianA,
          separated=HDILowerA>HDIUpperB | HDILowerB>HDIUpperA,
          relative=abs(medianB-medianA)/((widthA+widthB)/2))]
  x
}

# Distinguish directional shifts between fits from errors relative to generating values.
compareEstimates <- function(sample, fixed, top, out){
  z <- parameterEstimates(fixed$details[id %in% top$id])
  if(nrow(z)!=nrow(top)*length(modelNames)*length(paramNames) || any(!is.finite(z$median)))
    stop("Incomplete fixed-model estimates")
  fwrite(z[is.finite(errorPct),.(n=.N,medianErrorPct=median(errorPct)),by=.(truth,fit,par)],
         file.path(out,"fixed-bias.csv"))
  pairs <- combn(names(modelNames),2,paste0,collapse="")
  cmp <- rbindlist(lapply(pairs,pairEstimates,z=z))
  cmp <- merge(cmp,top,by=c("id","truth"))
  close <- cmp[common==TRUE & pair==comparison & gap<=log(10)]
  stacked <- rbindlist(list(complete=cmp,close=close),idcol="cohort")
  shifts <- stacked[,.(n=.N,medianPct=100*(median(ratio)-1),medianChange=median(change),
                       separated=sum(separated),
                       increased=sum(change>0),decreased=sum(change<0),medianFractionHDI=median(relative)),
                    by=.(cohort,comparison,par)]
  fwrite(shifts,file.path(out,"parameter-shifts.csv"))
  # Check whether model-averaged estimates shift in the same direction as the fixed fits.
  averaged <- parameterEstimates(sample$details[id %in% top[common==TRUE,id]])
  if(nrow(averaged)!=2*sum(top$common)*length(paramNames) || any(!is.finite(averaged$median)))
    stop("Incomplete sampled-model estimates")
  averaged <- merge(averaged,sample$runs[,.(id,method,winner)],by=c("id","method"))
  averaged <- merge(averaged,z[fit==truth,.(id,par,reference=median)],by=c("id","par"))
  fwrite(averaged[,.(n=.N,medianErrorPct=median(errorPct),vsTrueFitPct=100*(median(median/reference)-1),
                     vsTrueFit=median(median-reference)),by=.(truth,winner,method,par)],
         file.path(out,"sampled-bias.csv"))
  close
}

# Count paired correct calls with and without the most extreme disagreements.
compareSubsets <- function(sample,runs,out){
  x <- merge(sample$counts[truth==fit],runs[,.(id,method,both,common,opposite)],by=c("id","method"))
  sub <- list(all=x,paired=x[both==TRUE],outsidePair=x[both==FALSE],common=x[common==TRUE],
              pairedWithoutOpposite=x[both & !opposite],commonWithoutOpposite=x[common & !opposite])
  result <- rbindlist(sub,idcol="subset")[,.(n=.N,correct=sum(weight)),by=.(subset,method)]
  fwrite(result,file.path(out,"accuracy-subsets.csv"))
}

# Collect simulation identifiers, diagnostic information and fixed fits for conflicting calls.
inspectConflicts <- function(sample, fixed, runs, out){
  bad <- runs[opposite==TRUE]
  parameters <- c("flipflop.lambda","flipflop.mu","flipflop.gamma","luca_branch",
                  "likelihood","posterior","normalized.RF","normalized.wRF")
  values <- dcast(sample$details[param %in% parameters],id+method~param,value.var="median")
  setnames(values,parameters,paste0("median.",parameters))
  fwrite(merge(bad,values,by=c("id","method")),file.path(out,"opposite-models.csv"))
  fixedValues <- dcast(fixed$details[id %in% bad$id & param %in% parameters],
                       id+fit~param,value.var="median")
  fwrite(merge(fixed$scores,fixedValues,by=c("id","fit")),file.path(out,"opposite-fixed.csv"))
}
