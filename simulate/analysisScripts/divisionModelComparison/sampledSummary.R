# Verify the reconstruction against the exported estimates before comparing the samplers.
checkSampledTraces <- function(x,raw,summaries,out){
  ref <- fread(file.path(summaries,"posterior-counts.csv"))
  keys <- c("id","method","fit")
  checkKey(x$indicators,keys,"indicator")
  z <- merge(x$indicators,ref,by=keys,suffixes=c("","Ref"))
  if(nrow(z)!=nrow(ref) || nrow(z)!=nrow(x$indicators) ||
     any(z$n1!=z$n1Ref | z$n2!=z$n2Ref | z$n1+z$n2!=z$n))
    stop("Retained model counts do not reproduce the saved posterior probabilities")
  checkKey(x$chains,c("id","method","seed"),"sampled chain")
  if(any(x$chains[,.(different=.N!=2L || diff(range(startLL))>1e-7 || uniqueN(initial)!=1L),
                  by=.(id,seed)]$different)) stop("Inconsistent initial states across methods")
  ref <- raw[param %in% c("flipflop.lambda","luca_branch","likelihood"),.(id,method,param,median,Rhat,essB)]
  s <- merge(x$continuous,ref,by=c("id","method","param"))
  checks <- s[,.(datasets=.N,medianError=max(abs(median-estimate)),rhatError=max(abs(Rhat-rhat)),
                 bulkError=max(abs(essB-bulk)),differentRhat=sum((Rhat>1.05)!=(rhat>1.05))),
               by=.(method,param)]
  fwrite(checks,file.path(out,"reconstruction.csv"))
  if(nrow(s)!=nrow(ref) || nrow(s)!=nrow(x$continuous) || anyNA(checks) ||
     any(checks$medianError>1e-7 | checks$rhatError>1e-4 | checks$differentRhat>0 | checks$bulkError>1e-5))
    stop("Check continuous-parameter diagnostics against the study exports")
  invisible(checks)
}

# Compare the full rooted topology distributions, averaging seeds of equal length.
# A tree with the same clades in a different child order has the same topology key.
compareTopologies <- function(trees,out){
  x <- copy(trees)
  x[,p:=N/sum(N),by=.(id,method,seed)]
  within <- dcast(x,id+method+topology~seed,value.var="p",fill=0)
  bySeed <- within[,.(treeTV=sum(abs(`666`-`999`))/2),by=.(id,method)]
  x <- x[,.(prob=sum(p)/2),by=.(id,method,topology)]
  x[,map:=prob==max(prob),by=.(id,method)]
  byMethod <- dcast(x,id+topology~method,value.var=c("prob","map"),fill=0)
  between <- byMethod[,.(betweenTV=sum(abs(prob_MCMC-prob_MC3))/2,
                         shared=sum(prob_MCMC>0 & prob_MC3>0),
                         commonMAP=any(map_MCMC & map_MC3)),by=id]
  z <- merge(bySeed,between,by="id")
  fwrite(z,file.path(out,"topology-overlap.csv"))
  z
}

# Work with datasets as the unit. Count only changes between successive recorded states,
# including all possible destinations. Use the pooled empirical frequencies for independent
# draws so two constant chains at opposing models have a zero relative switching rate.
sampledRuns <- function(x,runs,plans,out){
  trees <- compareTopologies(x$trees,out)
  totals <- x$chains[,.(changes=sum(changes),n=sum(draws-1L),constant=sum(changes==0),
          longest=max(longest),treeChanges=sum(treeChanges),together=sum(together),
          minutes=sum(minutes),operator=mean(operator)),by=.(id,method)]
  ind <- x$indicators[,.(iid=1-sum(p^2),varying=sum(status=="varying"),
          failed=sum(status=="varying" & (bulk<200 | rhat>1.05),na.rm=TRUE),
          oneConstant=sum(status=="oneConstant")),by=.(id,method)]
  z <- merge(merge(trees,totals,by=c("id","method")),ind,by=c("id","method"))
  z <- merge(runs,z,by=c("id","method"))
  if(nrow(z)!=nrow(runs)) stop("Incomplete sampler coverage")
  if(any(x$chains$swapLines!=0)) warning("Detailed exchange records available in job output")
  z[,`:=`(close=id %in% plans[cohort=="close",id],rate=1000*changes/n,
      relative=fifelse(iid>0,changes/n/iid,NA_real_),perHour=60*changes/minutes,
      minBulkHour=60*minBulk/minutes)]
  z[,grid:=.GRP,by=rateCols]
  fwrite(z,file.path(out,"sampled-runs.csv"))
  z
}

# Keep paired denominators identical. Report both overall and restricted comparisons,
# without counting the two seeds as independent datasets.
switchSummaries <- function(z,out){
  all <- rbindlist(list(all=z,passing=z[both==TRUE],outside=z[both==FALSE],
                  highest=z[highest==TRUE],close=z[close==TRUE]),idcol="cohort")
  desc <- all[,.(datasets=.N,changes=sum(changes),intervals=sum(n),per1000=1000*sum(changes)/sum(n),
         medianChanges=median(changes),p10=quantile(changes,.1),p90=quantile(changes,.9),
         medianRate=median(rate),medianMinutes=median(minutes),zero=sum(changes==0),
         bothMoving=sum(constant==0),medianTV=median(treeTV),treeMoves=sum(treeChanges),
         bothMoves=sum(together),fixedTrees=sum(treeChanges==0),anyIndicator=sum(varying>0),
         indicatorFail=sum(failed>0),oneConstant=sum(oneConstant>0),operator=median(operator)),
         by=.(cohort,method)]
  fwrite(desc,file.path(out,"switch-summary.csv"))
  both <- dcast(all,cohort+id+grid+both~method,
         value.var=c("changes","rate","minutes","perHour","relative","minBulk","minBulkHour","constant"))
  both[,`:=`(relativeOK=is.finite(relative_MCMC) & is.finite(relative_MC3),
             active=constant_MCMC==0 & constant_MC3==0)]
  tab <- both[,.(n=.N,more=sum(changes_MC3>changes_MCMC),less=sum(changes_MC3<changes_MCMC),
        timeRatio=median(minutes_MC3/minutes_MCMC),ESSratio=median(minBulk_MC3/minBulk_MCMC),
        ESSperHour=median(minBulkHour_MC3/minBulkHour_MCMC),
        morePerHour=sum(perHour_MC3>perHour_MCMC),lessPerHour=sum(perHour_MC3<perHour_MCMC),
        active=sum(active),activeRatio=median(changes_MC3[active]/changes_MCMC[active]),
        activeHour=median(perHour_MC3[active]/perHour_MCMC[active]),
        relativeN=sum(relativeOK),relativeM=median(relative_MCMC[relativeOK]),
        relativeH=median(relative_MC3[relativeOK])),by=cohort]
  fwrite(tab,file.path(out,"switch-paired.csv"))
  list(summary=desc,paired=tab,datasets=both)
}

# For the same dataset AND model, require variation in both independent seeds under
# both samplers. This excludes models seen in only one seed and all constant indicators.
indicatorComparison <- function(x,z,out){
  key <- z[,.(id,method,both,pass,grid,minutes,close,truth)]
  v <- merge(x$indicators,key,by=c("id","method"))
  v[,eligible:=status=="varying" & is.finite(rhat) & is.finite(bulk)]
  fwrite(v[,.(n=.N,estimable=sum(eligible),fail=sum(eligible & (rhat>1.05 | bulk<200))),
            by=.(method,status)],file.path(out,"indicator-status.csv"))
  w <- dcast(v,id+fit+grid+both+close+truth~method,value.var=c("bulk","lag1","rhat","eligible","minutes","p"))
  w <- w[eligible_MCMC & eligible_MC3]
  w[,`:=`(ratio=bulk_MC3/bulk_MCMC,perHour=bulk_MC3/bulk_MCMC*minutes_MCMC/minutes_MC3)]
  fwrite(w,file.path(out,"paired-indicators.csv"))
  # D belongs to both study pairs. It provides one common indicator per close dataset.
  groups <- list(all=w,passing=w[both==TRUE],outside=w[both==FALSE],truth=w[fit==truth],
                 closeD=w[close & fit=="D"])
  tab <- rbindlist(groups,idcol="cohort")[,.(indicators=.N,datasets=uniqueN(id),
          lagM=median(lag1_MCMC),lagH=median(lag1_MC3),
          bulkM=median(bulk_MCMC),bulkH=median(bulk_MC3),ratio=median(ratio),
          hourly=median(perHour),improved=sum(ratio>1),faster=sum(perHour>1),
          lowM=sum(bulk_MCMC<200),lowH=sum(bulk_MC3<200),
          rhatM=sum(rhat_MCMC>1.05),rhatH=sum(rhat_MC3>1.05)),by=cohort]
  fwrite(tab,file.path(out,"indicator-comparison.csv"))
  y <- merge(x$continuous,key,by=c("id","method"))
  q <- dcast(y,id+param+both~method,value.var=c("minutes","bulk","rhat"))
  res <- rbindlist(list(all=q,passing=q[both==TRUE],outside=q[both==FALSE]),idcol="cohort")[,
     .(n=.N,bulkM=median(bulk_MCMC),bulkH=median(bulk_MC3),
       ratio=median(bulk_MC3/bulk_MCMC),perHour=median(bulk_MC3/bulk_MCMC*minutes_MCMC/minutes_MC3),
       lowM=sum(bulk_MCMC<200),lowH=sum(bulk_MC3<200)),by=.(cohort,param)]
  fwrite(res,file.path(out,"continuous-comparison.csv"))
  list(pairs=w,summary=tab)
}

# Give each dataset one vote when comparing model-indicator ESS with other diagnostics.
# Use only the same indicators observed to vary in both seeds of both samplers.
indicatorParameterESS <- function(pairs,details,out){
  med <- pairs[,.(MCMC=median(bulk_MCMC),MC3=median(bulk_MC3)),by=.(id,both)]
  ind <- melt(med,id.vars=c("id","both"),variable.name="method",value.name="indicator",
              variable.factor=FALSE)
  raw <- details[!param %in% c("PD_treeTopology","divisionModel"),.(id,method,param,essB)]
  checkKey(raw,c("id","method","param"),"diagnostic series")
  minimum <- raw[,.(param="minimum",essB=min(essB,na.rm=TRUE)),by=.(id,method)]
  z <- merge(ind,rbind(raw,minimum),by=c("id","method"))
  if(z[param=="minimum",.N]!=nrow(ind) || any(!is.finite(z$indicator)))
    stop("Unmatched or undefined model-indicator ESS")
  groups <- rbindlist(list(all=z,passing=z[both==TRUE]),idcol="cohort")
  tab <- groups[is.finite(essB),.(n=.N,indicatorESS=median(indicator),parameterESS=median(essB),
                lower=sum(indicator<essB),indicatorBelow200=sum(indicator<200),
                parameterBelow200=sum(essB<200)),by=.(cohort,method,param)]
  fwrite(tab,file.path(out,"indicator-parameter-ess.csv"))
  tab
}

# Describe complete interior stretches separately from the longest observed stretch, which
# may touch an endpoint. Count each unordered model pair once per adjacent recorded change.
sampledResidence <- function(x,z,out){
  steps <- x$edges[from!=to,.(switches=sum(n)),by=.(from,to,method)]
  steps[,pair:=paste0(pmin(from,to),pmax(from,to))]
  fwrite(steps,file.path(out,"transition-counts.csv"))
  visits <- x$visits[left==FALSE & right==FALSE,
           .(interior=.N,medianLength=median(as.numeric(length)),q90=quantile(length,.9),
             q99=quantile(length,.99)),by=method]
  jobs <- x$chains[,.(n=.N,active=sum(changes>0),rare=sum(changes>0 & changes<=5),
           op=median(operator),constantOp=median(operator[changes==0]),attempts=median(as.numeric(attempts)),
           longestActive=median(as.numeric(longest[changes>0])),fixedTopology=sum(treeChanges==0),
           minutes=median(minutes)),by=method]
  times <- merge(visits,jobs,by="method")
  if(any(times$interior+times$active!=steps[,sum(switches),by=method][times,on="method"]$V1))
    stop("Inconsistent residence lengths and transition totals")
  fwrite(times,file.path(out,"residence.csv"))
  extra <- z[,.(datasets=.N,estimable=sum(varying>0),flagged=sum(failed>0),
             treeDisagree=sum(treeTV>0.5),treeDisjoint=sum(treeTV>=1-1e-12)),
             by=.(method,pass,both)]
  fwrite(extra,file.path(out,"diagnostic-overlap.csv"))
  times
}

# Compare the fixed-model predictions with conditional shifts in the sampled traces.
# The medians use all visits to each side. Count direct changes separately from routes
# through other models. Restrict paired summaries to the same datasets for both samplers.
sampledShifts <- function(x,plans,out){
  pairs <- plans[cohort=="close",.(id,pair,k,b)]
  edges <- merge(x$edges,pairs,by="id")
  counts <- edges[,.(direct=sum(n[paste0(from,to)==pair | paste0(to,from)==pair]),
                     switches=sum(n[from!=to])),by=.(id,method,pair)]
  y <- merge(x$conditional,x$indicators[,.(id,method,fit,n1,n2)],by=c("id","method","fit"))
  y <- merge(y,pairs,by="id")
  y <- y[fit==substr(pair,1,1) | fit==substr(pair,2,2)]
  y[,side:=ifelse(fit==substr(pair,1,1),"A","B")]
  shifts <- dcast(y,id+method+pair+k+b~side,value.var=c("n1","n2","lambda","stem","mu","gamma"))
  shifts[,`:=`(observedK=lambda_B/lambda_A,observedB=(stem_B-stem_A)*sqrt(lambda_A*lambda_B),
            least=pmin(n1_A,n2_A,n1_B,n2_B,na.rm=FALSE))]
  shifts[is.na(least),least:=0]
  w <- merge(counts,shifts,by=c("id","method","pair"),all.x=TRUE)
  if(nrow(w)!=2L*nrow(pairs) || anyNA(w$least)) stop("Missing recorded pair")
  w[,minBoth:=min(least),by=id]
  fwrite(w,file.path(out,"within-model-shifts.csv"))
  moves <- w[,.(datasets=.N,changed=sum(direct>0),medianDirect=median(as.numeric(direct)),
           direct=sum(direct),total=sum(switches)),by=.(method,pair)]
  fwrite(moves,file.path(out,"close-switches.csv"))
  # A sensitivity analysis removes cases with fewer than 100 rows on either side in any seed.
  stats <- rbindlist(list(both=w[minBoth>=1],hundred=w[minBoth>=100]),idcol="subset")[,
        .(n=.N,k=median(k),b=median(b),medianK=median(observedK),medianB=median(observedB),
          kLower=sum(observedK<1),bHigher=sum(observedB>0)),by=.(subset,pair,method)]
  fwrite(stats,file.path(out,"conditional-shifts.csv"))
  stats
}

# Assess sensitivity to the simulation grid. Resample whole generating rate triples
# with all replicates and models, keeping matched MCMC/MC3 observations together.
sampledUncertainty <- function(sc,ic,repeats,out){
  wide <- sc$datasets[cohort=="all"]
  ind <- ic$pairs[,.(indicator=median(ratio),indicatorHour=median(perHour)),by=id]
  wide <- merge(wide,ind,by="id",all.x=TRUE)
  blocks <- split(seq_len(nrow(wide)),wide$grid)
  # Collapse indicators within dataset to avoid giving diffuse posteriors extra weight.
  summarize <- function(index){
    x <- wide[index]
    c(gain=mean(x$rate_MC3-x$rate_MCMC),time=median(x$minutes_MC3/x$minutes_MCMC),
      minBulk=median(x$minBulk_MC3/x$minBulk_MCMC),
      minBulkHour=median(x$minBulkHour_MC3/x$minBulkHour_MCMC),
      indicator=median(x$indicator,na.rm=TRUE),indicatorHour=median(x$indicatorHour,na.rm=TRUE))
  }
  boot <- replicate(repeats,summarize(unlist(sample(blocks,replace=TRUE),use.names=FALSE)))
  estimate <- summarize(seq_len(nrow(wide)))
  stats <- data.table(metric=names(estimate),point=estimate,
              lower=apply(boot,1,quantile,.025),upper=apply(boot,1,quantile,.975))
  fwrite(stats,file.path(out,"grid-sensitivity.csv"))
  stats
}
