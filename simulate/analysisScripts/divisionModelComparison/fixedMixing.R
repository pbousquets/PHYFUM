# Compare the only matched MCMC and MC3 traces in the archive. These fits fix Split-double.
# The sampler outputs give elapsed times in different places and sometimes different units.
elapsedMinutes <- function(path){
  lines <- trimws(readLines(path,warn=FALSE))
  value <- grep("^(Time taken: )?[0-9.]+ (seconds|minutes|hours)$",lines,value=TRUE)
  if(length(value)!=1L) return(NA_real_)
  parts <- strsplit(sub("^Time taken: ","",value)," ")[[1]]
  as.numeric(parts[1])*unname(c(seconds=1/60,minutes=1,hours=60)[parts[2]])
}

# Read two independent replicates and verify pairing at state zero across methods.
readFixedMixing <- function(archive, truthCode, methodName, burnin){
  group <- paste0("S",modelNames[truthCode],"_Esplit")
  if(methodName=="MC3"){
    group <- paste0(group,"_mc3")
    archive <- file.path(archive,"alt")
  }
  folder <- file.path(archive,paste0("runs_",group))
  summaryDir <- file.path(archive,paste0("analysis_",group))
  outputs <- list.files(file.path(folder,"ologs"),pattern="^flipflopbeast_sim_3_.*\\.out$",full.names=TRUE)
  seeds <- c("666","999")
  tags <- list.files(file.path(folder,seeds[1]),pattern="^sim_3_.*\\.3cells\\.log$")
  tags <- sub("\\.log$","",tags)
  if(!length(tags)) stop("No fixed-model comparison under ",folder)
  result <- vector("list",length(tags))
  for(i in seq_along(tags)){
    tag <- tags[i]
    d <- fread(file.path(summaryDir,tag,paste0(tag,"_detailed.csv")),nThread=1)
    if(any(d$alignment.stemCells!=3)) stop("Unexpected stem cell count")
    addID(d,truthCode)
    diag <- diagnostics(d)
    chains <- list()
    timing <- startLL <- numeric()
    for(seed in seeds){
      path <- file.path(folder,seed,paste0(tag,".log"))
      x <- readFixedChain(path,burnin)
      command <- paste(readLines(path,n=3L),collapse=" ")
      if(any(x$alignment.stemCells!=3) ||
         !all(diff(x$state)==75) || x$state[1]!=0 ||
         (grepl("-mc3_chains 2 -mc3_temperatures 0.16",command,fixed=TRUE)!=(methodName=="MC3")))
        stop("Unexpected fixed-model run ",path)
      startLL[seed] <- x$likelihood[1]
      chains[[seed]] <- x[retain==TRUE]
      out <- outputs[startsWith(basename(outputs),paste0("flipflopbeast_",tag,".xml_",seed,"-"))]
      if(length(out)!=1L) stop("Unmatched stdout ",path)
      timing[seed] <- elapsedMinutes(out)
    }
    # Recompute diagnostics for the proposal coordinates and log likelihood, retaining the
    # archived tree distance diagnostics for the same screen as the six-cell analysis.
    if(!identical(chains[[1]]$state,chains[[2]]$state)) stop("Different chain grids in ",tag)
    namesInLog <- c(lambda="flipflop.lambda",stem="luca_branch",likelihood="likelihood")
    stats <- list()
    for(n in names(namesInLog)){
      y <- cbind(chains[[1]][[n]],chains[[2]][[n]])
      ref <- d[param==namesInLog[n]]
      if(nrow(ref)!=1L || abs(median(y)-ref$median)>1e-7)
        stop("Check retained ",n," values for ",tag," in ",folder)
      stats[[n]] <- data.table(param=n,rhat=rstan::Rhat(y),bulk=rstan::ess_bulk(y),
                               lag1=mean(c(cor(y[-1,1],y[-nrow(y),1]),cor(y[-1,2],y[-nrow(y),2]))),
                               reportedBulk=ref$essB)
    }
    result[[i]] <- cbind(diag,rbindlist(stats))
    result[[i]][,`:=`(truth=truthCode,method=methodName,tag=tag,n=nrow(chains[[1]]),
                       init1=startLL[1],init2=startLL[2],minutes1=timing[1],minutes2=timing[2])]
    if(i%%25==0) message(group," ",i,"/",length(tags))
  }
  rbindlist(result)
}

# Bound recorded changes using only the per-chain counts in the six-cell experiment.
# Group identical states to attain the minimum. Alternating the most frequent state with
# other states attains the maximum when that state occupies more than half of the trace.
switchBounds <- function(summaries,out){
  p <- fread(file.path(summaries,"posterior-counts.csv"))
  x <- melt(p,id.vars=c("id","truth","method","both","pass","fit"),measure.vars=c("n1","n2"),
            variable.name="chain",value.name="counts")
  chains <- x[,.(draws=sum(counts),occupied=sum(counts>0),minimum=sum(counts>0)-1,
                maximum=min(sum(counts)-1,2*(sum(counts)-max(counts)))),
              by=.(id,truth,method,both,pass,chain)]
  fwrite(chains,file.path(out,"switch-bounds.csv"))
  runs <- chains[,.(constant=sum(occupied==1),changesMin=sum(minimum),changesMax=sum(maximum)),
                 by=.(id,truth,method,both)]
  groups <- list(all=runs,paired=runs[both==TRUE],outside=runs[both==FALSE])
  table <- rbindlist(groups,idcol="cohort")[,
    .(datasets=.N,constantChains=sum(constant),bothConstant=sum(constant==2),
      oneConstant=sum(constant==1),bothVary=sum(constant==0),
      minChanges=sum(changesMin),maxChanges=sum(changesMax)),by=.(method,cohort)]
  fwrite(table,file.path(out,"switch-summary.csv"))
  table
}

# Determine whether both models of each close pair were seen in each independent chain.
# This counts visits even if a third model intervened between visits.
pairVisits <- function(summaries,plans,out){
  p <- merge(fread(file.path(summaries,"posterior-counts.csv")),plans[,.(id,pair)],by="id")
  seen <- p[fit==substr(pair,1,1) | fit==substr(pair,2,2),
            .(bothSeen=all(n1>0 & n2>0),pooled=all(n>0),pooledMass=sum(prob),
              minor=min(p1,p2)),by=.(id,method,pair)]
  if(nrow(seen)!=2L*nrow(plans)) stop("Missing sampled probabilities in the close pairs")
  fwrite(seen,file.path(out,"pair-visits.csv"))
  fwrite(seen[,.(n=.N,pooled=sum(pooled),bothSeen=sum(bothSeen),mass=median(pooledMass)),
              by=.(pair,method)],file.path(out,"pair-visit-summary.csv"))
}

# Pair the three-cell runs by truth, simulation inputs and replicate. Measure elapsed job
# minutes by summing the two independent replicates, without inferring CPU allocation.
summarizeMixing <- function(x,out){
  checkKey(x,c("id","method","param"),"three-cell trace")
  if(any(abs(x$bulk-x$reportedBulk)>1e-5)) stop("Bulk ESS differs from the archived summary")
  x[,minutes:=minutes1+minutes2]
  fwrite(x,file.path(out,"three-cell-traces.csv"))
  fwrite(x[,.(datasets=.N,failedRhat=sum(rhat>1.05),failedBulk=sum(bulk<200),
              medianMinutes=median(minutes,na.rm=TRUE),maxDiscrepancy=max(abs(bulk-reportedBulk))),
           by=.(method,param)],file.path(out,"three-cell-checks.csv"))
  w <- dcast(x,id+truth+tag+param~method,
             value.var=c("maxRhat","minBulk","minTail","pass","lag1","bulk","minutes","init1","init2"))
  if(anyNA(w[,.(pass_MC3,pass_MCMC)]) || any(abs(w$init1_MC3-w$init1_MCMC)>1e-6 |
       abs(w$init2_MC3-w$init2_MCMC)>1e-6)) stop("Three-cell datasets differ at initialization")
  w[,both:=pass_MC3 & pass_MCMC]
  groups <- list(all=w,paired=w[both==TRUE],C=w[truth=="C"],S=w[truth=="S"])
  z <- rbindlist(groups,idcol="cohort")
  paired <- z[param=="lambda",.(n=.N,mcmc=sum(pass_MCMC),mc3=sum(pass_MC3),
      both=sum(both),onlyMC3=sum(pass_MC3 & !pass_MCMC),onlyMCMC=sum(!pass_MC3 & pass_MCMC),
      neither=sum(!pass_MCMC & !pass_MC3),minBulkMCMC=median(minBulk_MCMC),minBulkMC3=median(minBulk_MC3),
      q10MCMC=quantile(minBulk_MCMC,.1),q10MC3=quantile(minBulk_MC3,.1),
      betterBulk=sum(minBulk_MC3>minBulk_MCMC),bulkRatio=median(minBulk_MC3/minBulk_MCMC),
      timed=sum(is.finite(minutes_MC3+minutes_MCMC)),
      minutesRatio=median(minutes_MC3/minutes_MCMC,na.rm=TRUE),
      efficiencyRatio=median((minBulk_MC3/minBulk_MCMC)*(minutes_MCMC/minutes_MC3),na.rm=TRUE)),
      by=cohort]
  byParam <- z[,.(n=.N,bulkMCMC=median(bulk_MCMC),bulkMC3=median(bulk_MC3),
      bulkRatio=median(bulk_MC3/bulk_MCMC),better=sum(bulk_MC3>bulk_MCMC),
      lagMCMC=median(lag1_MCMC),lagMC3=median(lag1_MC3),
      efficiencyRatio=median(bulk_MC3/bulk_MCMC*minutes_MCMC/minutes_MC3,na.rm=TRUE)),
      by=.(cohort,param)]
  fwrite(paired,file.path(out,"three-cell-pairs.csv"))
  fwrite(byParam,file.path(out,"three-cell-parameters.csv"))
  print(paired)
}
