# MCMCMC.currentState brackets the score of the physical chain that holds the cold
# temperature before printing the usual trace. A different bracket position implies
# an odd number of accepted exchanges since the preceding snapshot.
coldSnapshots <- function(path){
  job <- sampleJobPath(path)
  lines <- readLines(job,warn=FALSE)
  if(any(grepl("-mc3_swap",lines,fixed=TRUE))) stop("Nondefault exchange schedule in ",job)
  marked <- grep("\\[[ .0-9Ee+-]+\\]",lines)
  if(!length(marked) || max(marked)>=length(lines)) stop("Missing cold scores in ",job)
  labels <- trimws(lines[marked])
  position <- ifelse(startsWith(labels,"["),1L,2L)
  fields <- tstrsplit(lines[marked+1L],"\t",fixed=TRUE)
  state <- as.numeric(fields[[1]])
  posterior <- as.numeric(fields[[2]])
  selector <- as.numeric(fields[[5]])
  cold <- as.numeric(trimws(sub("^.*\\[([^]]+)\\].*$","\\1",labels)))
  if(length(state)!=750L || !all(state==seq(0,749000,1000)) || any(!selector %in% 0:3) ||
     any(!is.finite(cold)) || any(!endsWith(labels[position==2L],"]")) ||
     any(abs(cold-posterior)>pmax(.001,abs(posterior)*1e-6)))
    stop("Inconsistent bracketed cold scores in ",job)
  data.table(state=state,position=position,fit=selectorCodes[selector+1L])
}

# Every 3,000 states the 75-state and 1,000-state records coincide. Check all these
# post-burn-in selectors before using the coarser grid to bound temperature exchanges.
exchangeHistory <- function(inputs,runs,seeds,x,out){
  jobs <- runs[method=="MC3"]
  visits <- x$visits[method=="MC3"]
  setkey(visits,id,seed,firstState)
  records <- list()
  for(i in seq_len(nrow(jobs))){
    r <- jobs[i]
    for(file in sampleFiles(inputs,r$run,r$truth,r$method,seeds)){
      s <- basename(dirname(file))
      v <- visits[.(r$id,s)]
      full <- coldSnapshots(file)
      # For exclusive conflicts only, bracket the last change seen during burn-in.
      # Flag a coincidence only if both of its logged endpoints lie in that window.
      overlap <- NA
      if(r$opposite){
        final <- x$chains[id==r$id & method=="MC3" & seed==s,lastChange]
        if(is.finite(final) && final<=min(v$firstState)){
          end <- 1000*ceiling(final/1000)
          if(final-75>=end-1000)
            overlap <- full[state==end,position]!=full[state==end-1000,position]
        }
      }
      h <- full[state>=min(v$firstState)]
      same <- h[state%%75==0]
      if(!nrow(same) || any(same$fit!=v$fit[findInterval(same$state,v$firstState)]))
        stop("Cold selector differs from trace in ",file)
      moved <- diff(h$position)!=0
      changed <- head(h$fit,-1L)!=tail(h$fit,-1L)
      records[[length(records)+1L]] <- data.table(id=r$id,seed=s,opposite=r$opposite,lastOverlap=overlap,
              constant=nrow(v)==1L,checked=nrow(same),windows=length(moved),
              different=sum(moved),differentChange=sum(moved & changed),sameChange=sum(!moved & changed))
    }
    if(i%%150L==0) message("Read cold snapshots for ",i,"/",nrow(jobs)," datasets")
  }
  z <- rbindlist(records)
  checkKey(z,c("id","seed"),"cold snapshot sequence")
  fwrite(z,file.path(out,"cold-history.csv"))
  tab <- rbindlist(list(all=z,constant=z[constant==TRUE],conflicts=z[opposite==TRUE]),idcol="cohort")[,
          .(chains=.N,checks=sum(checked),windows=sum(windows),changedChains=sum(different>0),
            medianChanges=median(as.numeric(different)),changes=sum(different),
            selectorChangedWith=sum(differentChange),selectorChangedWithout=sum(sameChange)),by=cohort]
  fwrite(tab,file.path(out,"cold-summary.csv"))
  tab
}

# The runner exchanges temperatures at a boundary before logging the next block's
# first state. A 75-state interval can therefore include at most one 100-state boundary.
# Apply the identical phase partition to MCMC as a control for the logging schedule.
exchangeWindows <- function(x,out){
  phases <- unique(x$chains[,.(method,draws)])
  if(anyDuplicated(phases$method) || uniqueN(x$visits[left==TRUE,firstState])!=1L)
    stop("Unequal retained grids within a method")
  start <- min(x$visits$firstState)
  slots <- rbindlist(lapply(seq_len(nrow(phases)),function(i){
    state <- start+75*(seq_len(phases$draws[i])-1L)
    data.table(method=phases$method[i],boundary=diff(state%/%100)>0)[,.(intervals=.N),by=.(method,boundary)]
  }))
  jumps <- x$visits[left==FALSE,
     .(changes=.N),by=.(id,method,seed,boundary=firstState%/%100>(firstState-75)%/%100)]
  byChain <- merge(x$chains[,.(id,method,seed)],slots,by="method",allow.cartesian=TRUE)
  z <- merge(byChain,jumps,by=c("id","method","seed","boundary"),all.x=TRUE)
  z[is.na(changes),changes:=0L]
  if(sum(z$changes)!=sum(x$chains$changes) || sum(z$intervals)!=sum(x$chains$draws-1L))
    stop("Inconsistent change totals at exchange boundaries")
  fwrite(z,file.path(out,"exchange-intervals.csv"))
  rates <- z[,.(intervals=sum(intervals),changes=sum(changes),rate=1000*sum(changes)/sum(intervals)),
              by=.(method,boundary)]
  fwrite(rates,file.path(out,"exchange-rates.csv"))
  rates
}
