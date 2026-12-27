# Match the sampler job by XML and seed, ignoring separate tree-analysis jobs.
sampleJobPath <- function(path){
  folder <- file.path(dirname(dirname(path)),"ologs")
  prefix <- paste0("flipflopbeast_",sub("[.]log$",".xml",basename(path)),"_",basename(dirname(path)),"-")
  files <- list.files(folder,pattern="^flipflopbeast_.*[.]out$")
  job <- file.path(folder,files[startsWith(files,prefix)])
  if(length(job)!=1L || !file.exists(job)) stop("Missing or ambiguous job output for ",path)
  job
}

# MC3 reports the cold operator's acceptance probability, whereas ordinary MCMC
# also reports its proposal count in the .ops file.
sampleJob <- function(path,method){
  job <- sampleJobPath(path)
  lines <- readLines(job,warn=FALSE)
  op <- "uniformInteger(divisionModel)"
  row <- grep(op,lines,fixed=TRUE,value=TRUE)
  if(length(row)!=1L) stop("Check selector operator for ",path)
  fields <- strsplit(trimws(row),"[[:space:]]+")[[1]]
  count <- NA_integer_
  if(method=="MCMC"){
    raw <- readLines(sub("[.]log$",".ops",path),warn=FALSE)
    if(!identical(trimws(row),trimws(grep(op,raw,fixed=TRUE,value=TRUE))))
      stop("Operator report mismatch for ",path)
    count <- as.integer(fields[2])
  }
  prob <- as.numeric(fields[if(method=="MCMC") 5L else 2L])
  minutes <- elapsedMinutes(job)
  if(!is.finite(prob) || prob<0 || prob>1 || !is.finite(minutes) || minutes<=0 ||
     (method=="MCMC" && (is.na(count) || count<=0))) stop("Invalid job statistics in ",job)
  data.table(minutes=minutes,operator=prob,attempts=count,swapLines=sum(grepl("Swapping chain ",lines,fixed=TRUE)))
}

# A rooted binary topology is uniquely specified by its nontrivial descendant clades.
# Sort both the tips within clades and the clades so that child rotations do not count as moves.
topologyKey <- function(newick){
  tree <- ape::read.tree(text=newick)
  if(!setequal(tree$tip.label,as.character(1:5)) || tree$Nnode!=4L || !ape::is.rooted(tree))
    stop("Invalid rooted five-tip tree ",newick)
  clades <- ape::prop.part(tree)[-1L]
  keys <- vapply(clades,function(i) paste(sort(tree$tip.label[i]),collapse=""),"")
  paste(sort(keys),collapse="/")
}

# Build the topology dictionary once per distinct Newick ordering in each worker.
traceTopology <- function(path,x,cache){
  shapes <- readTraceTrees(sub("[.]log$",".trees",path),x,which(x$retain),topologyOnly=TRUE)
  keys <- unique(shapes)
  for(key in keys) if(is.null(cache[[key]])) cache[[key]] <- topologyKey(key)
  unname(unlist(mget(keys,cache,inherits=FALSE)))[match(shapes,keys)]
}

# Compute diagnostics on the binary indicator of each model. A constant chain is
# flagged explicitly, even if the other chain has varied. Never rank the selector codes.
indicatorStats <- function(z,fitName){
  y <- (z==fitName)*1
  n <- colSums(y)
  status <- if(sum(n)==0) "absent" else if(sum(n)==length(y)) "fixed" else
    if(all(n %in% c(0,nrow(y)))) "opposed" else
    if(any(n %in% c(0,nrow(y)))) "oneConstant" else "varying"
  rhat <- bulk <- lag1 <- NA_real_
  if(status=="varying"){
    rhat <- rstan::Rhat(y)
    bulk <- rstan::ess_bulk(y)
    # Normalize the lag-one covariance by the full within-chain variance. This remains
    # defined when the only visit occurs at an endpoint.
    t <- sweep(y,2,colMeans(y))
    lag1 <- mean(colSums(t[-1,,drop=FALSE]*t[-nrow(y),,drop=FALSE])/colSums(t^2))
  }
  data.table(fit=fitName,n1=n[1],n2=n[2],p=mean(y),status=status,rhat=rhat,bulk=bulk,lag1=lag1)
}

# Describe one observed post-burn-in sequence. Segment endpoints are censored at each
# edge of the retained window. Never join seeds or include the change across burn-in.
recordedSequence <- function(log,topology,job,seed){
  x <- log[retain==TRUE]
  v <- rle(x$fit)
  n <- nrow(x)
  last <- cumsum(v$lengths)
  visits <- data.table(fit=v$values,length=v$lengths,firstState=x$state[last-v$lengths+1L],
                       lastState=x$state[last],left=seq_along(last)==1L,right=last==n)
  from <- head(x$divisionModel,-1L)
  to <- tail(x$divisionModel,-1L)
  counts <- tabulate(from*4L+to+1L,16L)
  edges <- data.table(from=rep(selectorCodes,each=4L),to=rep(selectorCodes,4L),n=counts)
  change <- from!=to
  treeChange <- head(topology,-1L)!=tail(topology,-1L)
  if(sum(counts)!=n-1L || sum(change)!=nrow(visits)-1L || sum(visits$length)!=n)
    stop("Inconsistent transition counts")
  trees <- data.table(topology=topology)[,.N,by=topology]
  t <- which(diff(log$divisionModel)!=0)
  stats <- cbind(job,data.table(seed=seed,draws=n,startLL=log$likelihood[1],initial=log$fit[1],
        first=x$fit[1],final=x$fit[n],lastChange=if(length(t)) log$state[max(t)+1L] else NA_real_,
        firstChange=if(any(change)) x$state[which(change)[1]+1L] else NA_real_,
        burnChanges=sum(diff(log$divisionModel[!log$retain])!=0),
        changes=sum(change),longest=max(v$lengths),treeChanges=sum(treeChange),
        together=sum(change & treeChange),topologies=nrow(trees),
        lambda=median(x$lambda),stem=median(x$stem),ll=median(x$likelihood),
        earlyLL=median(head(x$likelihood,n%/%2)),lateLL=median(tail(x$likelihood,n%/%2))))
  for(z in list(visits,edges,trees)) set(z,j="seed",value=seed)
  list(chains=stats,visits=visits,edges=edges,trees=trees)
}

# Analyze one sampled-model fit, with independent seeds as columns and rows in time order.
# Conditional medians use all retained visits, including short or interrupted visits.
sampleFit <- function(inputs,run,seeds,burnin,cache){
  paths <- sampleFiles(inputs,run$run,run$truth,run$method,seeds)
  logs <- lapply(paths,sampleLog,method=run$method,burnin=burnin)
  if(length(logs)!=2L || !identical(logs[[1]]$state,logs[[2]]$state))
    stop("Need two independent jobs with matching state grids for ",run$id)
  bySeed <- lapply(seq_along(seeds),function(j){
    tree <- traceTopology(paths[j],logs[[j]],cache)
    recordedSequence(logs[[j]],tree,sampleJob(paths[j],run$method),seeds[j])
  })
  result <- lapply(names(bySeed[[1]]),function(key) rbindlist(lapply(bySeed,"[[",key)))
  names(result) <- names(bySeed[[1]])
  retained <- lapply(logs,function(log) log[retain==TRUE])
  z <- cbind(retained[[1]]$fit,retained[[2]]$fit)
  result$indicators <- rbindlist(lapply(selectorCodes,function(fit) indicatorStats(z,fit)))
  params <- c(lambda="flipflop.lambda",stem="luca_branch",likelihood="likelihood")
  result$continuous <- rbindlist(lapply(names(params),function(key){
    y <- cbind(retained[[1]][[key]],retained[[2]][[key]])
    data.table(param=params[key],estimate=median(y),bulk=rstan::ess_bulk(y),rhat=rstan::Rhat(y))
  }))
  x <- rbindlist(retained)
  result$conditional <- x[,.(n=.N,lambda=median(lambda),stem=median(stem),mu=median(mu),
                      gamma=median(gamma),ll=median(likelihood),root=median(treeModel.rootHeight)),by=fit]
  for(table in result){
    set(table,j="id",value=run$id)
    set(table,j="method",value=run$method)
  }
  result
}

# Workers return only summaries, observed visits and small transition tables. No random
# draws are used in this step. Split by generating model to keep memory use bounded.
readSampledTraces <- function(inputs,runs,seeds,burnin,out,workers=1L){
  checkKey(runs,c("id","method"),"sampled input")
  blocks <- split(runs,by=c("truth","method"),keep.by=TRUE)
  results <- parallel::mclapply(blocks,function(group){
    cache <- new.env(parent=emptyenv())
    fits <- lapply(seq_len(nrow(group)),function(i) sampleFit(inputs,group[i],seeds,burnin,cache))
    message("Read ",nrow(group)," ",group$method[1]," runs for ",group$truth[1])
    lapply(setNames(names(fits[[1]]),names(fits[[1]])),function(key) rbindlist(lapply(fits,"[[",key)))
  },mc.cores=workers,mc.set.seed=FALSE)
  if(any(vapply(results,function(z) !is.list(z),logical(1))))
    stop("Failed to read one or more sampler groups")
  tables <- list()
  for(key in names(results[[1]])){
    z <- rbindlist(lapply(results,"[[",key))
    fwrite(z,file.path(out,paste0(key,".csv")))
    tables[[key]] <- z
  }
  tables
}

# Compare ordered ages, since a node identifier can refer to different clades across trees.
# The original study has five contemporaneous tips and four internal nodes.
rankedHeights <- function(newick){
  tree <- ape::read.tree(text=newick)
  depth <- ape::node.depth.edgelength(tree)
  if(length(depth)!=9L || diff(range(depth[1:5]))>1e-7 || any(tree$edge.length<=0))
    stop("Invalid five-tip ultrametric tree")
  sort.int(depth[1]-depth[6:9])
}

# Inspect all seven exclusive conflicts, including visits during burn-in. Keep independent
# chain summaries and verify every reconstructed root before pooling ordered node ages.
conflictHistories <- function(inputs,summaries,seeds,burnin,out){
  x <- fread(file.path(summaries,"opposite-models.csv"))
  checkKey(x,c("id","method"),"exclusive run")
  setorder(x,-common,truth,flipflop.lambda,flipflop.mu,replicate)
  x[,case:=match(id,unique(id))]
  x[,alternative:=rev(winner),by=id]
  records <- ages <- list()
  for(i in seq_len(nrow(x))){
    run <- x[i]
    samples <- list()
    for(file in sampleFiles(inputs,run$run,run$truth,run$method,seeds)){
      seed <- basename(dirname(file))
      log <- sampleLog(file,run$method,burnin)
      rows <- which(log$retain)
      if(any(log$fit[rows]!=run$winner)) stop("Not an exclusive outcome ",file)
      trees <- readTraceTrees(sub("[.]log$",".trees",file),log,rows)
      h <- t(vapply(trees,rankedHeights,numeric(4L),USE.NAMES=FALSE))
      err <- max(abs(h[,4]-log$treeModel.rootHeight[rows]))
      if(err>1e-7) stop("Inconsistent root height for ",file)
      samples[[seed]] <- cbind(log[rows,.(lambda,stem,likelihood)],as.data.table(h))
      changed <- which(diff(log$divisionModel)!=0)
      alt <- log$state[log$fit==run$alternative]
      records[[length(records)+1L]] <- data.table(id=run$id,case=run$case,method=run$method,seed=seed,
         winner=run$winner,alternative=run$alternative,changes=length(changed),
         lastChange=if(length(changed)) log$state[max(changed)+1L] else NA_real_,
         otherVisits=length(alt),otherAfterStart=sum(alt>0),rootError=err)
    }
    pooled <- rbindlist(samples)
    setnames(pooled,paste0("V",1:4),paste0("height",1:4))
    medians <- pooled[,lapply(.SD,median)]
    if(max(abs(c(medians$lambda-run$median.flipflop.lambda,medians$stem-run$median.luca_branch,
                 medians$likelihood-run$median.likelihood)))>1e-7) stop("Conflict median mismatch")
    ages[[i]] <- cbind(run[,.(case,id,method,truth,winner)],medians)
  }
  records <- rbindlist(records)
  ages <- rbindlist(ages)
  fwrite(records,file.path(out,"conflict-history.csv"))
  fwrite(ages,file.path(out,"conflict-heights.csv"))
  ages
}
