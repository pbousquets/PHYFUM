# Read a missing fixed-fit summary from matched BEAST chains. Use the same 10% state
# cutoff and unrooted distances to truth as flipFlopRWTYDivisionModelsChainPick.R.
# The one missing study fit passes the continuous screen with all seeds retained.
summarizeUnexportedFit <- function(paths,trueTree,burnin){
  reference <- ape::read.tree(trueTree)
  params <- c(names(paramNames),"posterior","prior","coalescent","likelihood")
  if(length(paths)<2 || anyDuplicated(paths)) stop("Need independent chains for diagnostics")
  chains <- lapply(paths,function(path){
    log <- readFixedChain(path,burnin)
    rows <- which(log$retain)
    trees <- readTraceTrees(sub("[.]log$",".trees",path),log,rows)
    # Compare each retained tree to the generating tree, including pendant lengths in wRF.
    distances <- vapply(trees,function(newick){
      tree <- ape::read.tree(text=newick)
      if(!setequal(tree$tip.label,reference$tip.label)) stop("Tip mismatch in ",path)
      c(normalized.RF=phangorn::RF.dist(reference,tree,normalize=TRUE,rooted=FALSE),
        normalized.wRF=phangorn::wRF.dist(reference,tree,normalize=TRUE,rooted=FALSE))
    },numeric(2),USE.NAMES=FALSE)
    rownames(distances) <- c("normalized.RF","normalized.wRF")
    cbind(log[rows,c("state",params),with=FALSE],as.data.table(t(distances)))
  })
  if(!all(vapply(chains,function(x) identical(x$state,chains[[1]]$state),logical(1))))
    stop("Unmatched states across seeds")
  tab <- rbindlist(lapply(setdiff(names(chains[[1]]),"state"),function(p){
    x <- do.call(cbind,lapply(chains,"[[",p))
    data.table(param=p,median=median(x),Rhat=rstan::Rhat(x),essB=rstan::ess_bulk(x),
               essT=rstan::ess_tail(x))
  }))
  tab[param %in% names(paramNames),param:=unname(paramNames[param])]
  if(!all(tab[!startsWith(param,"normalized."),Rhat<=1.05 & essB>=200]))
    stop("The missing fit would require chain selection. Review the original chain picker.")
  tab
}

# Restore missing replicate numbers only when the archived per-fit records together
# reproduce every affected row of the combined export. File order is immaterial.
restoreReplicates <- function(d,archive,tag){
  missing <- d[is.na(replicate)]
  dir <- file.path(archive,paste0("analysis_",tag,"_ChainPick"))
  paths <- list.files(dir,pattern="[.]([0-9]+cells)[.]\\1_detailed[.]csv$",
                      recursive=TRUE,full.names=TRUE)
  if(!length(paths)) stop("Missing per-run files for ",tag," in ",dir)
  original <- rbindlist(lapply(paths,fread),use.names=TRUE,idcol="fileIndex")
  original[,replicate:=as.integer(replicate)]
  if(!fsetequal(missing,original[,!"fileIndex"],all=TRUE))
    stop("Per-run results differ from the unlabeled rows of ",tag)
  fields <- tstrsplit(sub("([.][0-9]+cells)+_detailed.csv$","",basename(paths)),"_",fixed=TRUE)
  if(length(fields)!=8L || any(fields[[1]]!="sim")) stop("Unexpected simulation filename")
  for(j in 1:6){
    if(any(original[[simParams[j]]]!=as.numeric(fields[[j+1L]])[original$fileIndex]))
      stop("Filename and metadata disagree in ",dir)
  }
  original[,replicate:=as.integer(fields[[8]])[fileIndex]]
  original[,fileIndex:=NULL]
  rbindlist(list(export=d[!is.na(replicate)],archive=original),idcol="source",use.names=TRUE)
}

# Assemble one record per fixed fit, retaining fits without evidence. The recovery table lists
# raw chain sets with missing exports. Their design fields come from the same simulation
# in a different fit. The rates and stem always come from the target fit itself.
readPairFits <- function(folder,archive,sizes,recoveries,out){
  fits <- list()
  for(tr in names(modelNames)) for(m in names(modelNames)){
    tag <- paste0("S",modelNames[tr],"_E",modelNames[m])
    d <- fread(file.path(folder,paste0("all_",tag,"_Detailed.csv")))[alignment.stemCells %in% sizes]
    if(!nrow(d)) next
    if(anyNA(d$replicate)){
      d <- restoreReplicates(d,archive,tag)
    } else d[,source:="export"]
    addID(d,tr)
    meta <- unique(d[,c("id","truth",simParams,"source"),with=FALSE])
    checkKey(meta,"id",tag)
    z <- merge(meta,diagnostics(d),by="id")
    params <- dcast(d[param %in% c("flipflop.lambda","luca_branch")],id~param,value.var="median")
    setnames(params,c("flipflop.lambda","luca_branch"),c("rate","stem"))
    z <- merge(z,params,by="id",all.x=TRUE)
    ss <- readEvidence(file.path(folder,paste0("mle_",tag,".csv")))
    z <- merge(z,ss,by=simParams[1:7],all.x=TRUE)
    z[,fit:=m]
    fits[[tag]] <- z
  }
  x <- rbindlist(fits,use.names=TRUE)
  for(i in seq_len(nrow(recoveries))){
    item <- recoveries[i]
    fields <- strsplit(item$simulation,"_",fixed=TRUE)[[1]]
    if(!as.numeric(fields[2]) %in% sizes) next
    key <- as.data.table(as.list(setNames(as.numeric(fields[-1]),simParams[1:7])))
    rows <- x[truth==item$truth][key,on=simParams[1:7],nomatch=0]
    if(item$fit %in% rows$fit) next
    meta <- unique(rows[,c("id","truth",simParams),with=FALSE])
    if(nrow(meta)!=1L) stop("Missing or ambiguous counterpart for ",item$simulation)
    tag <- paste0("S",modelNames[item$truth],"_E",modelNames[item$fit])
    dir <- file.path(archive,paste0("runs_",tag))
    paths <- file.path(dir,list.files(dir,pattern="^[0-9]+$"),
                       paste0(item$simulation,".",fields[2],"cells.log"))
    paths <- paths[file.exists(paths)]
    if(length(paths)!=item$chains) stop("Incomplete chain set in ",dir)
    trueTree <- file.path(archive,"data","simulationInfo",paste0(item$simulation,".tree"))
    tab <- suppressMessages(summarizeUnexportedFit(paths,trueTree,item$burnin))
    tab[,id:=meta$id]
    fwrite(tab,file.path(out,paste0("diagnostics-",tag,"-",item$simulation,".csv")))
    meta[,`:=`(source="raw",fit=item$fit,rate=tab[param=="flipflop.lambda",median],
              stem=tab[param=="luca_branch",median])]
    meta <- merge(meta,diagnostics(tab),by="id")
    evidence <- readEvidence(file.path(folder,paste0("mle_",tag,".csv")))
    x <- rbind(x,merge(meta,evidence,by=simParams[1:7],all.x=TRUE),use.names=TRUE)
  }
  checkKey(x,c("id","fit"),"fixed fit")
  if(any(!is.finite(x$rate) | x$rate<=0 | !is.finite(x$stem) | x$stem<0) ||
     any(x$alignment.stemCells!=x$model.alignment.stemCells)) stop("Invalid rate, stem or cell count")
  x[,cells:=alignment.stemCells]
  setorder(x,cells,truth,fit,id)
  fwrite(x,file.path(out,"fits.csv"))
  coverage <- x[,.(fits=.N,pass=sum(pass),missingSS=sum(!is.finite(SS)),recovered=sum(source!="export")),
                by=.(cells,truth,fit)]
  fwrite(coverage,file.path(out,"fit-coverage.csv"))
  x
}

# Match A and B within a simulation. A positive log evidence difference favors B.
# The same (lambda, mu, gamma) grid ID covers all replicates, truths and cell counts.
makePairData <- function(fits,out){
  codes <- combn(names(modelNames),2,paste0,collapse="")
  pairs <- lapply(codes,function(code){
    a <- fits[fit==substr(code,1,1),c("id","truth","cells",simParams,"pass","rate","stem","SS","PS"),with=FALSE]
    b <- fits[fit==substr(code,2,2),.(id,pass,rate,stem,SS,PS)]
    z <- merge(a,b,by="id",suffixes=c("A","B"))
    z[,`:=`(pair=code,pass=passA & passB,delta=SSB-SSA,gap=abs(SSB-SSA),
             k=rateB/rateA,logK=log(rateB/rateA),b=(stemB-stemA)*sqrt(rateA*rateB))]
    z
  })
  x <- rbindlist(pairs)
  checkKey(x,c("id","pair"),"fixed-fit pair")
  x[,grid:=.GRP,by=rateCols]
  # Each grid level couples mu/lambda with gamma/lambda. Rank the levels within
  # lambda for adjusted correlations and use the actual ratios for regression.
  x[,level:=frank(flipflop.mu,ties.method="dense"),by=flipflop.lambda]
  x[,`:=`(lambda=flipflop.lambda,mu=flipflop.mu,gamma=flipflop.gamma,
           relative=flipflop.mu/flipflop.lambda,band=fcase(!is.finite(gap),"unknown",
           gap<=log(10),"close",gap<=10,"intermediate",default="far"))]
  setorder(x,cells,pair,id)
  fwrite(x,file.path(out,"pairs.csv"))
  x[pass==TRUE]
}
