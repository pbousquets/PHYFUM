# Probability that two distinct cells from a random daughter have the same parent.
# In an odd split, the large side loses a copy and the small side gains a third copy.
parentCollision <- function(cells,fit){
  if(any(cells<3L | cells!=floor(cells)) || !all(fit %in% c("C","D","S")))
    stop("The finite split comparison requires integer S >= 3 and fits C, D or S")
  fit <- rep_len(fit,max(length(cells),length(fit)))
  split <- (1+(cells%%2)/cells)/(cells-1)
  ifelse(fit=="C",0,ifelse(fit=="D",1/(2*cells-1),split))
}

# Convert the relative pair survival across one division to an equivalent change in lambda*time.
divisionShift <- function(cells,pair){
  a <- parentCollision(cells,substr(pair,1,1))
  b <- parentCollision(cells,substr(pair,2,2))
  (cells-1)/2*(log1p(-a)-log1p(-b))
}

# Freeze the estimated six-cell multipliers. Scale their fractional reduction by the ratio
# of theoretical shifts, keeping the empirical six-cell height coefficient as a control.
sizePredictions <- function(sizes,reference){
  x <- merge(data.table(cells=sizes,join=1L),copy(reference)[,join:=1L],by="join",
             allow.cartesian=TRUE)[,join:=NULL]
  x[,`:=`(b=divisionShift(cells,pair),theory6=divisionShift(6L,pair))]
  x[,k:=1-(1-k6)*b/theory6]
  if(any(!is.finite(x$k) | x$k<=0)) stop("Invalid rate multiplier")
  x[]
}

# Recover exact file stems from the alignment directory, including trailing decimal zeros.
alignmentTags <- function(archive,truthCode,cells){
  path <- file.path(archive,"data",paste0("xml_S",modelNames[truthCode],"_Eidentity"))
  suffix <- paste0(".",cells,"cells.xml")
  files <- list.files(path)
  files <- files[endsWith(files,suffix)]
  fields <- tstrsplit(substr(files,1,nchar(files)-nchar(suffix)),"_",fixed=TRUE)
  if(length(fields)!=8L || any(fields[[1]]!="sim")) stop("Check XML names in ",path)
  tags <- data.table(truth=truthCode,tag=sub("[.]xml$","",files))
  tags[,(simParams[1:7]):=lapply(fields[-1],as.numeric)]
  checkKey(tags,simParams[1:7],path)
  tags
}

# Match the two fits on the same simulated data. A comparison can be close for a pair
# even when another model wins or a third fit is absent. Keep these cohorts separate.
sizeFits <- function(folder,archive,cells,predictions,out){
  groups <- list()
  for(truth in names(modelNames)) for(fit in names(modelNames))
    groups[[paste(truth,fit)]] <- readFixedGroup(folder,truth,fit,cells)
  fwrite(rbindlist(lapply(groups,"[[","audit")),file.path(out,"coverage.csv"))
  scores <- rbindlist(lapply(groups,"[[","scores"))
  detail <- rbindlist(lapply(groups,"[[","details"),use.names=TRUE)
  checkKey(scores,c("id","fit"),"fixed fit")
  scores[,`:=`(complete=.N==4L && all(pass),rank=frank(-ss)),by=id]
  tags <- rbindlist(lapply(names(modelNames),alignmentTags,archive=archive,cells=cells))
  meta <- unique(detail[,c("id","truth",simParams[1:7]),with=FALSE])
  meta <- merge(meta,tags,by=c("truth",simParams[1:7]),all.x=TRUE)
  checkKey(meta,"id","simulation metadata")
  if(anyNA(meta$tag)) stop("Missing XML for a fixed fit")
  values <- dcast(detail[param %in% c("flipflop.lambda","luca_branch")],id+fit~param,value.var="median")
  fits <- merge(scores,values,by=c("id","fit"))
  if(nrow(fits)!=nrow(scores) || anyNA(fits)) stop("Incomplete fixed-fit estimates")
  contrasts <- list()
  for(code in predictions$pair){
    a <- fits[fit==substr(code,1,1)]
    b <- fits[fit==substr(code,2,2)]
    z <- merge(a,b,by=c("id","truth","complete"),suffixes=c("A","B"))
    z[,`:=`(pair=code,pass=passA & passB,gap=abs(ssA-ssB),top=rankA+rankB==3,
            observedK=flipflop.lambdaB/flipflop.lambdaA,
            observedB=(luca_branchB-luca_branchA)*sqrt(flipflop.lambdaA*flipflop.lambdaB))]
    contrasts[[code]] <- z
  }
  x <- merge(rbindlist(contrasts),meta,by=c("id","truth"))
  x <- merge(x,predictions,by="pair")
  x[,close:=pass & gap<=log(10)]
  x[,primary:=close & top & complete]
  checkKey(x,c("id","pair"),"model comparison")
  fwrite(x,file.path(out,"comparisons.csv"))
  # Empirical benchmark for the same pair. Hold out all replicates and all generating
  # models at the test rate triple. Only the primary cohort contributes to training.
  p <- x[close==TRUE]
  p[,grid:=.GRP,by=rateCols]
  p[,c("localK","localB","trainingN"):={
    keep <- p[primary==TRUE & pair==.BY$pair & grid!=.BY$grid]
    if(!nrow(keep)) stop("No independent calibration cases")
    list(exp(median(log(keep$observedK))),median(keep$observedB),nrow(keep))
  },by=.(pair,grid)]
  setorder(p,pair,id)
  fwrite(p,file.path(out,"plans.csv"))
  list(plans=p,comparisons=x,medians=fits[,.(id,fit,reference=flipflop.lambda,stem=luca_branch)])
}

# Send full-precision logged parameters to the likelihood probe. Each batch has unique
# dataset/pair keys and the same calibration for the two directions of a move.
writeSizeInputs <- function(cal,archive,group,n,burnin,cells,out){
  path <- file.path(out,group)
  if(!dir.exists(path)) dir.create(path)
  cal$plans <- cal$plans[batch==group]
  if(!nrow(cal$plans)) stop("Empty batch ",group)
  z <- fixedDraws(archive,cal,n,burnin,keepLogText=TRUE,cells=cells)
  z <- merge(z,cal$plans[,.(id,pair,k6,b6,localK,localB,cells)],by=c("id","pair"),sort=FALSE)
  checkKey(z,c("id","pair","from","seed","rowNumber"),"size test draw")
  if(nrow(z)!=n*uniqueN(z,by=c("id","pair","from","seed"))) stop("Draw count mismatch")
  z[,index:=.I]
  fwrite(z[,!"tree"],file.path(path,"draws.csv"))
  fwrite(z[,.(index,xml,tree,pair,lambda,mu,gamma,delta,eta,kappa,pop,from,k,b,
              likelihood,treeModel.rootHeight,k6,b6,localK,localB,cells)],
         file.path(path,"size-input.tsv"),sep="\t",quote=FALSE,col.names=FALSE)
}

# Each group of three changes just the rate choice at a common height coefficient.
# The two path moves are additive, with a unit Jacobian. These names follow compareSizes.
sizeMoves <- c("bare","theoryHeight","theorySixK","theory","sixHeight","six","sixNewK",
               "localHeight","localSixK","localNewK","local","path","localPath")

# Reject mismatched scores. A -Inf is legitimate only at a rate or branch-length boundary.
readSizeScores <- function(path){
  x <- fread(file.path(path,"draws.csv"))
  fields <- c("index","from","to","initialLL","initialRate",paste0("height",1:4),
             "base","depth",sizeMoves)
  s <- fread(file.path(path,"size-output.tsv"),header=FALSE,col.names=fields)
  checkKey(x,"index","input state")
  checkKey(s,"index","output state")
  y <- merge(x,s,by=c("index","from"))
  if(nrow(y)!=nrow(x) || nrow(y)!=nrow(s) || anyNA(s) ||
     any(!is.finite(y$base) | !is.finite(y$bare)) || any(abs(y$initialRate-y$lambda)>1e-10) ||
     any(!y$depth %in% c(2.4,2.6,2.8)) ||
     !all(paste0(y$from,y$to)==y$pair | paste0(y$to,y$from)==y$pair))
    stop("Incomplete or inconsistent transfer replay under ",path)
  h <- t(apply(as.matrix(y[,paste0("height",1:4),with=FALSE]),1,sort))
  q <- y$initialLL-y$lambda^2/2-drop(h %*% c(4,3,2,1))/y$pop
  y[,error:=abs(likelihood-initialLL)]
  if(max(y$error)>1e-5 || max(abs(q-y$base))>1e-6 || max(abs(h[,4]-y$treeModel.rootHeight))>1e-7)
    stop("Check archived likelihood, root and varying priors in ",path)
  forward <- y$from==substr(y$pair,1,1)
  sign <- ifelse(forward,-1,1)
  # A translation cannot change the ordering of the four internal nodes. Check both endpoints.
  multipliers <- rep(c("none","k6","k"),3)
  kNames <- c("none",multipliers,"localK","path","path")
  bNames <- c("none",rep(c("b","b6","localB"),each=3),"localB","b","localB")
  for(j in seq_along(sizeMoves)){
    kName <- kNames[j]
    newRate <- y$lambda
    if(kName=="path") newRate <- y$lambda+sign*y$depth*y$b/45
    else if(kName!="none") newRate <- y$lambda*ifelse(forward,y[[kName]],1/y[[kName]])
    shift <- if(bNames[j]=="none") 0 else sign*y[[bNames[j]]]/sqrt(y$lambda*pmax(newRate,0))
    invalid <- newRate<=0 | h[,1]+shift<=0 | h[,4]+shift>=45
    logRatio <- y[[sizeMoves[j]]]
    if(any(invalid!=(logRatio == -Inf)) || any(logRatio==Inf))
      stop("Invalid ratio or unexpected rejection for ",sizeMoves[j]," in ",path)
  }
  y
}

# Compare posterior summaries from the same two fixed fits, retaining far-apart fits as a
# sensitivity check. A single dataset may have both pairs, which are always reported separately.
summarizeSizeShifts <- function(x,out){
  groups <- list(primary=x[primary==TRUE],close=x[close==TRUE],passing=x[pass==TRUE],
                 distant=x[pass & !close],all=x)
  z <- rbindlist(groups,idcol="cohort")
  counts <- x[,.(linked=.N,passing=sum(pass),close=sum(close),primary=sum(primary)),by=.(pair,truth)]
  fwrite(counts,file.path(out,"cohorts.csv"))
  stats <- z[,.(datasets=.N,settings=uniqueN(.SD,by=rateCols),medianGap=median(gap),
     favorsA=sum(ssA>ssB),lambdaA=median(flipflop.lambdaA),lambdaB=median(flipflop.lambdaB),
     stemA=median(luca_branchA),stemB=median(luca_branchB),
     kPred=first(k),kMedian=median(observedK),k25=quantile(observedK,.25),k75=quantile(observedK,.75),
     kLower=sum(observedK<1),kError=median(abs(observedK-k)),kError6=median(abs(observedK-k6)),
     kImproved=sum(abs(observedK-k)<abs(observedK-k6)),
     bPred=first(b),bMedian=median(observedB),b25=quantile(observedB,.25),b75=quantile(observedB,.75),
     bPositive=sum(observedB>0),bError=median(abs(observedB-b)),bError6=median(abs(observedB-b6)),
     bImproved=sum(abs(observedB-b)<abs(observedB-b6))),by=.(cohort,pair)]
  fwrite(stats,file.path(out,"shifts.csv"))
  print(stats)
}

# Average over draws within each chain, then chains within a direction, the two directions
# within a dataset and finally datasets. Boundary rejections contribute zero throughout.
sizeDirections <- function(path){
  x <- readSizeScores(path)
  audit <- x[,.(draws=.N,maxError=max(error),invalidTheory=sum(theory == -Inf),
                invalidSix=sum(six == -Inf),invalidLocal=sum(local == -Inf),
                invalidPath=sum(path == -Inf)),by=.(id,pair,from)]
  fwrite(audit,file.path(path,"checks.csv"))
  for(move in sizeMoves) set(x,j=move,value=exp(pmin(0,x[[move]])))
  chains <- x[,c(list(n=.N),lapply(.SD,mean)),by=.(id,pair,from,seed),
              .SDcols=c(sizeMoves,"depth")]
  fwrite(chains,file.path(path,"chains.csv"))
  z <- chains[,c(list(draws=sum(n),chains=.N),lapply(.SD,mean)),
               by=.(id,pair,from),.SDcols=c(sizeMoves,"depth")]
  merge(z,audit[,!"draws"],by=c("id","pair","from"))
}

# Resample whole rate settings, preserving dependence across replicates, generating models
# and both directions. Hold the proposals fixed, as in the six-cell sensitivity analysis.
sizeGainRanges <- function(pairs,repeats){
  contrasts <- list(c("theory","bare"),c("theory","six"),c("local","six"),
                    c("localNewK","localSixK"),c("localNewK","localHeight"))
  result <- list()
  for(contrast in contrasts){
    delta <- pairs[[contrast[1]]]-pairs[[contrast[2]]]
    totals <- pairs[,.(n=.N,total=sum(delta[.I])),by=grid]
    # Resampling whole settings gives each dataset equal weight within the resample.
    gains <- replicate(repeats,{
      draw <- totals[sample.int(nrow(totals),replace=TRUE)]
      sum(draw$total)/sum(draw$n)
    })
    result[[paste(contrast,collapse="-")]] <- data.table(move=contrast[1],control=contrast[2],
      datasets=nrow(pairs),settings=nrow(totals),better=sum(delta>0),gain=mean(delta),
      lower=quantile(gains,.025),upper=quantile(gains,.975))
  }
  rbindlist(result)
}

# Summarize the primary and wider paired screens without pooling C/D with D/S. The same
# alignment can contribute a different pair in the wider screen, so always join by both.
summarizeSizeTest <- function(cal,groups,out,repeats){
  directions <- rbindlist(lapply(file.path(out,groups),sizeDirections))
  checkKey(directions,c("id","pair","from"),"size test direction")
  z <- merge(directions,cal$plans,by=c("id","pair"))
  if(nrow(z)!=2L*nrow(cal$plans) || nrow(z)!=nrow(directions) ||
     any(z[,.N,by=.(id,pair)]$N!=2L)) stop("Missing predicted directions")
  fwrite(z,file.path(out,"directions.csv"))
  pairs <- z[,c(list(draws=sum(draws),chains=sum(chains),maxError=max(maxError),
         invalidTheory=sum(invalidTheory),invalidSix=sum(invalidSix),invalidLocal=sum(invalidLocal),
         kPath=1-depth[from==substr(pair[1],1,1)]*b[1]/(45*flipflop.lambdaA[1]),
         bothBare=all(theory>bare),bothSix=all(theory>six),bothLoseSix=all(theory<six)),
         lapply(.SD,mean)),by=.(pair,id,truth,primary,grid),.SDcols=sizeMoves]
  fwrite(pairs,file.path(out,"datasets.csv"))
  cohorts <- list(primary=pairs[primary==TRUE],close=pairs)
  all <- rbindlist(cohorts,idcol="cohort")
  tab <- all[,c(list(datasets=.N,chains=sum(chains),draws=sum(draws),maxError=max(maxError),
                 invalidTheory=sum(invalidTheory),invalidSix=sum(invalidSix),invalidLocal=sum(invalidLocal),
                 kPath=median(kPath),bothBare=sum(bothBare),bothSix=sum(bothSix),
                 bothLoseSix=sum(bothLoseSix)),lapply(.SD,mean)),by=.(cohort,pair),.SDcols=sizeMoves]
  fwrite(tab,file.path(out,"acceptance.csv"))
  byTruth <- all[,c(list(n=.N),lapply(.SD,mean)),by=.(cohort,pair,truth),.SDcols=sizeMoves]
  fwrite(byTruth,file.path(out,"acceptance-by-truth.csv"))
  ranges <- all[,sizeGainRanges(.SD,repeats),by=.(cohort,pair)]
  fwrite(ranges,file.path(out,"paired-gains.csv"))
  print(tab)
  pairs
}

# The one-branch argument concerns terminal lengths directly. Match the five tips by
# name across fixed fits, allowing their immediate ancestors and topologies to differ.
terminalMedians <- function(path){
  draws <- fread(file.path(path,"draws.csv"),select=c("index","id","pair","from"))
  trees <- fread(file.path(path,"size-input.tsv"),header=FALSE,select=c(1,3),
                 col.names=c("index","newick"))
  if(!identical(draws$index,trees$index)) stop("Tree order mismatch in ",path)
  tips <- paste0("sim",1:5)
  # The branch leading to tip j ends at node j in an ape tree, in tip.label order.
  lengths <- vapply(trees$newick,function(newick){
    tree <- ape::read.tree(text=newick)
    if(!setequal(tips,tree$tip.label)) stop("Unexpected tip names")
    tree$edge.length[match(match(tips,tree$tip.label),tree$edge[,2])]
  },numeric(5),USE.NAMES=FALSE)
  if(any(!is.finite(lengths) | lengths<=0)) stop("Invalid terminal branches")
  draws[,(tips):=as.data.table(t(lengths))]
  draws[,lapply(.SD,median),by=.(id,pair,from),.SDcols=tips]
}

# Summarize five within-tip shifts by one median per dataset so the five tips do not
# act as independent replicates. Use the full fixed-fit rate medians as for the stem.
summarizeTerminals <- function(cal,groups,out){
  x <- rbindlist(lapply(file.path(out,groups),terminalMedians))
  x <- melt(x,id.vars=c("id","pair","from"),variable.name="tip",value.name="length")
  x[,side:=ifelse(from==substr(pair,1,1),"A","B")]
  tips <- dcast(x,id+pair+tip~side,value.var="length")
  y <- merge(tips,cal$plans[,.(id,pair,primary,flipflop.lambdaA,flipflop.lambdaB,b)],by=c("id","pair"))
  if(nrow(y)!=5L*nrow(cal$plans) || anyNA(y)) stop("Incomplete terminal comparison")
  y[,terminalB:=(A-B)*sqrt(flipflop.lambdaA*flipflop.lambdaB)]
  fwrite(y,file.path(out,"terminal-shifts.csv"))
  z <- y[,.(tipMedian=median(terminalB),predicted=b[1]),by=.(id,pair,primary)]
  summary <- rbindlist(list(primary=z[primary==TRUE],close=z),idcol="cohort")[,
    .(datasets=.N,median=median(tipMedian),q25=quantile(tipMedian,.25),
      q75=quantile(tipMedian,.75),below=sum(tipMedian<predicted)),by=.(cohort,pair)]
  fwrite(summary,file.path(out,"terminal-summary.csv"))
  print(summary)
}
