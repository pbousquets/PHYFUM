# Read a representative topology with the branch lengths supplied by TreeAnnotator.
mccNewick <- function(path){
  tree <- ape::read.nexus(path)
  if(!setequal(tree$tip.label,paste0("sim",1:5)) || any(tree$edge.length<=0) ||
     !ape::is.ultrametric(tree,tol=1e-7)) stop("Check MCC tree ",path)
  tree$node.label <- NULL
  ape::write.tree(tree,digits=14)
}

# Calibrate the rate multiplier and time displacement using only other rate settings.
calibrate <- function(close, runs, testTruths=c("D","S"), testPairs=NULL){
  train <- merge(close[par=="lambda" & pair %in% c("CD","DS"),.(id,pair,medianA,medianB)],
                 close[par=="stem",.(id,stem=change)],by="id")
  design <- runs[,c("id","truth",rateCols),with=FALSE]
  design[,grid:=.GRP,by=rateCols]
  train <- merge(train,design,by="id")
  train[,`:=`(logScale=log(medianB/medianA),offset=stem*sqrt(medianA*medianB))]
  # Restrict evaluation to available XMLs. Always train on all generating models.
  test <- if(is.null(testPairs)) train[truth %in% testTruths] else merge(testPairs,design,by="id")
  # Hold out all replicates and all generating models with this (lambda,mu,gamma).
  fitStep <- function(i){
    x <- train[pair==test$pair[i] & grid!=test$grid[i]]
    if(!nrow(x)) stop("No other rate settings available for ",test$pair[i])
    data.table(id=test$id[i],pair=test$pair[i],k=exp(median(x$logScale)),
               b=median(x$offset),trainingN=nrow(x))
  }
  rbindlist(lapply(seq_len(nrow(test)),fitStep))
}

# Assemble inputs from MC3 summary states. Fixed-model calibration is external to the probe.
prepareProbe <- function(study, reference, sample, close, out){
  runs <- sample$runs[method=="MC3"]
  steps <- calibrate(close,runs)
  meta <- merge(steps,runs,by="id")
  if(any(meta$alignment.stemCells!=6 | meta$nleaves!=5) || !all(meta$winner %in% names(modelNames)))
    stop("The conditional probe requires five-tip, S=6 runs with a unique MC3 MAP")
  meta[,label:=modelNames[truth]]
  meta[,tag:=sub("\\.divisionModelAveraged$","",run)]
  meta[,xml:=file.path(reference,"simulatedData",label,sub("\\.6cells$","",tag),paste0(tag,".xml"))]
  meta[,mcc:=file.path(study,"analysis_MC3",paste0("analysis_S",label,"_EdivisionModelAveraged"),
                       run,paste0(run,"_MCC.tree"))]
  paths <- c(meta$xml,meta$mcc)
  if(any(!file.exists(paths))) stop("Missing probe input ",paths[!file.exists(paths)][1])
  med <- dcast(sample$details[method=="MC3" & id %in% meta$id],id~param,value.var="median")
  setnames(med,paramNames,names(paramNames))
  x <- merge(meta,med,by="id")
  if(nrow(x)!=nrow(steps) || anyNA(x[,c(names(paramNames),"k","b"),with=FALSE]))
    stop("Incomplete parameter inputs for conditional modes")
  x[,index:=.I]
  fwrite(x[,c("index","id","truth","pair","run",rateCols,"trainingN","k","b","likelihood"),with=FALSE],
         file.path(out,"calibration.csv"))
  x[,tree:=vapply(mcc,mccNewick,character(1))]
  # Columns in the same order as DivisionModelProbe's constructor and compare method.
  fwrite(x[,.(index,xml,tree,pair,lambda,mu,gamma,delta,eta,kappa,pop,winner,k,b)],
         file.path(out,"probe-input.tsv"),sep="\t",col.names=FALSE,quote=FALSE)
}

# Match the two directions and compare log ratios before truncation at zero.
summarizeProbe <- function(out){
  meta <- fread(file.path(out,"calibration.csv"))
  cols <- c("index","from","to","initialLL","lambda",paste0("height",1:4),
            "base","bare","rate","rootRate","times","joint")
  raw <- fread(file.path(out,"probe-output.tsv"),header=FALSE,col.names=cols)
  checkKey(raw,c("index","from"),"probe direction")
  x <- merge(meta,raw,by="index")
  if(nrow(x)!=2*nrow(meta) || !all(paste0(x$from,x$to)==x$pair | paste0(x$to,x$from)==x$pair) ||
     any(!is.finite(x$bare))) stop("Incomplete mode comparison")
  # Java returns -Infinity for a rejected tree. Missing scores indicate an input error.
  if(anyNA(raw) || nrow(raw)!=nrow(x) || any(x[,.N,by=index]$N!=2L))
    stop("Unpaired or missing probe scores")
  x[,forward:=from==substr(pair,1,1)]
  x[,`:=`(better=joint>bare,delta=joint-bare)]
  # Remove Jacobians before comparing the proposed target densities with the fitted mode.
  x[,destination:=rev(base),by=index]
  x[,logScale:=ifelse(forward,log(k),-log(k))]
  x[,aboveMode:=base+pmax(bare,rate-logScale,rootRate-logScale,times,joint-logScale)-destination]
  if(any(x$aboveMode>.01)) warning("Some proposals exceed the fitted destination mode by >0.01")
  fwrite(x,file.path(out,"probe-directions.csv"))
  paired <- merge(x[forward==TRUE],x[forward==FALSE],by=c("id","pair"),suffixes=c("A","B"))
  shifts <- as.matrix(paired[,paste0("height",1:4,"B"),with=FALSE]) -
            as.matrix(paired[,paste0("height",1:4,"A"),with=FALSE])
  paired[,`:=`(allYounger=rowSums(shifts<0)==4,lambdaLower=lambdaB<lambdaA)]
  fwrite(paired[,.(n=.N,allYounger=sum(allYounger),lambdaLower=sum(lambdaLower),
                   betterBoth=sum(betterA & betterB),k=median(kA),b=median(bA)),by=pair],
         file.path(out,"probe-pairs.csv"))
  summary <- rbind(x,copy(x)[,pair:="all"])[,
    .(n=.N,rateGain=median(rate-bare),rootRateGain=median(rootRate-bare),
      timesGain=median(times-bare),jointGain=median(delta),jointVsTimes=median(joint-times),
      timesBetter=sum(times>bare),jointBetter=sum(better),jointBeatsTimes=sum(joint>times),
      invalidRoot=sum(!is.finite(rootRate)),invalidJoint=sum(!is.finite(joint)),
      lowBare=sum(bare< -3),lowJoint=sum(joint< -3)),by=pair]
  fwrite(summary,file.path(out,"probe-summary.csv"))
  print(summary)
  x
}
