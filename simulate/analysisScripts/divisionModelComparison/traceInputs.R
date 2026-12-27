# Reconstruct the same cross-fitted shifts as the mode analysis, including the archived XMLs.
traceCalibration <- function(root, summaries, conflicts=FALSE){
  runs <- fread(file.path(summaries,"runs.csv"))[method=="MC3"]
  top <- fread(file.path(summaries,"fixed-comparisons.csv"))
  fixed <- readFixed(file.path(root,"divisionModels","analyses"),runs)
  z <- parameterEstimates(fixed$details[id %in% top$id])
  pairs <- rbind(pairEstimates(z,"CD"),pairEstimates(z,"DS"))
  close <- merge(pairs,top,by=c("id","truth"))[common & gap<=log(10) & pair==comparison]
  targets <- NULL
  if(conflicts){
    # The two samplers disagree completely. Only test pairs covered by the original move.
    x <- fread(file.path(summaries,"opposite-models.csv"))
    targets <- x[,.(pair=paste(sort(winner),collapse="")),by=id][pair %in% c("CD","DS")]
    if(!nrow(targets)) return(NULL)
  }
  steps <- calibrate(close,runs,names(modelNames),targets)
  plans <- merge(steps,runs[,c("id","truth","run",rateCols),with=FALSE],by="id")
  plans[,tag:=sub("\\.divisionModelAveraged$","",run)]
  checkKey(plans,"id","proposal calibration")
  list(plans=plans,medians=fixed$details[param=="flipflop.lambda",.(id,fit,reference=median)])
}

# Read fixed or sampled BEAST logs, retaining the cutoff state and verifying the intended design.
readFixedChain <- function(path, burnin, sampled=FALSE){
  log <- fread(path,skip="state\t",nThread=1)
  fields <- c("state","posterior","likelihood","treeModel.rootHeight","alignment.stemCells",
              "clock.rate","luca_height",unname(paramNames))
  if(("divisionModel" %in% names(log))!=sampled || !all(fields %in% names(log)) || anyNA(log[,..fields]) ||
     !all(is.finite(as.matrix(log[,..fields]))) || any(diff(log$state)<0))
    stop("Invalid log or missing fields in ",path)
  if(any(log$clock.rate!=1 | log$luca_height!=45 |
         abs(log$treeModel.rootHeight+log$luca_branch-45)>1e-6))
    stop("Unexpected clock or stem parameterization in ",path)
  log[,rowNumber:=.I]
  setnames(log,unname(paramNames),names(paramNames))
  log[,retain:=state>=max(state)*burnin]
  log
}

# Select one draw from each equal-length stratum, avoiding periodic subsampling.
stratifiedRows <- function(rows,n){
  if(length(rows)<n) stop("Too few retained states")
  edges <- floor(seq(0,length(rows),length.out=n+1))
  rows[1L+head(edges,-1L)+floor(runif(n)*diff(edges))]
}

# Match by row before thinning. Every state identifier must agree, including repeated IDs.
readTraceTrees <- function(path, log, rows, topologyOnly=FALSE){
  lines <- readLines(path,warn=FALSE)
  sel <- grep("^\\s*tree STATE_",lines)
  states <- as.numeric(sub("^\\s*tree STATE_([0-9]+).*","\\1",lines[sel],perl=TRUE))
  if(length(states)!=nrow(log) || any(states!=log$state))
    stop("Log and tree states differ in ",path)
  # BEAST logs tips by integer. Read the NEXUS translation rather than assuming the order.
  header <- trimws(lines[seq_len(sel[1]-1L)])
  tips <- grep("^[0-9]+\\s+sim[0-9]+[,;]?$",header,value=TRUE)
  key <- sub("\\s.*","",tips)
  label <- sub("[,;]$","",sub("^[0-9]+\\s+","",tips))
  if(length(tips)!=5 || anyDuplicated(key) || !setequal(label,paste0("sim",1:5)))
    stop("Expected the five simulation taxa in ",path)
  x <- sub("^.*?=\\s*(\\[&R\\]\\s*)?","",lines[sel[rows]],perl=TRUE)
  if(topologyOnly){
    # Remove branch lengths before translating the single-digit tip codes in bulk.
    if(!setequal(key,as.character(1:5))) stop("Unexpected tip codes in ",path)
    x <- gsub(":[-+.0-9Ee]+","",x,perl=TRUE)
    return(chartr(paste0(key,collapse=""),paste0(sub("^sim","",label),collapse=""),x))
  }
  for(i in seq_along(key)) x <- gsub(paste0("([,(])",key[i],":"),paste0("\\1",label[i],":"),x)
  if(any(!startsWith(x,"(")) || any(!endsWith(x,";"))) stop("Unsupported tree in ",path)
  x
}

# Use exactly the chains retained for the reference, checking against the archived medians.
fixedFiles <- function(archive, plan, fit){
  group <- paste0("S",modelNames[plan$truth],"_E",modelNames[fit])
  folder <- file.path(archive,paste0("runs_",group))
  seeds <- list.files(folder,pattern="^[0-9]+$")
  tree <- paste0(plan$tag,".trees")
  files <- file.path(folder,seeds,tree)
  # The archived Cloning simulations fitted as Budding repeat the cell-count suffix.
  if(!any(file.exists(files))){
    suffix <- sub("^.*[.]([0-9]+cells)$","\\1",plan$tag)
    tree <- paste0(plan$tag,".",suffix,".trees")
    files <- file.path(folder,seeds,tree)
  }
  files <- files[file.exists(files)]
  pick <- file.path(archive,paste0("analysis_",group,"_ChainPick"),plan$tag,
                    paste0(plan$tag,"_selectedChains.csv"))
  if(file.exists(pick)){
    selected <- fread(pick)$files
    if(any(basename(selected)!=tree)) stop("Wrong selected chain stem in ",pick)
    paths <- file.path(folder,basename(dirname(selected)),tree)
    if(!all(paths %in% files)) stop("Missing selected chains for ",group," ",plan$tag)
    files <- paths
  }
  if(length(files)<2 || anyDuplicated(files)) stop("Check fixed chains for ",group," ",plan$tag)
  files
}

# Use one alignment per dataset for both directions, then replay the logged likelihood as a check.
traceXML <- function(archive,truth,tag){
  path <- file.path(archive,"data",paste0("xml_S",modelNames[truth],"_Eidentity"),paste0(tag,".xml"))
  if(!file.exists(path)) stop("Missing alignment ",path)
  path
}

# Extract the complete source state for each proposal, including its own tree and nuisance parameters.
drawStates <- function(log, rows, treeFile, plan, fit, xml, sampler, chain, cells){
  if(any(log$alignment.stemCells!=cells)) stop("Expected S=",cells," in ",treeFile)
  trees <- readTraceTrees(treeFile,log,rows)
  x <- log[rows,c("rowNumber","state","likelihood","treeModel.rootHeight",names(paramNames)),with=FALSE]
  x[,`:=`(id=plan$id,truth=plan$truth,pair=plan$pair,from=fit,method=sampler,seed=chain,
          xml=xml,tree=trees,k=plan$k,b=plan$b)]
  x
}

# Pass selected parameter strings straight to Java to check sensitivity to decimal conversion.
useLoggedText <- function(sample,logPath){
  text <- fread(logPath,skip="state\t",colClasses="character",nThread=1)[sample$rowNumber]
  if(any(as.numeric(text$state)!=sample$state)) stop("Text replay mismatch in ",logPath)
  for(p in intersect(names(paramNames),names(sample))) set(sample,j=p,value=text[[paramNames[p]]])
  sample
}

# Recover jointly sampled coordinates from both fixed fits in each comparison.
fixedDraws <- function(archive, calibration, n, burnin, keepLogText=FALSE, cells=6L){
  plans <- calibration$plans
  draws <- list()
  for(i in seq_len(nrow(plans))){
    plan <- plans[i]
    xml <- traceXML(archive,plan$truth,plan$tag)
    for(model in strsplit(plan$pair,"")[[1]]){
      files <- fixedFiles(archive,plan,model)
      lambda <- numeric()
      stem <- numeric()
      for(path in files){
        logPath <- sub("\\.trees$",".log",path)
        log <- readFixedChain(logPath,burnin)
        retained <- which(log$retain)
        lambda <- c(lambda,log$lambda[retained])
        stem <- c(stem,log$stem[retained])
        rows <- stratifiedRows(retained,n)
        sample <- drawStates(log,rows,path,plan,model,xml,"fixed",basename(dirname(path)),cells)
        sample[,logFile:=logPath]
        if(keepLogText) sample <- useLoggedText(sample,logPath)
        draws[[length(draws)+1L]] <- sample
      }
      ref <- calibration$medians[id==plan$id & fit==model]
      if(nrow(ref)!=1L || abs(median(lambda)-ref$reference)>1e-8 ||
         ("stem" %in% names(ref) && abs(median(stem)-ref$stem)>1e-8))
        stop("Retained medians differ for ",plan$id," ",model)
    }
    if(i%%10==0) message("Read ",i," of ",nrow(plans)," fixed comparisons")
  }
  rbindlist(draws)
}

# Number the rows so the log inputs and the scores remain auditable.
writeDraws <- function(draws,out,cells=NULL){
  checkKey(draws,c("method","id","pair","from","seed","rowNumber"),"trace row")
  draws[,index:=.I]
  fwrite(draws[,!"tree"],file.path(out,"draws.csv"))
  input <- draws[,.(index,xml,tree,pair,lambda,mu,gamma,delta,eta,kappa,pop,from,k,b,
                   likelihood,treeModel.rootHeight)]
  if(!is.null(cells)) input[,stemCells:=cells]
  fwrite(input,file.path(out,"draw-input.tsv"),sep="\t",quote=FALSE,col.names=FALSE)
}

# For each exclusive sampler call, compare the constructed MCC/median state with the
# fixed-model draws of that same model on the archived data. No selector paths are assumed.
conflictInputs <- function(root,archive,summaries,out,burnin){
  sample <- readSamplers(file.path(root,"sampleDivisionModelTest"))
  x <- fread(file.path(summaries,"opposite-models.csv"))
  med <- dcast(sample$details[id %in% x$id & param %in% paramNames],
               id+method~param,value.var="median")
  setnames(med,unname(paramNames),names(paramNames))
  x <- merge(x,med,by=c("id","method"))
  x[,`:=`(index=.I,tag=sub("\\.divisionModelAveraged$","",run))]
  x[,xml:=traceXML(archive,truth,tag),by=index]
  x[,mcc:=file.path(root,"sampleDivisionModelTest",paste0("analysis_",method),
             paste0("analysis_S",modelNames[truth],"_EdivisionModelAveraged"),run,paste0(run,"_MCC.tree"))]
  x[,tree:=vapply(mcc,mccNewick,character(1))]
  rows <- checks <- list()
  for(i in seq_len(nrow(x))){
    paths <- fixedFiles(archive,x[i],x$winner[i])
    for(path in paths){
      logPath <- sub("\\.trees$",".log",path)
      log <- readFixedChain(logPath,burnin)
      # Reproduce the first, middle and last retained scores under the same XML before
      # interpreting a discrepancy between the fixed and reconstructed states.
      retained <- which(log$retain)
      chosen <- retained[c(1L,ceiling(length(retained)/2),length(retained))]
      replay <- log[chosen,.(rowNumber,state,likelihood,lambda,mu,gamma,delta,eta,kappa,pop)]
      replay <- useLoggedText(replay,logPath)
      replay[,`:=`(tree=readTraceTrees(path,log,chosen),xml=x$xml[i],winner=x$winner[i],
                  id=x$id[i],seed=basename(dirname(path)))]
      checks[[length(checks)+1L]] <- replay
      rows[[length(rows)+1L]] <- log[retain==TRUE,
        .(index=i,seed=basename(dirname(path)),n=.N,lambdaFixed=median(lambda),
          minLL=min(likelihood),medianLL=median(likelihood),maxLL=max(likelihood),
          medianFirst=median(head(likelihood,floor(.N/2))),
          medianLast=median(tail(likelihood,floor(.N/2))))]
    }
  }
  checks <- rbindlist(checks)
  checks[,index:=.I+nrow(x)]
  states <- rbindlist(list(x,checks),fill=TRUE)
  fwrite(states[,.(index,xml,tree,mode="state",lambda,mu,gamma,delta,eta,kappa,pop,winner)],
         file.path(out,"state-input.tsv"),sep="\t",quote=FALSE,col.names=FALSE)
  chains <- merge(rbindlist(rows),x[,.(index,id,truth,method,winner,lambda,median.likelihood)],by="index")
  list(chains=chains,checks=checks[,.(index,id,winner,seed,rowNumber,state,likelihood)])
}
