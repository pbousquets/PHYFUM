# Study exports from flipFlopRWTYSim2sampleDivisionModel.R and the Figure 3 analysis.
modelNames <- c(C="identity", D="fission", S="split", B="budding")
modelLabels <- c(C="Cloning", D="Double-split", S="Split-double", B="Budding")
simParams <- c("alignment.stemCells","flipflop.lambda","flipflop.mu","flipflop.gamma",
               "errorModel.kappaScale","nleaves","replicate","model.alignment.stemCells",
               "errorModel.deltaOffset","errorModel.etaOffset","constant.popSize")
rateCols <- c("flipflop.lambda","flipflop.mu","flipflop.gamma")
paramNames <- c(lambda="flipflop.lambda", mu="flipflop.mu", gamma="flipflop.gamma",
                stem="luca_branch", pop="constant.popSize", delta="errorModel.deltaOffset",
                eta="errorModel.etaOffset", kappa="errorModel.kappaScale")

# Confirm that each combination can be used as a unique join key.
checkKey <- function(x, cols, what){
  if(!nrow(x) || !all(cols %in% names(x)) || anyNA(x[,..cols]) || anyDuplicated(x,by=cols))
    stop("Missing or duplicate ",what," key in ",paste(cols,collapse=", "))
}

# Identify simulations by generating model and all eleven named inputs, including replicate.
addID <- function(x, truthCode){
  if(anyNA(x[,..simParams])) stop("Missing simulation metadata for ",truthCode)
  x[,truth:=truthCode]
  x[,id:=do.call(paste,c(.SD,sep="_")),.SDcols=c("truth",simParams)]
  invisible(x)
}

# Recompute the original filter on available diagnostics. The selector is assessed separately.
diagnostics <- function(d){
  checkKey(d,c("id","param"),"diagnostic")
  ans <- d[!param %in% c("PD_treeTopology","divisionModel"),
           .(maxRhat=max(Rhat,na.rm=TRUE), minBulk=min(essB,na.rm=TRUE),
             minTail=min(essT,na.rm=TRUE)),by=id]
  if(!setequal(ans$id,d$id) || any(!is.finite(ans$maxRhat) | !is.finite(ans$minBulk)))
    stop("No usable convergence diagnostics")
  ans[,pass:=maxRhat<=1.05 & minBulk>=200]
  ans
}

# Allocate one unit per dataset, split equally between exact ties.
mapWeight <- function(x){
  best <- x==max(x)
  best/sum(best)
}

# Read the individual runs once. Some directories also contain duplicate, concatenated exports.
readSampleGroup <- function(root, truthCode, sampler){
  folder <- file.path(root,paste0("analysis_S",modelNames[truthCode],"_EdivisionModelAveraged"))
  files <- list.files(folder,pattern="_divisionModel\\.csv$",full.names=TRUE,recursive=TRUE)
  if(!length(files)) stop("Missing per-run model counts under ",folder)
  details <- sub("_divisionModel\\.csv$","_detailed.csv",files)
  if(!all(file.exists(details))) stop("Missing ",details[!file.exists(details)][1])
  p <- rbindlist(lapply(files,fread),use.names=TRUE,idcol="fileIndex")
  d <- rbindlist(lapply(details,fread),use.names=TRUE,idcol="fileIndex")
  addID(p,truthCode)
  addID(d,truthCode)
  ids <- unique(p[,c("id","truth","fileIndex",simParams),with=FALSE])
  checkKey(ids,"id","simulation")
  checkKey(ids,"fileIndex","run file")
  if(!fsetequal(ids[,.(id,fileIndex)],unique(d[,.(id,fileIndex)])))
    stop("Model counts and diagnostics have different identifiers in ",folder)
  ids[,run:=sub("_divisionModel\\.csv$","",basename(files[fileIndex]))]
  ids[,fileIndex:=NULL]
  d[,`:=`(method=sampler,fileIndex=NULL)]
  p[model=="split fission",model:="split"]
  p[,fit:=names(modelNames)[match(model,modelNames)]]
  checkKey(p,c("id","chain","fit"),"posterior")
  if(!setequal(p$chain,c("1","2","pooled")) || any(p[,.N,by=id]$N!=12L) ||
     any(!is.finite(p$N) | p$N<0 | p$N!=floor(p$N))) stop("Expected two chains and four categories in ",folder)
  p[,total:=sum(N),by=.(id,chain)]
  if(any(p$total==0) || any(abs(p$posteriorProbability-p$N/p$total)>1e-8) ||
     any(p[,sum(N[chain=="pooled"])!=sum(N[chain!="pooled"]),by=.(id,fit)]$V1))
    stop("Inconsistent pooled counts in ",folder)
  counts <- dcast(p,id+truth+fit~chain,value.var="N")
  setnames(counts,c("1","2","pooled"),c("n1","n2","n"))
  counts[,`:=`(p1=n1/sum(n1),p2=n2/sum(n2),prob=n/sum(n),weight=mapWeight(n)),by=id]
  counts[,method:=sampler]
  agree <- counts[,.(draws1=sum(n1),draws2=sum(n2),tv=sum(abs(p1-p2))/2,
                     disjoint=all(n1==0 | n2==0),
                     different=!setequal(fit[n1==max(n1)],fit[n2==max(n2)]),
                     single=max(n)==sum(n),winner=paste(sort(fit[weight>0]),collapse="|")),by=id]
  runs <- merge(merge(ids,agree,by="id"),diagnostics(d),by="id")
  runs[,method:=sampler]
  list(runs=runs,counts=counts,details=d)
}

# Combine generating models within a method, then check that the sampler comparison is paired.
readSamplers <- function(study){
  folders <- c(MCMC="analysis_MCMC",MC3="analysis_MC3")
  groups <- list()
  for(sampler in names(folders)) for(code in names(modelNames)){
    groups[[paste(sampler,code)]] <- readSampleGroup(file.path(study,folders[sampler]),code,sampler)
  }
  # Stack like tables across the eight groups, preserving column names.
  combine <- function(part) rbindlist(lapply(groups,"[[",part),use.names=TRUE)
  runs <- combine("runs")
  checkKey(runs,c("method","id"),"sampled condition")
  if(!setequal(runs[method=="MCMC",id],runs[method=="MC3",id]))
    stop("MCMC and MC3 simulation grids differ")
  runs[,both:=all(pass),by=id]
  list(runs=runs,counts=combine("counts"),details=combine("details"))
}

# Parse the simulation fields from SS and PS paths, including repeated .6cells suffixes.
readEvidence <- function(file){
  ss <- fread(file)[type %in% c("SS","PS")]
  files <- sub("(\\.[0-9]+cells)+\\.mle$","",basename(ss$file))
  fields <- tstrsplit(files,"_",fixed=TRUE)
  if(length(fields)!=8L || any(fields[[1]]!="sim")) stop("Cannot parse ",file)
  ss[,(simParams[1:7]):=lapply(fields[-1],as.numeric)]
  checkKey(ss,c(simParams[1:7],"type"),file)
  dcast(ss[,c(simParams[1:7],"type","mle"),with=FALSE],...~type,value.var="mle")
}

# Recover fixed-model fits from the same three files used for each Figure 3 combination.
readFixedGroup <- function(folder, truthCode, fitCode, stemCells){
  tag <- paste0("S",modelNames[truthCode],"_E",modelNames[fitCode])
  prefix <- file.path(folder,paste0("all_",tag))
  d <- fread(paste0(prefix,"_Detailed.csv"))[alignment.stemCells %in% stemCells]
  s <- fread(paste0(prefix,"_Summary.csv"))[alignment.stemCells %in% stemCells]
  # The S=3 archive omits both reciprocal Double-split/Split-double fits.
  if(!nrow(d) && !nrow(s)) return(list(scores=NULL,details=NULL,
    audit=data.table(truth=truthCode,fit=fitCode,missingReplicate=0L,linked=0L,passed=0L)))
  ss <- readEvidence(file.path(folder,paste0("mle_",tag,".csv")))
  # Missing replicate IDs cannot be linked to the marginal likelihood by row order.
  missing <- s[is.na(replicate),.N]
  d <- d[!is.na(replicate)]
  s <- s[!is.na(replicate)]
  addID(d,truthCode)
  addID(s,truthCode)
  checkKey(s,"id",tag)
  if(!setequal(s$id,d$id)) stop("Detailed/summary ID mismatch for ",tag)
  scores <- merge(s,ss,by=simParams[1:7])
  scores <- merge(scores,diagnostics(d),by="id")
  scores <- scores[is.finite(SS),.(id,truth,fit=fitCode,ss=SS,ps=PS,hme=lML,pass)]
  d <- d[id %in% scores$id]
  d[,fit:=fitCode]
  audit <- data.table(truth=truthCode,fit=fitCode,missingReplicate=missing,
                      linked=nrow(scores),passed=sum(scores$pass))
  list(scores=scores,details=d,audit=audit)
}

# Restrict the reference to conditions present in the sampled study, using S != 3.
readFixed <- function(folder, runs){
  eligible <- runs[alignment.stemCells!=3]
  groups <- list()
  for(truth in names(modelNames)) for(fit in names(modelNames))
    groups[[paste(truth,fit)]] <- readFixedGroup(folder,truth,fit,unique(eligible$alignment.stemCells))
  scores <- rbindlist(lapply(groups,"[[","scores"))
  scores <- scores[id %in% eligible$id]
  checkKey(scores,c("id","fit"),"fixed-model fit")
  scores[,complete:=.N==length(modelNames) && all(pass),by=id]
  d <- rbindlist(lapply(groups,"[[","details"),use.names=TRUE)
  list(scores=scores,details=d[id %in% scores$id],audit=rbindlist(lapply(groups,"[[","audit")))
}
