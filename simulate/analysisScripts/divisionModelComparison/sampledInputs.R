# The selector is an integer category. Its order differs from the display order in modelNames.
selectorCodes <- c("C","B","D","S")

# Locate the two independent jobs by seed, matching the XML basename from the original exports.
sampleFiles <- function(inputs,run,truth,method,seeds){
  group <- file.path(inputs,paste0("runs_",method),paste0("runs_S",modelNames[truth],"_EdivisionModelAveraged"))
  files <- file.path(group,seeds,paste0(run,".log"))
  if(!all(file.exists(files)) || !all(file.exists(sub("[.]log$",".trees",files))))
    stop("Incomplete parameter and tree traces for ",group," ",run)
  files
}

# Check the sampler, state grid and starting conditions before converting selector codes to names.
sampleLog <- function(path,method,burnin){
  x <- readFixedChain(path,burnin,sampled=TRUE)
  command <- readLines(path,n=3L)[3L]
  seed <- basename(dirname(path))
  coupled <- grepl("-mc3_chains 2 -mc3_temperatures 0.16",command,fixed=TRUE)
  if(!grepl(paste0("-seed ",seed," "),command,fixed=TRUE) || coupled!=(method=="MC3") ||
     !endsWith(trimws(command),sub("[.]log$",".xml",basename(path))) ||
     any(x$alignment.stemCells!=6) || !all(x$divisionModel %in% 0:3) ||
     x$state[1]!=0 || any(diff(x$state)!=75) || max(x$state)!=(if(method=="MC3") 749925 else 750000))
    stop("Unexpected selector, sampler or state grid in ",path)
  x[,fit:=selectorCodes[divisionModel+1L]]
  x
}

# Freeze the previous leave-one-rate-setting-out calibration. Keep the exclusive conflicts
# separate since their two directions come from different samplers.
samplePlans <- function(root,summaries){
  close <- traceCalibration(root,summaries)$plans
  conflicts <- traceCalibration(root,summaries,conflicts=TRUE)$plans
  plans <- rbindlist(list(close=close,conflict=conflicts),idcol="cohort")
  checkKey(plans,"id","selector replay plan")
  plans
}

# Small replay of the existing move from the actual states in the exclusive conflicts.
# No search over coefficients. Each chain remained in a single model after burn-in.
sampleConflictReplay <- function(inputs,archive,plans,seeds,burnin,n,here,out){
  targets <- plans[cohort=="conflict"]
  if(!nrow(targets)) return(invisible(NULL))
  path <- file.path(out,"replay")
  if(!dir.exists(path)) dir.create(path)
  draws <- list()
  for(i in seq_len(nrow(targets))){
    plan <- targets[i]
    xml <- traceXML(archive,plan$truth,plan$tag)
    for(sampler in c("MCMC","MC3")){
      for(file in sampleFiles(inputs,plan$run,plan$truth,sampler,seeds)){
        x <- sampleLog(file,sampler,burnin)
        side <- unique(x$fit[x$retain])
        if(length(side)!=1L || !grepl(side,plan$pair,fixed=TRUE))
          stop("Expected a constant trace from the calibrated pair in ",file)
        rows <- stratifiedRows(which(x$retain),n)
        z <- drawStates(x,rows,sub("[.]log$",".trees",file),plan,side,
                        xml,sampler,basename(dirname(file)),6L)
        draws[[length(draws)+1L]] <- useLoggedText(z,file)
      }
    }
  }
  writeDraws(rbindlist(draws),path)
  scoreInputs(here,path,"draw")
  x <- readReplays(path,TRUE)
  # Include invalid proposals as zero and keep the two directions separate.
  moves <- c("bare","times","joint")
  for(move in moves) set(x,j=move,value=exp(pmin(0,x[[move]])))
  chains <- x[,c(list(n=.N,maxError=max(error)),lapply(.SD,mean)),
              by=.(id,pair,method,from,to,seed),.SDcols=moves]
  if(any(chains$n!=n) || nrow(chains)!=nrow(targets)*2L*length(seeds))
    stop("Missing conflict replays")
  z <- chains[,c(list(n=sum(n),maxError=max(maxError)),lapply(.SD,mean)),
              by=.(id,pair,method,from,to),.SDcols=moves]
  fwrite(chains,file.path(path,"chains.csv"))
  fwrite(z,file.path(path,"conflicts.csv"))
  z
}
