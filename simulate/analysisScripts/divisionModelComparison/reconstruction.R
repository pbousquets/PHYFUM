# Reconstruction errors for a known generating model. The summary's rooted MCC wRFdist
# differs from the detailed table's average distance over unrooted posterior trees.
fitErrors <- function(summary,detail,methodName){
  checkKey(summary,"id","MCC summary")
  if(!setequal(summary$id,detail$id) || any(!is.finite(summary$wRFdist) | summary$wRFdist<0))
    stop("Unmatched or invalid tree summaries for ",methodName)
  rates <- detail[param %in% rateCols,.(id,param,mean,median,rr)]
  checkKey(rates,c("id","param"),"rate estimate")
  truth <- melt(summary[,c("id",rateCols),with=FALSE],id.vars="id",
                variable.name="param",value.name="true",variable.factor=FALSE)
  rates <- merge(rates,truth,by=c("id","param"),all=TRUE)
  if(anyNA(rates) || any(!is.finite(as.matrix(rates[,.(true,mean,median,rr)]))) ||
     any(rates$true<=0 | rates$mean<=0) || any(abs(rates$mean/rates$true-1-rates$rr)>1e-8))
    stop("Check true values and posterior-mean errors for ",methodName)
  rates[,`:=`(rate=names(paramNames)[match(param,paramNames)],bias=100*rr,
               error=100*abs(rr),medianError=100*abs(median/true-1))]
  wide <- dcast(rates,id~rate,value.var="error")
  wide[,`:=`(average=(lambda+mu+gamma)/3,maximum=pmax(lambda,mu,gamma))]
  scores <- merge(merge(summary,wide,by="id"),diagnostics(detail),by="id")
  scores[,method:=methodName]
  rates[,method:=methodName]
  list(scores=scores,rates=rates)
}

# Check branch signs in the saved sampled-model MCC trees where present. No distances
# are recalculated. The default comparison always uses the original summary values.
minimumEdge <- function(file){
  if(!file.exists(file)) return(NA_real_)
  tr <- ape::read.nexus(file)
  if(!inherits(tr,"phylo") || !length(tr$edge.length) || any(!is.finite(tr$edge.length)))
    stop("Invalid saved MCC tree in ",file)
  min(tr$edge.length)
}

# Read the existing fixed fit, then the two sampled fits. Use the eleven simulation
# fields and generating model to link rows, independently of file order or rounding in tags.
readReconstruction <- function(root,truthCode,cells){
  label <- modelNames[[truthCode]]
  stem <- paste0("all_S",label,"_E",label)
  base <- file.path(root,"divisionModels","analyses",stem)
  s <- fread(paste0(base,"_Summary.csv"))[alignment.stemCells %in% cells]
  d <- fread(paste0(base,"_Detailed.csv"))[alignment.stemCells %in% cells]
  addID(s,truthCode)
  addID(d,truthCode)
  keep <- c("id","truth",simParams,"wRFdist")
  fits <- list(fixed=fitErrors(s[,..keep],d,"fixed"))
  for(m in c("MCMC","MC3")){
    study <- file.path(root,"sampleDivisionModelTest",paste0("analysis_",m))
    fit <- readSampleGroup(study,truthCode,m)
    runs <- fit$runs[alignment.stemCells %in% cells]
    if(!setequal(runs$id,s$id)) stop("Different simulation grids for fixed and ",m)
    prefix <- file.path(study,paste0("analysis_S",label,"_EdivisionModelAveraged"),runs$run,runs$run)
    summary <- rbindlist(lapply(paste0(prefix,"_summary.csv"),fread),use.names=TRUE)
    addID(summary,truthCode)
    if(!identical(summary$id,runs$id)) stop("Summary and directory mismatch for ",m)
    summary[,minEdge:=vapply(paste0(prefix,"_MCC.tree"),minimumEdge,numeric(1))]
    runInfo <- merge(runs[,.(id,run,winner,single,disjoint,tv)],
                     fit$counts[fit==truthCode,.(id,pTrue=prob)],by="id")
    runInfo[,`:=`(wrong=!grepl(paste0("(^|[|])",truthCode,"($|[|])"),winner),
                  exclusive=single & pTrue==0)]
    input <- merge(summary[,c(keep,"minEdge"),with=FALSE],runInfo,by="id")
    fits[[m]] <- fitErrors(input,fit$details[id %in% runs$id],m)
  }
  scores <- rbindlist(lapply(fits,"[[","scores"),use.names=TRUE,fill=TRUE)
  checkKey(scores,c("id","method"),"reconstruction")
  if(any(scores[,.N,by=id]$N!=length(fits))) stop("Incomplete matched comparisons")
  scores[,allPass:=all(pass),by=id]
  scores[,grid:=.GRP,by=rateCols]
  list(scores=scores,rates=rbindlist(lapply(fits,"[[","rates")))
}

# Subtract errors within each simulation. Positive differences indicate less accuracy
# with sampling. The rate with the largest increase need not have the largest error.
pairedErrors <- function(scores,metrics){
  reference <- scores[method=="fixed",c("id","pass",metrics),with=FALSE]
  setnames(reference,c("pass",metrics),c("fixedPass",paste0(metrics,"Fixed")))
  z <- merge(scores[method!="fixed"],reference,by="id")
  if(nrow(z)!=2L*nrow(reference)) stop("Missing reference comparisons")
  for(metric in metrics) set(z,j=paste0(metric,"Diff"),value=z[[metric]]-z[[paste0(metric,"Fixed")]])
  z[,`:=`(largestIncrease=pmax(lambdaDiff,muDiff,gammaDiff),
          largestReduction=-pmin(lambdaDiff,muDiff,gammaDiff))]
  z[]
}

# Define matched sensitivity sets. For conditional subsets the two samplers can have
# different denominators, so keep the method and number of datasets in every table.
reconstructionSets <- function(z){
  groups <- list(all=z,allPass=z[allPass==TRUE],pairPass=z[pass & fixedPass],
          sampledPass=z[pass==TRUE],fixedPass=z[fixedPass==TRUE],
          fixedScreened=z[fixedPass & !knownPoor],screenedAll=z[allPass & !knownPoor],
          fixedFail=z[fixedPass==FALSE],fixedFlagged=z[!fixedPass | knownPoor],
          sampledFail=z[pass==FALSE],singlePass=z[pass & single],
          highest=z[highest==TRUE],otherRates=z[highest==FALSE],
          wrongMAP=z[wrong==TRUE],exclusiveWrong=z[exclusive==TRUE],
          exclusiveWrongPass=z[exclusive & pass],nonnegativeMCC=z[minEdge>=0])
  rbindlist(groups,idcol="cohort")
}

# As in sim2Comparison.R, report paired signed-rank tests and descriptive regressions.
# The test concerns paired changes in error. A slope or a large P value cannot prove equivalence.
describeReconstruction <- function(groups,metrics,out){
  results <- lapply(metrics,function(metric){
    dat <- groups[,.(cohort,method,id,sampled=get(metric),fixed=get(paste0(metric,"Fixed")))]
    dat[,delta:=sampled-fixed]
    stats <- dat[,.(n=.N,fixedMedian=median(fixed),sampledMedian=median(sampled),
         fixedMean=mean(fixed),sampledMean=mean(sampled),
         fixed95=quantile(fixed,.95),sampled95=quantile(sampled,.95),
         better=sum(delta<0),tie=sum(delta==0),worse=sum(delta>0),
         meanDelta=mean(delta),medianDelta=median(delta),p90=quantile(delta,.90),
         p95=quantile(delta,.95),largest=max(delta),best=min(delta)),
         by=.(cohort,method)]
    stats[,measure:=metric]
    stats
  })
  s <- rbindlist(results)
  fwrite(s,file.path(out,"errors.csv"))
  tests <- rbindlist(lapply(metrics,function(metric){
    dat <- groups[cohort %in% c("all","allPass","screenedAll"),
                  .(cohort,method,sampled=get(metric),fixed=get(paste0(metric,"Fixed")))]
    dat[,{
      line <- lm(sampled~fixed)
      test <- wilcox.test(sampled,fixed,paired=TRUE,exact=FALSE)
      list(n=.N,measure=metric,intercept=unname(coef(line)[1]),slope=unname(coef(line)[2]),
           rSquared=summary(line)$r.squared,V=unname(test$statistic),p=test$p.value)
    },by=.(cohort,method)]
  }))
  tests[,primary:=measure %in% c("wRFdist","lambda","mu","gamma")]
  tests[primary==TRUE,pHolm:=p.adjust(p,method="holm"),by=cohort]
  fwrite(tests,file.path(out,"tests.csv"))
  s
}

# Count a dataset once even when tree and rate errors both deteriorate. Likewise,
# count improvements separately. The cutoffs are illustrative tolerances.
reconstructionRisk <- function(groups,thresholds,out){
  tab <- rbindlist(lapply(seq_len(nrow(thresholds)),function(i){
    tree <- thresholds$tree[i]
    rate <- thresholds$rate[i]
    groups[,.(treeCutoff=tree,rateCutoff=rate,n=.N,treeLoss=sum(wRFdistDiff>tree),
        lambdaLoss=sum(lambdaDiff>rate),muLoss=sum(muDiff>rate),gammaLoss=sum(gammaDiff>rate),
        anyRateLoss=sum(largestIncrease>rate),averageLoss=sum(averageDiff>rate),
        eitherLoss=sum(wRFdistDiff>tree | largestIncrease>rate),
        treeGain=sum(wRFdistDiff< -tree),anyRateGain=sum(largestReduction>rate),
        eitherGain=sum(wRFdistDiff< -tree | largestReduction>rate)),by=.(cohort,method)]
  }))
  fwrite(tab,file.path(out,"risk.csv"))
  tab
}

# Use the same resampled generating-rate triples for both methods and all outcomes.
# Keep every replicate within a selected setting and calculate the mean paired change.
reconstructionIntervals <- function(groups,metrics,repeats,out){
  samples <- list()
  for(g in c("all","allPass","fixedScreened","screenedAll")){
    dat <- groups[cohort==g]
    ids <- sort(unique(dat$grid))
    counts <- rmultinom(repeats,length(ids),rep(1,length(ids)))
    for(m in unique(dat$method)){
      x <- dat[method==m]
      cols <- paste0(metrics,"Diff")
      sums <- x[,c(list(n=.N),lapply(.SD,sum)),by=grid,.SDcols=cols][order(grid)]
      if(!identical(sums$grid,ids)) stop("Unmatched bootstrap settings")
      values <- crossprod(counts,as.matrix(sums[,..cols])) / as.numeric(crossprod(counts,sums$n))
      samples[[length(samples)+1L]] <- data.table(cohort=g,method=m,n=nrow(x),settings=length(ids),
        measure=metrics,meanDelta=colMeans(x[,..cols]),low=apply(values,2,quantile,.025),
        high=apply(values,2,quantile,.975))
    }
  }
  intervals <- rbindlist(samples)
  fwrite(intervals,file.path(out,"grid-intervals.csv"))
  intervals
}

# Check the direction of error and robustness to estimating each rate by its posterior median.
rateSummary <- function(rates,out){
  s <- rates[,.(n=.N,medianSigned=median(bias),meanSigned=mean(bias),
              medianErrorOfMean=median(error),meanErrorOfMean=mean(error),
              medianErrorOfMedian=median(medianError)),by=.(method,rate)]
  fwrite(s,file.path(out,"rate-summary.csv"))
}

# Give the two axes identical square-root scales to show small errors and keep extreme
# failures in view. Express rate errors as fractions here to share the wRF tick marks.
plotReconstruction <- function(z,out){
  measures <- c(wRFdist="Tree · wRFdist",lambda="λ · replacement",
                mu="μ · methylation",gamma="γ · demethylation")
  x <- rbindlist(lapply(names(measures),function(metric){
    unit <- if(metric=="wRFdist") 1 else 100
    z[,.(method,measure=metric,fixed=get(paste0(metric,"Fixed"))/unit,
         sampled=get(metric)/unit,pass,fixedPass,knownPoor,exclusive)]
  }))
  x[,method:=factor(method,c("MCMC","MC3"))]
  x[,measure:=factor(measure,names(measures),measures)]
  x[,status:=fcase(!fixedPass | knownPoor,"Fixed fit flagged",
                  !pass,"Sampler failed screen",default="Both passed")]
  colours <- c("Both passed"="#117776","Sampler failed screen"="#cd4e19",
               "Fixed fit flagged"="#7754a2")
  ticks <- c(0,.02,.1,.3,.6,1)
  bounds <- c(0,max(1,x$fixed,x$sampled))
  p <- ggplot(x,aes(fixed,sampled)) +
    geom_abline(slope=1,intercept=0,colour="#7b909e",linewidth=.52) +
    geom_point(aes(colour=status),size=1.7,alpha=.74) +
    geom_point(data=x[exclusive==TRUE],aes(shape="One incorrect model in both seeds"),
               size=3.4,stroke=.56,colour="#23374a") +
    facet_grid(method~measure) +
    scale_colour_manual(values=colours,breaks=names(colours)) +
    scale_shape_manual(values=1) +
    scale_x_sqrt(breaks=ticks,limits=bounds) +
    scale_y_sqrt(breaks=ticks,limits=bounds) +
    coord_fixed() +
    guides(colour=guide_legend(order=1,override.aes=list(size=2.6,alpha=1)),
           shape=guide_legend(order=2)) +
    labs(x="Error with Cloning fixed",y="Error with model sampling",
         colour=NULL,shape=NULL,
         subtitle="Above the diagonal, sampling increased error. Rate errors are fractions of the true rate (0.10 = 10%).") +
    theme_minimal(base_size=12) +
    theme(panel.grid.minor=element_blank(),panel.grid.major=element_line(colour="#e3ebef"),
          panel.spacing=grid::unit(1.2,"lines"),legend.position="top",legend.box="horizontal",
          legend.box.just="left",legend.justification="left",legend.margin=margin(0,0,6,0),
          strip.text=element_text(face="bold",size=11,colour="#223b4c"),
          strip.text.y=element_text(angle=0),axis.text=element_text(size=9),
          axis.title=element_text(size=11,colour="#223b4c"),
          axis.title.x=element_text(margin=margin(t=9)),axis.title.y=element_text(margin=margin(r=9)),
          plot.subtitle=element_text(size=11,colour="#223b4c",margin=margin(b=5)),
          plot.margin=margin(8,12,8,9))
  ggsave(file.path(out,"division-model-cloning-accuracy.png"),p,device=ragg::agg_png,
         width=12.4,height=7.1,dpi=155,bg="white")
}
