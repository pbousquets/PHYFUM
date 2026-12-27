# Fit one reversible map per pair. Work on log(k) so either orientation gives the
# same absolute error, even when the two models differ by orders of magnitude.
pairSummary <- function(x,groups){
  x[,.(n=.N,settings=uniqueN(grid),k=exp(median(logK)),b=median(b),
       k25=quantile(k,.25),k75=quantile(k,.75),b25=quantile(b,.25),b75=quantile(b,.75),
       rateDown=sum(k<1),stemDown=sum(b<0),missingSS=sum(!is.finite(gap))),
     by=groups]
}

# Evaluate the frozen source coefficients against target posterior medians. The stem
# prediction starts with A's fitted rate, as the actual proposal would. Also evaluate
# the unchanged selector and repeat the comparison within matched design settings.
compareSizes <- function(x,sourceSize,targetSize,out){
  train <- x[cells==sourceSize]
  test <- x[cells==targetSize]
  ref <- pairSummary(train,"pair")
  fwrite(ref,file.path(out,"calibration.csv"))
  fwrite(pairSummary(x,c("cells","pair")),file.path(out,"shifts.csv"))
  fwrite(pairSummary(x,c("cells","pair","truth")),file.path(out,"by-truth.csv"))
  fwrite(pairSummary(x,c("cells","pair","band")),file.path(out,"by-gap.csv"))
  fwrite(pairSummary(x,c("cells","pair","lambda")),file.path(out,"by-lambda.csv"))
  fwrite(pairSummary(x,c("cells","pair","level")),file.path(out,"by-level.csv"))
  fwrite(pairSummary(x,c("cells","pair","lambda","mu","gamma")),file.path(out,"by-setting.csv"))
  # Positive delta means B is favored. Direction can matter even at the same magnitude.
  who <- x[is.finite(delta)]
  who[,support:=ifelse(band=="close","close",ifelse(delta>0,"second","first"))]
  fwrite(pairSummary(who,c("cells","pair","support")),file.path(out,"by-support.csv"))
  y <- merge(test,ref[,.(pair,kSource=k,bSource=b)],by="pair",all.x=TRUE)
  if(anyNA(y$kSource) || anyNA(y$bSource)) stop("No coefficients for a target pair")
  y[,`:=`(logError=abs(logK-log(kSource)),bError=abs(b-bSource),
          stemError=abs(stemB-stemA-bSource/(rateA*sqrt(kSource))))]
  fwrite(y,file.path(out,"test-predictions.csv"))
  z <- rbindlist(list(all=y,close=y[band=="close"],intermediate=y[band=="intermediate"],
                      far=y[band=="far"],unknown=y[band=="unknown"]),idcol="cohort")
  errors <- z[,.(n=.N,kTarget=exp(median(logK)),bTarget=median(b),
            fold=exp(median(logError)),fold90=exp(quantile(logError,.9)),
            kAbs=median(abs(k-kSource)),bAbs=median(bError),b90=quantile(bError,.9),
            stemAbs=median(stemError),noShiftStem=median(abs(stemB-stemA)),
            betterK=mean(logError<abs(logK)),betterB=mean(bError<abs(b)),
            betterStem=mean(stemError<abs(stemB-stemA))),by=.(cohort,pair)]
  fwrite(errors,file.path(out,"transfer.csv"))
  # Match design labels, not the observed data. Simulations at different sizes differ.
  design <- c("pair","truth",setdiff(simParams,c("alignment.stemCells","model.alignment.stemCells")))
  matched <- merge(train,test,by=design,suffixes=c("Train","Test"))
  checkKey(matched,design,"common design")
  sensitivity <- matched[,.(n=.N,kSource=exp(median(logKTrain)),bSource=median(bTrain),
                   kTarget=exp(median(logKTest)),bTarget=median(bTest),
                   medianLogRatio=median(logKTest-logKTrain),medianBChange=median(bTest-bTrain),
                   signChangeK=sum(sign(logKTrain)!=sign(logKTest)),
                   signChangeB=sum(sign(bTrain)!=sign(bTest))),by=pair]
  fwrite(sensitivity,file.path(out,"matched-design.csv"))
  ref
}

# Partial Spearman correlations. Residualize ranks against generating-model indicators
# and the other two ranked predictors. Fit absolute and signed gaps separately.
rankEffects <- function(z){
  vars <- c("lambda","level","gap","delta","logK","b")
  ranks <- vapply(z[,..vars],rank,numeric(nrow(z)))
  centered <- qr.resid(qr(model.matrix(~factor(truth),z)),ranks)
  # The inverse correlation matrix gives all three partial correlations at once.
  rho <- function(target,gapName){
    keep <- c("lambda","level",gapName,target)
    p <- cov2cor(solve(cor(centered[,keep])))
    -p[4,1:3]
  }
  c(rho("logK","gap"),rho("b","gap"),rho("logK","delta"),rho("b","delta"))
}

# Give all replicates and generating models at a rate triple the same bootstrap
# multiplicity. Intervals describe sensitivity to the tested grid, not new MCMC runs.
pairAssociations <- function(x,repeats,out){
  effects <- list()
  for(g in unique(x[,paste(cells,pair)])){
    z <- x[paste(cells,pair)==g & is.finite(gap)]
    ids <- split(seq_len(nrow(z)),z$grid)
    obs <- rankEffects(z)
    resamples <- replicate(repeats,{
      rows <- unlist(ids[sample.int(length(ids),replace=TRUE)],use.names=FALSE)
      rankEffects(z[rows])
    })
    effects[[g]] <- data.table(cells=z$cells[1],pair=z$pair[1],n=nrow(z),settings=length(ids),
          response=rep(rep(c("k","b"),each=3),2),gapType=rep(c("absolute","signed"),each=6),
          predictor=rep(c("lambda","level","evidence"),4),rho=obs,
          low=apply(resamples,1,quantile,.025),high=apply(resamples,1,quantile,.975))
  }
  tab <- rbindlist(effects)
  fwrite(tab,file.path(out,"partial-ranks.csv"))
  # Raw marginal correlations show how much the individual rates move together.
  raw <- x[is.finite(gap),.(predictor=names(.SD),
          rhoK=vapply(.SD,cor,numeric(1),y=k,method="spearman"),
          rhoB=vapply(.SD,cor,numeric(1),y=b,method="spearman")),
          by=.(cells,pair),.SDcols=c("lambda","mu","gamma","level","gap","delta")]
  fwrite(raw,file.path(out,"marginal-ranks.csv"))
  tab
}

# Check the predictive value of rates and evidence. Estimate the conditional median of
# log k and b with a simple rate power law and separate log-gap slopes for each winner.
# Exclude the generating model from prediction because it would be unknown in practice.
predictShifts <- function(z,trainSize,testSize,out){
  z <- z[is.finite(gap)]
  z[,`:=`(logLambda=log2(lambda),logRelative=log2(relative),
           favorFirst=log1p(pmax(0,-delta)),favorSecond=log1p(pmax(0,delta)))]
  models <- list(constant=character(),rates=c("logLambda","logRelative"),
                 evidence=c("favorFirst","favorSecond"),
                 both=c("logLambda","logRelative","favorFirst","favorSecond"))
  predictions <- coefficients <- list()
  for(code in unique(z$pair)){
    d <- z[pair==code]
    train <- d$cells==trainSize
    for(model in names(models)){
      design <- matrix(1,nrow(d),1,dimnames=list(NULL,"intercept"))
      if(model!="constant") design <- cbind(design,as.matrix(d[,models[[model]],with=FALSE]))
      # Fit both responses on identical training rows. An intercept alone is the median.
      estimate <- function(keep){
        # Estimate the requested conditional median using only the current training rows.
        fit <- function(y){
          if(ncol(design)==1L) return(median(y[keep]))
          quantreg::rq.fit.br(design[keep,,drop=FALSE],y[keep],tau=.5)$coefficients
        }
        cbind(logK=fit(d$logK),b=fit(d$b))
      }
      coef <- estimate(train)
      coefficients[[length(coefficients)+1L]] <- data.table(pair=code,model=model,
          term=colnames(design),logK=coef[,1],b=coef[,2])
      # Apply the full training fit to the other size. For source-size predictions,
      # withhold all generating models and replicates of the same rate triple together.
      pred <- design %*% coef
      for(setting in unique(d$grid[train])){
        held <- train & d$grid==setting
        pred[held,] <- design[held,,drop=FALSE] %*% estimate(train & !held)
      }
      predictions[[length(predictions)+1L]] <- d[,.(id,pair,cells,grid,model,logK,b,
                     predictedLogK=pred[,1],predictedB=pred[,2])]
    }
  }
  rows <- rbindlist(predictions)
  if(!all(rows$cells %in% c(trainSize,testSize)) || anyNA(rows)) stop("Check predicted coefficients")
  rows[,`:=`(errorLogK=abs(logK-predictedLogK),errorB=abs(b-predictedB))]
  baseline <- rows[model=="constant",.(id,pair,baseLogK=errorLogK,baseB=errorB)]
  rows <- merge(rows,baseline,by=c("id","pair"))
  checkKey(rows,c("id","pair","model"),"prediction")
  results <- rows[,.(n=.N,fold=exp(median(errorLogK)),errorB=median(errorB),
                   gainLogK=1-median(errorLogK)/median(baseLogK),gainB=1-median(errorB)/median(baseB),
                   winLogK=mean(errorLogK<baseLogK),winB=mean(errorB<baseB)),by=.(cells,pair,model)]
  fwrite(rbindlist(coefficients),file.path(out,"regressions.csv"))
  fwrite(rows,file.path(out,"predictions.csv"))
  fwrite(results,file.path(out,"prediction-errors.csv"))
  results
}
