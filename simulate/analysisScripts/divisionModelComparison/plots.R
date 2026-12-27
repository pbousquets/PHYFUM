# Use the same discrete simulation grid for the convergence screen and the chain comparison.
plotDiagnostics <- function(grid, out){
  levels <- unique(grid[order(level),.(level,muRatio)])
  if(uniqueN(grid$n)!=1L) stop("Use proportions for an unbalanced rate grid")
  x <- melt(grid,id.vars=c("level","method"),measure.vars=c("fail","tvAboveHalf"))
  x[,metric:=factor(variable,c("fail","tvAboveHalf"),
                    c("Failed the convergence filter","Chain model frequencies differed by TV > 0.5"))]
  x[,sampler:=factor(method,c("MCMC","MC3"))]
  pos <- position_dodge(width=.82)
  p <- ggplot(x,aes(factor(level),value,fill=sampler)) +
    geom_col(position=pos,width=.74) +
    geom_text(aes(label=value),position=pos,vjust=-.42,size=3.15,colour="#21364a") +
    facet_wrap(~metric,ncol=2) +
    scale_fill_manual(values=c(MCMC="#984520",MC3="#157579")) +
    scale_x_discrete(labels=sprintf("%.2f",100*levels$muRatio)) +
    scale_y_continuous(expand=expansion(mult=c(0,.13))) +
    labs(x="Median simulated μ / λ (%) at each rate level",fill=NULL,
         y=paste0("Datasets out of ",unique(grid$n))) +
    theme_minimal(base_size=12) +
    theme(panel.grid.major.x=element_blank(),panel.grid.minor=element_blank(),
          panel.spacing=grid::unit(1.75,"lines"),legend.position="top",
          strip.text=element_text(face="bold",hjust=0,margin=margin(b=10)),
          axis.text.x=element_text(size=9),axis.title=element_text(size=11),
          axis.title.x=element_text(margin=margin(t=9)),plot.margin=margin(4,15,10,10))
  ggsave(file.path(out,"division-model-diagnostics.png"),p,device=ragg::agg_png,
         width=11,height=3.9,dpi=160,bg="white")
}

# Compare row percentages using exactly the same denominator in all three panels.
plotMatrices <- function(matrices,out){
  methods <- c(SS_common="Stepping stone",MCMC_common="MCMC",MC3_common="MC3")
  x <- matrices[version %in% names(methods)]
  x[,method:=factor(version,names(methods),methods)]
  labels <- unique(x[,.(truth,n)])
  checkKey(labels,"truth","matrix row")
  rows <- setNames(paste0(modelLabels[as.character(labels$truth)],"  (",labels$n,")"),labels$truth)
  p <- ggplot(x,aes(fit,truth,fill=proportion)) +
    geom_tile(colour="white",linewidth=1) +
    geom_text(aes(label=sprintf("%.1f",100*proportion),
                  colour=ifelse(proportion>.48,"white","#112a3d")),size=3.8) +
    facet_wrap(~method,ncol=3) +
    scale_x_discrete(limits=names(modelNames),expand=c(0,0)) +
    scale_y_discrete(limits=rev(names(modelNames)),labels=rows,expand=c(0,0)) +
    scale_colour_identity() +
    scale_fill_gradient(low="#f1f6f6",high="#00565d",limits=c(0,1),guide="none") +
    labs(x="Selected division model",y=NULL) +
    theme_minimal(base_size=12) +
    theme(panel.grid=element_blank(),strip.text=element_text(face="bold"),
          panel.spacing=grid::unit(1,"lines"),axis.text=element_text(colour="#22364a"),
          axis.title.x=element_text(size=11,margin=margin(t=8)),plot.margin=margin(8,10,8,10))
  ggsave(file.path(out,"division-model-accuracy.png"),p,device=ragg::agg_png,
         width=10,height=3.3,dpi=160,bg="white")
}

# Show one point per dataset, averaging directions equally before averaging across datasets.
plotAcceptance <- function(pairs,out){
  labels <- c(bare="Selector alone",rate="+ λ",rootRate="+ λ and root",
              times="+ all heights",joint="+ λ and all heights")
  x <- melt(pairs,id.vars=c("id","pair"),measure.vars=names(labels),
            variable.name="move",value.name="probability")
  x[,row:=length(labels)+1L-match(move,names(labels))]
  x[,panel:=paste0(if(pair[1]=="CD") "Cloning and Double-split" else "Double-split and Split-double",
                   "  (",uniqueN(id),")"),by=pair]
  m <- x[,.(probability=mean(probability)),by=.(panel,row)]
  p <- ggplot(x,aes(100*probability,row)) +
    geom_point(colour="#337782",alpha=.42,size=1.35,
               position=position_jitter(width=0,height=.14,seed=49)) +
    geom_point(data=m,shape=23,fill="#953c14",colour="white",size=3.7,stroke=.55) +
    geom_text(data=m,aes(label=sprintf("%.1f%%",100*probability)),nudge_y=.32,
              colour="#753411",fontface="bold",size=3.35) +
    facet_wrap(~panel,ncol=2) +
    scale_y_continuous(breaks=seq_along(labels),labels=rev(unname(labels)),
                       limits=c(.57,length(labels)+.62)) +
    scale_x_continuous(breaks=seq(0,100,25),limits=c(0,100)) +
    labs(x="Mean acceptance probability for a proposed change of model (%)",y=NULL) +
    theme_minimal(base_size=12) +
    theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_line(colour="#e4edec"),
          strip.text=element_text(face="bold",hjust=0,margin=margin(b=8)),
          panel.spacing=grid::unit(1.6,"lines"),axis.text=element_text(colour="#203b48"),
          axis.title.x=element_text(size=11,margin=margin(t=7)),plot.margin=margin(10,14,9,10))
  ggsave(file.path(out,"division-model-acceptance.png"),p,device=ragg::agg_png,
         width=10.4,height=4.1,dpi=160,bg="white")
}

# Show which part of the transferred move changes acceptance, holding the other part fixed.
plotSizeTransfer <- function(pairs,out){
  choices <- c("theoryHeight","theorySixK","theory","sixHeight","six","sixNewK",
               "localHeight","localSixK","localNewK")
  z <- melt(pairs[primary==TRUE],id.vars=c("id","pair"),measure.vars=choices,
            variable.name="move",value.name="acceptance")
  z[,panel:=paste0(if(pair[1]=="CD") "Cloning and Double-split" else "Double-split and Split-double",
                   "  (",uniqueN(id),")"),by=pair]
  values <- z[,.(percent=100*mean(acceptance)),by=.(panel,move)]
  values[,`:=`(row=3L-(match(move,choices)-1L)%%3L,col=1L+(match(move,choices)-1L)%/%3L)]
  p <- ggplot(values,aes(col,row,fill=percent)) +
    geom_tile(colour="white",linewidth=1.25) +
    geom_text(aes(label=sprintf("%.1f%%",percent),colour=percent>45),fontface="bold",size=4.2) +
    scale_colour_manual(values=c("FALSE"="#183342","TRUE"="white"),guide="none") +
    scale_fill_gradient(low="#f3f8f7",high="#002c32",limits=c(0,90),oob=scales::squish,guide="none") +
    facet_wrap(~panel,ncol=2) +
    scale_x_continuous(breaks=1:3,labels=c("Theory","S = 6","S = 3 fit"),expand=c(0,0)) +
    scale_y_continuous(breaks=3:1,labels=c("Unchanged λ","S = 6 multiplier","Predicted multiplier"),expand=c(0,0)) +
    labs(x="Source of the height shift",y=NULL) +
    theme_minimal(base_size=12) +
    theme(panel.grid=element_blank(),strip.text=element_text(face="bold",margin=margin(b=6)),
          panel.spacing=grid::unit(1.3,"lines"),axis.text=element_text(colour="#203b48"),
          axis.title.x=element_text(size=11,margin=margin(t=8)),plot.margin=margin(9,12,8,10))
  ggsave(file.path(out,"division-model-size-transfer.png"),p,device=ragg::agg_png,
         width=9.7,height=3.3,dpi=160,bg="white")
}

# Compare matched datasets on the same scale on both axes. Use the generating model
# for one prespecified indicator per simulation. Each sampler has two independent jobs.
plotSampledMixing <- function(sc,ic,out){
  switch <- sc$datasets[cohort=="all",.(id,both,m=changes_MCMC,h=changes_MC3)]
  actual <- ic$pairs[fit==truth]
  ess <- actual[,.(id,both,m=bulk_MCMC,h=bulk_MC3)]
  hourly <- actual[,.(id,both,m=60*bulk_MCMC/minutes_MCMC,h=60*bulk_MC3/minutes_MC3)]
  panels <- list(switch,ess,hourly)
  names(panels) <- paste0(c("Recorded changes","Indicator bulk ESS","Indicator ESS per hour"),
                          "  (",vapply(panels,nrow,integer(1)),")")
  z <- rbindlist(panels,idcol="panel")
  z[,panel:=factor(panel,levels=names(panels))]
  limits <- z[,.(v=c(0,max(m,h))),by=panel]
  ticks <- c(0,1,10,100,1000,4000)
  p <- ggplot(z,aes(m,h)) +
    geom_blank(data=limits,aes(v,v)) +
    geom_abline(slope=1,intercept=0,colour="#334851",linewidth=.5) +
    geom_point(aes(colour=both),size=1.45,alpha=.72) +
    facet_wrap(~panel,nrow=1,scales="free") +
    scale_colour_manual(values=c("TRUE"="#007b80","FALSE"="#bd4f16"),
                        breaks=c("TRUE","FALSE"),labels=c("Both passed","At least one failed")) +
    scale_x_continuous(transform="log1p",breaks=ticks) +
    scale_y_continuous(transform="log1p",breaks=ticks) +
    labs(x="MCMC",y="MC3",colour="Original diagnostic screen") +
    theme_minimal(base_size=11) +
    theme(strip.text=element_text(face="bold",margin=margin(b=7)),
          axis.text=element_text(colour="#243944"),panel.grid.minor=element_blank(),
          panel.spacing=grid::unit(1.4,"lines"),legend.position="bottom",
          plot.margin=margin(9,14,2,8))
  ggsave(file.path(out,"division-model-switching.png"),p,device=ragg::agg_png,
         width=11.1,height=4.15,dpi=160,bg="white")
}
