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
