# Use one row per forward transformation throughout the calibration figures.
pairAxis <- function(x){
  codes <- c("CD","CS","CB","DS","DB","SB")
  labels <- paste(substr(codes,1,1),"→",substr(codes,2,2))
  factor(x,rev(codes),rev(labels))
}

# Separate the two responses. Intervals resample complete rate settings.
plotPairEffects <- function(effects,out){
  z <- effects[gapType=="absolute"]
  z[,`:=`(label=pairAxis(pair),size=factor(cells,c(6,3),c("S = 6","S = 3")),
        axis=factor(predictor,c("lambda","level","evidence"),
                    c("Replacement rate λ","Paired μ/λ and γ/λ level","Absolute log evidence gap")),
        response=factor(response,c("k","b"),c("Rate multiplier k","Height coefficient b")))]
  dodge <- position_dodge(width=.58)
  p <- ggplot(z,aes(x=rho,y=label,colour=size,group=size)) +
    geom_vline(xintercept=0,linewidth=.42,colour="#72909e") +
    geom_linerange(aes(xmin=low,xmax=high),position=dodge,linewidth=.76) +
    geom_point(position=dodge,size=2.35) +
    facet_grid(response~axis) +
    scale_x_continuous(limits=c(-1,1),breaks=seq(-1,1,.5)) +
    scale_colour_manual(values=c("#0b7377","#b94d1d")) +
    labs(y=NULL,x="Partial rank correlation",colour=NULL,
         subtitle="Points show adjusted associations. Lines span the central 95% of estimates after resampling rate settings.") +
    theme_minimal(base_size=12) +
    theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_line(colour="#e6edf1"),
          legend.position="top",legend.justification="left",legend.margin=margin(0,0,6,0),
          strip.text=element_text(face="bold",colour="#17364a",size=11),
          panel.spacing=grid::unit(1.2,"lines"),axis.text.y=element_text(colour="#17364a"),
          axis.title.x=element_text(size=11,margin=margin(t=9)),plot.margin=margin(8,10,10,10),
          plot.subtitle=element_text(colour="#17364a",size=11))
  ggsave(file.path(out,"division-model-pair-effects.png"),p,device=ragg::agg_png,
         width=11,height=6.5,dpi=150,bg="white")
}

# Keep the three evidence bands visible, without mixing their unequal sampling fractions.
plotPairReplay <- function(out){
  z <- fread(file.path(out,"acceptance.csv"))[band!="unknown"]
  counts <- if(uniqueN(z$tested)==1L) paste(unique(z$tested),"datasets") else "datasets in that group"
  subtitle <- paste("Each point averages both directions on the same",counts,
                    "with coefficients from S = 6.")
  long <- melt(z,id.vars=c("pair","band"),measure.vars=c("bare","times","joint"))
  long[,`:=`(label=pairAxis(pair),band=factor(band,c("close","intermediate","far"),
          c("Gap ≤ ln(10)","ln(10) < gap ≤ 10","Gap > 10")),
        move=factor(variable,c("bare","times","joint"),
          c("Selector","Selector + heights","Selector + heights + λ")))]
  p <- ggplot(long,aes(x=value,y=label,colour=move,shape=move)) +
    geom_point(size=2.6,position=position_dodge(width=.62)) +
    facet_wrap(~band,nrow=1) +
    scale_x_continuous(limits=c(0,max(.75,long$value)),labels=scales::label_percent(accuracy=1),
                       breaks=seq(0,1,.25)) +
    scale_colour_manual(values=c("#43556d","#07817e","#bf541c")) +
    scale_shape_manual(values=c(15,16,17)) +
    labs(x="Mean conditional acceptance at S = 3",y=NULL,colour=NULL,shape=NULL,subtitle=subtitle) +
    theme_minimal(base_size=12) +
    theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_line(colour="#e6edf1"),
          strip.text=element_text(face="bold",size=11,colour="#17364a"),
          legend.position="top",legend.justification="left",legend.margin=margin(0,0,4,0),
          panel.spacing=grid::unit(1.4,"lines"),axis.text.y=element_text(colour="#17364a"),
          axis.title.x=element_text(size=11,margin=margin(t=9)),plot.margin=margin(8,12,9,10),
          plot.subtitle=element_text(colour="#17364a",size=11))
  ggsave(file.path(out,"division-model-pair-replay.png"),p,device=ragg::agg_png,
         width=11,height=4.9,dpi=150,bg="white")
}
