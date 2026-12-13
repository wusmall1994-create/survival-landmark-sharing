library(ggplot2)
library(patchwork)
out <- Sys.getenv("AGE_OUT",unset="age_results")
fig <- Sys.getenv("AGE_FIG",unset="Figures")
dir.create(fig,showWarnings=FALSE)
data <- read.csv(file.path(out,"contrasts.csv"))
data$setting <- factor(data$setting,levels=c("Matched counts","Ordinary","Large"),
   labels=c("SEER-matched counts\nn = 7,337","Ordinary hazards\nn = 7,337","Ordinary hazards\nn = 25,000"))
data$effect <- factor(data$beta,levels=c(-.015,0,.015,.025,.05),
  labels=c("Reversal (-0.015)","Absent (0.000)","Weaker (+0.015)","Stable (+0.025)","Stronger (+0.050)"))
data$step <- factor(paste(data$from,data$to),levels=c("F0 B36","B36 L0","F0 L0"),
                    labels=c("F0 to B36","B36 to L0","F0 to L0"))
data$lo <- 1000*(data$gain-1.96*data$mcse)
data$hi <- 1000*(data$gain+1.96*data$mcse)
colors <- c("#5F4890","#007677","#B34A1B")
panel <- function(z,title) {
  pos <- position_dodge(width=.6)
  ggplot(z,aes(1000*gain,effect,colour=step,shape=step,group=step))+
    facet_wrap(~setting,nrow=1)+
    geom_vline(xintercept=0,linewidth=.35,colour="#424242",linetype=2)+
    geom_errorbar(aes(xmin=lo,xmax=hi),orientation="y",position=pos,width=.14,linewidth=.45)+
    geom_point(position=pos,size=1.8)+
    scale_colour_manual(values=setNames(colors,levels(data$step)),drop=TRUE)+
    scale_shape_manual(values=setNames(c(16,17,15),levels(data$step)),drop=TRUE)+
    labs(title=title,x=NULL,y=NULL,colour=NULL,shape=NULL)+
    theme_bw(base_family="Arial",base_size=9)+
    theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_line(colour="grey90"),
          panel.grid.major.x=element_blank(),panel.border=element_rect(colour="grey70",linewidth=.3),
          strip.background=element_rect(fill="#EFF3F5",colour=NA),
          axis.text=element_text(size=8,colour="black"),plot.title=element_text(size=10,face="bold"),
          legend.position="bottom",legend.margin=margin(0,0,0,0),plot.margin=margin(4,5,2,5))
}
first <- panel(subset(data,step=="F0 to B36"),"a   Splitting histology and stage effects at month 36 (F0 to B36)")+
  guides(colour="none",shape="none")
other <- panel(subset(data,step!="F0 to B36"),"b   Refitting in survivors compared with each diagnosis-time model")+
  labs(x="Reduction in expected Brier score (x 1,000)")+
  scale_x_continuous(breaks=c(0,5,10,15,20))
plot <- (first/other)+plot_layout(heights=c(1,1.15))
for(ext in c("svg","png")) {
  device <- if(ext=="svg") svglite::svglite else ragg::agg_png
  ggsave(file.path(fig,paste0("Figure_6_age_effect.",ext)),plot,width=168,height=152,
         units="mm",dpi=600,device=device,bg="white")
}

