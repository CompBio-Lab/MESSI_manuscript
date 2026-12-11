# Supplementary Fig S11: sample SD across the three generated replicates at every fixed
# scenario / rho / delta (A prediction, B feature recovery), binned colour scale, one page.
# Input: data/processed/simulation_multiseed/tables/mean_sd_by_fixed_setting.csv
#   (src/processing/simulation/mean_sd_by_setting.R)
# Output: results/figures/supp/S11.pdf
suppressPackageStartupMessages({library(here); library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(patchwork); library(ggh4x)})
source(here::here("src/common/theme_messi.R"))
source(here::here("src/common/theme_simulation.R"))
SUPP <- here::here("results/figures/supp")

sm <- read_csv(here::here("data/processed/simulation_multiseed/tables/mean_sd_by_fixed_setting.csv"),
               show_col_types = FALSE)
lv <- method_levels(unique(sm$method))
# One row per method x scenario x rho x delta; MLP recovery (no feature weights) stays NA.
cell_values <- function(metric_name) {
  d <- sm %>% filter(metric==metric_name,metric_name=="Prediction" | dt>0)
  expand_grid(method=lv,scenario=names(SCEN_LABS),rho=c(0,.5,1),
              dt=if(metric_name=="Prediction")0:3 else 1:3) %>%
    left_join(d,by=c("method","scenario","rho","dt")) %>%
    mutate(method=method_factor_y(method),scenario=factor(scen_lab(scenario),levels=unname(SCEN_LABS)),
           rho=factor(rho,levels=c(0,.5,1)),delta=factor(dt))
}
SD_COLS <- viridisLite::mako(5,begin=.15,end=.95,direction=-1)
compact <- function(d,letter,title) {
 labels <- distinct(d,method) %>% mutate(label=as.character(method),class=method_class(label),
   scenario=factor(SCEN_LABS[1],levels=unname(SCEN_LABS)),rho=factor(0,levels=c(0,.5,1)))
 p <- ggplot(d,aes(delta,method,fill=sd))+
   geom_tile(colour="white",linewidth=.25)+
   geom_text(data=filter(d,is.na(sd)),label="NA",size=6/.pt,colour="black",show.legend=FALSE)+
   # binned mako palette (viridisLite::mako, begin .15, end .95, reversed);
   # bins 0-.02, .02-.05, .05-.10, .10-.20, .20-.32 so that large SDs stand out and small SDs are not white.
   binned_scale("fill",palette=function(x) SD_COLS[seq_along(x)],breaks=c(.02,.05,.10,.20),limits=c(0,.32),
     na.value="grey65",name="SD across 3 replicates",
     labels=function(x) ifelse(x==0,"0",sub("^0[.]",".",sprintf("%.2f",x))),
     guide=guide_coloursteps(even.steps=TRUE,show.limits=TRUE,barwidth=unit(60,"mm"),barheight=unit(2.5,"mm"),
       title.position="left",title.vjust=.9))+
   ggh4x::facet_nested(.~scenario+rho,scales="free_x",space="free_x",
     labeller=labeller(rho=function(x)paste0("ρ = ",x)))+
   scale_x_discrete(expand=c(0,0))+scale_y_discrete(expand=c(0,0))+
   coord_cartesian(clip="off")+
   labs(title=title,x=expression("Class shift "*delta),y=NULL,tag=letter)+
   theme_messi(9)+theme(panel.grid=element_blank(),panel.spacing.x=unit(1.1,"mm"),
     axis.text.y=element_text(colour="transparent",size=8),axis.text.x=element_text(size=6.5),
     strip.text.x=element_text(size=7.5,margin=margin(3,1,3,1)),
     legend.title=element_text(margin=margin(r=6)),plot.margin=margin(4,6,4,4))
 for(cl in names(CLASS_COLORS))p <- p+geom_text(data=filter(labels,class==cl),
   aes(x=-Inf,y=method,label=paste0(label,"  ")),inherit.aes=FALSE,
   colour=CLASS_COLORS[[cl]],hjust=1,size=8/.pt)
 p
}
dA <- cell_values("Prediction"); dB <- cell_values("Recovery")
stopifnot(all(c(dA$sd, dB$sd) >= 0 & c(dA$sd, dB$sd) <= .32, na.rm = TRUE),
          sum(!is.na(dA$sd)) == 624, sum(!is.na(dB$sd)) == 432, all(is.na(dB$sd[dB$method == "MLP"])))
pA <- compact(dA,"A","Prediction variability across replicates")
pB <- compact(dB,"B","Feature-recovery variability across replicates")
fig <- (pA/pB)+plot_layout(heights=c(1,1),guides="collect")+
 plot_annotation(theme=theme(legend.position="bottom"))
save_figure(fig,file.path(SUPP,"S11.pdf"),width=7,height=6.4)
