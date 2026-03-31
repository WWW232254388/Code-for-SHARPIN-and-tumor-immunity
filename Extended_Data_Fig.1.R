library(tidyverse);library(data.table);library(stringr)
library(ggplot2)
library(survival);library(survminer)
library(meta)
options(stringsAsFactors = F)

##### Extended Data Fig.1a
egic0 = readRDS('fig20250227_www/data/EGIC.rds')
egic1=egic0 %>% gather(type,val,-1) %>% filter(val==1)
clin0=readRDS('cnv_data_20240405/ESCC_Jupiter06_Clinical_SupplementaryTable1.RDS') %>% inner_join(egic1,.)
c1=clin0 %>% dplyr::select(1:7,9,85)
names(c1)[9]='amp'
surv1=readRDS('fig20250227_www/data/updated_survdata.rds')
c2=c1 %>%  mutate(SUBJID=as.character(SUBJID)) %>% inner_join(surv1,.)
c2b = c2 %>% mutate(amp2 = 1- as.numeric(grepl('No amp',amp))) %>% filter(type == 'EGIC2')

fls2=lapply(split(c2b,c2b$amp),function(xx){
  f1=survfit(Surv(time,status)~Grouping,xx)
  ggsurvplot(f1,xx,pval = T,
             palette = c(rgb(195, 61, 49,maxColorValue = 255),rgb(67, 86, 195,maxColorValue = 255)),
             xlab = 'Time (months)', break.time.by = 12, xlim=c(0,48),
             legend=c(.7,.9),legend.title='',font.legend=12,legend.labs=c('Placebo group','Anti-PD-1 group'))
})

FigS1A = arrange_ggsurvplots(fls2,nrow=1,ncol=3)


#### Extended Data Fig.1b
rm(list = ls())
setwd("~/help_for_others/www/plot/")
library(stringr)
library(tidyverse)


load("gsea_io_orr_8q24.rdata")
a =lapply(1:length(gsa0b),function(i){
  gsa0b[[i]]@result
}) %>% do.call(rbind,.)

library(GseaVis)

lapply(1:length(gsa0b),function(x){
  gseaNb(object = gsa0b[[x]],
         geneSetID = "8q24.3",
         newGsea = T,
         addPval = T,
         pvalX = 0.75,pvalY = 0.75,
         pCol = 'black',
         pHjust = 0,
         subPlot = 2)+
    ggtitle(names(gsa0b[x]))
}) -> gseaList1


pdf("./GSEA.pdf",width = 10,height = 6)
cowplot::plot_grid(plotlist = gseaList1,ncol = 3,align = 'hv')
dev.off()


#### Extended Data Fig.1c
les_perc = readRDS('fig20250227_www/data/8q24Amp_perc.rds')
ca_seq = les_perc %>% arrange(-pc) %>% pull(Cancer)
plot_data = les_perc %>% mutate(Cancer=factor(Cancer,levels=ca_seq)) %>% 
  mutate(indx=factor(pc>=.1))

FigS1C = ggplot(plot_data,aes(x=Cancer,y=pc))+geom_col(aes(fill=indx))+
  scale_y_continuous('8q24.3-Amp Proportion',limits = c(0,.6))+
  scale_fill_manual(values = c(rgb(67, 86, 195,maxColorValue = 255),rgb(195, 61, 49,maxColorValue = 255)))+
  geom_hline(yintercept = .1,lty=2)+
  theme_bw()+
  theme(axis.title.x = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = .5),
        legend.position = 'none')

#### Extended Data Fig.1d
a = read.csv("./tcga_8q24amp_gsva.csv")

rgb(51,102,153,maxColorValue = 255)
rgb(227,200,227,maxColorValue = 255)
rgb(209,163,209,maxColorValue = 255)
rgb(139,171,211,maxColorValue = 255)
rgb(195,147,152,maxColorValue = 255)

res = lapply(5:ncol(a),function(kk){
  tmp = a %>% dplyr::select(X8q24amp,kk) %>% dplyr::rename(cell=colnames(.)[2])
  t1 = t.test(tmp$cell~tmp$X8q24amp)
  return(data.frame(cell=colnames(a)[kk],e0=t1$estimate[1],e1=t1$estimate[2],p=t1$p.value))
}) %>% do.call(rbind,.)
res_cib = res %>% dplyr::mutate(delta=e1-e0) %>% dplyr::mutate(sign=sign(delta),abs=abs(delta)) %>% 
  dplyr::mutate(cell=str_remove(cell,"HALLMARK_"))
res_cib = res_cib %>% arrange(desc(sign),desc(delta))
res_cib$cell = factor(res_cib$cell,levels = unique(res_cib$cell),ordered = TRUE)

library(ggrepel)
pdf("./h.pdf",width = 10,height = 4)
ggplot(res_cib)+
  geom_point(aes(x=cell,y=delta,col=as.factor(sign),size=-log(p)),shape =20)+
  geom_segment(aes(x=cell,xend=cell,y=0,yend=delta,col=as.factor(sign)))+
  # geom_text_repel(aes(x=cell,y=delta,label=cell))+
  scale_color_manual(values = c("navy","red"))+
  # geom_hline(yintercept = 0,lwd=0.5,lty=2)+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank())
dev.off()


#### Extended Data Fig.1e
load("~/TCGA/IOBR_merge_pancancer_tme.rdata")
ESCC = read.table("./TCGA.ESCA.sampleMap_ESCA_clinicalMatrix.samplemap_esca_clinicalmatrix_tmp",sep = "\t",header = T)
table(ESCC$histological_type)
id_sel = ESCC %>% dplyr::filter(histological_type == "Esophagus Squamous Cell Carcinoma") %>% 
  pull(sampleID)
table(merge$CA)
merge = merge %>% dplyr::filter(CA %in% c("TCGA-ESCA","TCGA-BRCA")) %>% 
  dplyr::filter(ID %in% str_c(id_sel,"A",sep = ""))


amp_info = a %>% dplyr::select(2:3)
merge = merge %>% dplyr::mutate(ID=str_remove(ID,"[A-Z]$")) %>% dplyr::rename(id=ID) %>% 
  distinct(id,.keep_all = T) %>% 
  inner_join(amp_info,by = "id") %>% 
  dplyr::select(X,id,CA,X8q24amp,everything())

kk=1
res = lapply(5:ncol(merge),function(kk){
  tmp = merge %>% dplyr::select(X8q24amp,kk) %>% dplyr::rename(cell=colnames(.)[2])
  t1 = t.test(tmp$cell~tmp$X8q24amp)
  return(data.frame(cell=colnames(merge)[kk],e0=t1$estimate[1],e1=t1$estimate[2],p=t1$p.value,est=t1$statistic))
}) %>% do.call(rbind,.)

save(res,file = "res_all_iobr.rdata")
load("res_all_iobr.rdata")


res_cib = res %>% dplyr::filter(grepl("CIBER",cell)) %>% dplyr::mutate(delta=e1-e0) %>% 
  dplyr::filter(!grepl("gamma",cell)) %>% dplyr::filter(!grepl("Correlation",cell)) %>% 
  dplyr::filter(!grepl("RMSE",cell)) %>%   dplyr::filter(!grepl("P.value",cell)) %>% 
  dplyr::mutate(cell=str_remove(cell,"_CIBERSORT"))
res_cib = res_cib %>% arrange(desc(delta))
res_cib$cell = factor(res_cib$cell,levels = unique(res_cib$cell),ordered = TRUE)
library(ggrepel)
pdf("./tme.pdf",width = 10,height = 4)
ggplot(res_cib)+
  geom_point(aes(x=cell,y=delta,size=-log(p),fill=delta),shape =21)+
  # geom_text_repel(aes(x=cell,y=delta,label=cell))+
  scale_fill_gradient2(low="#336699",mid="lightgrey",high="#A0419F")+
  geom_hline(yintercept = 0,lwd=0.5,lty=2)+
  theme_bw()+
  theme(axis.text.x = element_text(angle=90),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank())
dev.off()

#### Extended Data Fig.1f
gsa2 = readRDS('fig20250227_www/data/immport_new_S1F.rds')

color_cut = 2
FigS1F= ggplot(gsa2, aes(x=NES,y=ID,fill=lp,size=pc) )+geom_point(shape=21)+
  scale_fill_gradient2(
    #low = rgb(91,129,167,maxColorValue = 255), mid = rgb(198,212,225,maxColorValue = 255), high = rgb(181,125,179,maxColorValue = 255),
    #low = rgb(91,129,167,maxColorValue = 255), mid = rgb(244,235,244,maxColorValue = 255), high = rgb(181,125,179,maxColorValue = 255),
    low = rgb(91,129,167,maxColorValue = 255), mid = rgb(223,197,222,maxColorValue = 255), high = rgb(181,125,179,maxColorValue = 255),
    midpoint = color_cut  
  )+
  #geom_vline(xintercept = 0, lty = 2)+
  facet_wrap(.~CA)+
  labs(fill='-log10(FDR)', size='Tags(%)')+
  theme_bw()+
  theme(axis.title.y = element_blank())

#### Extended Data Fig.1g
library(ggplot2);library(ggsci);library(ggsignif)
library(ggdist)

options(stringsAsFactors = F)

plotdata<-
  read.delim("plotdata_8q24_CD8.txt")
FigS1G<-
  ggplot(plotdata, aes(x = Amp, y = val, fill = Amp)) +
  stat_halfeye(
    adjust = 0.5,
    width = 0.6,
    justification = -0.3,
    .width = 0,
    point_colour = NA
  ) +
  geom_boxplot(
    width = 0.12,
    outlier.shape = NA,
    alpha = 0.6
  ) +
  geom_point(
    aes(
      color = Amp,
      x = as.numeric(Amp) - 0.25
    ),
    position = position_jitter(width = 0.08, height = 0),
    size = 1,
    alpha = 0.5
  ) +
  facet_wrap(. ~ CA) +
  theme_classic() +
  guides(color = "none")+
  scale_fill_manual(values=c("#C39398","#8BABD3"))+
  scale_color_manual(values=c("#C39398","#8BABD3"))+
  theme(axis.title = element_text(size=12),
        axis.text = element_text(size=10,color="black"),
        legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size=10),
        strip.background = element_blank(),
        strip.text = element_text(size=12))+
  geom_signif(comparisons = list(c("Non-amp","Amp")))

