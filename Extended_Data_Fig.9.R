library(Seurat)
library(data.table)
library("sscVis")
library("sscClust")
library("scPip")
library(ggplot2)
library(ggridges)
library(dplyr)
library(cowplot)
library(PCAtools)
library(ggpubr)
theme_set(theme_minimal())



######Figure S9q########
sub_sce<-readRDS("3.Cluster/13.Annotation/2.CD8_annotation.rds")
Idents(sub_sce)<-sub_sce$Type
DefaultAssay(sub_sce)<-"RNA"
sub_sce<-ScaleData(sub_sce)
sub_sce$Type<-factor(sub_sce$Type,levels = c("WT", "KO"))
Vln_P1<-VlnPlot(sub_sce,features = c("Klrc1","Klrc2"   , "Klrd1",   "Klrg1","Klre1","Klrd2","Klrk1"
                                     
) ,
cols = RColorBrewer::brewer.pal(3,"Set1")[2:1],
group.by = "Cluster",
split.by = "Type",
ncol = 2,pt.size=0,combine = F)

sub_sce$Type1<-paste(sub_sce$Cluster,sub_sce$Type,sep="-")
DotPlot(sub_sce,features = c("Klrc1","Klrc2"   , "Klrd1",   "Klrg1","Klre1","Klrd2","Klrk1"
                             
),group.by = "Type1")

ps_list<-list()
k=0
for (i in Vln_P1){
  i<-i+theme(plot.title = element_text(size = 10,hjust = 0.5),
             axis.title.x = element_text(size = 10),
             axis.title.y = element_text(size = 10),
             axis.text.x = element_text(size = 9),
             axis.text.y = element_text(size = 10),
             legend.title = element_text(size = 10),
             
             legend.text = element_text(size = 10),
             legend.position = "none")+
    stat_compare_means(label = "p.format",label.y.npc = 0.9)+
    scale_y_continuous(expand = c(0,0),limits = c(-1,ceiling(max(i$data[[1]]))))
  
  
  k=k+1
  
  if (k<=3){
    i<-i+theme(axis.title.x = element_blank(),
               axis.text.x = element_blank())
  }
  
  ps_list[[k]]<-i
}
ps_list[[3]]<-ps_list[[3]]+theme(legend.position ="right")
Vln_P1<-ps_list[[1]]+ps_list[[2]]+ps_list[[3]]+ps_list[[4]]+ps_list[[5]]+ps_list[[6]]+
  
  plot_layout(ncol=3,nrow = 2)
Vln_P1
pdf("Figures/CTL_Nkg_exp.pdf",width = 20,height = 3.5)
print(Vln_P1)
dev.off()




######Figure S9r#######
sub_sce<-readRDS("3.Cluster/13.Annotation/combined_annotation.rds")
Idents(sub_sce)<-sub_sce$Type
DefaultAssay(sub_sce)<-"RNA"
sub_sce<-ScaleData(sub_sce)
sub_sce$Type<-factor(sub_sce$Type,levels = c("WT", "KO"))
Vln_P1<-VlnPlot(sub_sce,features = c("Rae1","H60b"   , "H60c",   "Ulbp1"
                                     
) ,
cols = RColorBrewer::brewer.pal(3,"Set1")[2:1],
group.by = "Cluster",
split.by = "Type",
ncol = 2,pt.size=0,combine = F)


ps_list<-list()
k=0
for (i in Vln_P1){
  i<-i+theme(plot.title = element_text(size = 10,hjust = 0.5),
             axis.title.x = element_text(size = 10),
             axis.title.y = element_text(size = 10),
             axis.text.x = element_text(size = 9),
             axis.text.y = element_text(size = 10),
             legend.title = element_text(size = 10),
             
             legend.text = element_text(size = 10),
             legend.position = "none")+
    stat_compare_means(label = "p.format",label.y.npc = 0.9)+
    scale_y_continuous(expand = c(0,0),limits = c(-1,ceiling(max(i$data[[1]]))))
  
  
  k=k+1
  
  if (k<=2){
    i<-i+theme(axis.title.x = element_blank(),
               axis.text.x = element_blank())
  }
  
  ps_list[[k]]<-i
}
ps_list[[2]]<-ps_list[[2]]+theme(legend.position ="right")
Vln_P1<-ps_list[[1]]+ps_list[[2]]+ps_list[[3]]+ps_list[[4]]+
  
  plot_layout(ncol=2,nrow = 2)

pdf("Figures/Nkg_ligand_exp.pdf",width = 30,height = 3.5)
print(Vln_P1)
dev.off()

