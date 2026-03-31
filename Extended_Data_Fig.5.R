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
setwd("/home/zhengyq/data/single_cell/Luohy/3.scRNA_PD1_wang/")


####################################################################
#########Extended Data Fig. 5a
sub_sce<-readRDS("3.Cluster/13.Annotation/combined_annotation.rds")
sub_sce<-subset(sub_sce,subset=Type %in% c("WT", "KO"))
sub_sce$Type<-factor(sub_sce$Type,levels = c("WT", "KO"))
sub_sce<-subset(sub_sce,subset=Cluster %in% c("CD8"))


tmp_table<-data.frame(Cluster=sub_sce$SubCluster,Type=sub_sce$Type,num=1)
#tmp_table$Type<-as.character(tmp_table$Type)
#tmp_table$Type[which(tmp_table$Type=="Ednrb CRISPRa")]<-"CRISPRa"
tmp_table<-na.omit(tmp_table)
sum_table1<-dplyr::summarise(group_by(tmp_table,Cluster,Type),num=sum(num))
sum_table2<-dplyr::summarise(group_by(tmp_table,Type),total_num=sum(num))
sum_table<-merge(sum_table1,sum_table2,by="Type")
sum_table$per<-sum_table$num/sum_table$total_num*100

g.colSet1<- c("#A6CEE3", "#62A3CB", "#6A3D9A" ,"#FDBF6F", "#C99B7D", "#68AB9F",
              "#1F78B4" ,"#B2DF8A" , "#33A02C", "#FB9A99", "#EF595A", "#CAB2D6",
              "#9A77B8" ,"#D7A5A0" ,"#E31A1C" ,"#E4986B", "#FF7F00")
names(g.colSet1)<-Cluster


#sum_table$Type<-factor(sum_table$Type,levels=c("Vector","CRISPRa"))
stack_p<-ggplot(data=sum_table, aes(x=Type, y=per, fill=Cluster)) + 
  geom_bar(stat= 'identity', position = 'stack',width = 0.8)+ 
  theme_classic()+
  scale_fill_manual(values = g.colSet1)+
  labs(x = 'Type', y ="Percentage",title=paste("Cell proportion")) +
  theme(panel.grid = element_blank(), strip.text = element_text(size = 10)) +
  #scale_x_continuous(breaks = seq(0,15,5),labels = c("0","5","10","15+"))+
  scale_y_continuous(limits = c(0,101),breaks = seq(0,100,25),labels = c("0","25%","50%","75%","100%"))+
  theme(axis.text = element_text(size = 10), axis.title = element_text(size = 10), legend.text = element_text(size = 10),
        legend.position = "right",
        plot.title = element_text(size = 12,hjust=0.5),
        axis.text.x = element_text(size = 10),
        axis.title.x = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_blank()
  )
print(stack_p)




