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
setwd("/home/zhengyq/data/single_cell/Luohy/3.scRNA_PD1_wang//")

#########Extended Data Fig4.g-h##########

sub_sce<-readRDS("3.Cluster/13.Annotation/combined_annotation.rds")
Idents(sub_sce)<-"Cluster"

sub_sce<-subset(sub_sce,subset=Type %in% c("WT", "KO"))
sub_sce$Type<-factor(sub_sce$Type,levels = c("WT", "KO"))

sub_sce$Cluster<-as.character(sub_sce$Cluster)
#sub_sce$Cluster[which(sub_sce$Cluster=="Mono"|sub_sce$Cluster=="TAM")]<-"Mono/Mph"


sub_sce$Cluster<-factor(sub_sce$Cluster,levels = c(  "B"  ,  "CD4" ,  "CD8" , "Tgd" , "NK"  ,  "DC"  ,   "Mono","TAM", "Mast",
                                                     "CAF"  , "Endo" ,     "Epi", "Tumor"        
))



tmp_table<-data.frame(Cluster=sub_sce$Cluster,Type=sub_sce$Type,num=1)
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
names(g.colSet1)<-c( "B"  ,  "CD4" ,  "CD8" , "Tgd" , "NK"  ,  "DC"  ,    "Mono","TAM", "Mast",
                     "CAF"  , "Endo" ,     "Epi", "Tumor"          
)
sum_table$Cluster<-factor(sum_table$Cluster,levels =c( "B"  ,  "CD4" ,  "CD8" , "Tgd" , "NK"  ,  "DC"  ,    "Mono","TAM","Mast",
                                                       "CAF"  , "Endo" ,     "Epi", "Tumor"       
))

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





combined1<-readRDS("3.Cluster/13.Annotation/combined_annotation.rds")
Idents(combined1)<-combined1$Type
combined<-subset(combined1,idents=c("KO","WT"))
combined<-subset(combined,subset=Cluster %in% c("B"  ,  "CD4" ,  "CD8" , "Tgd" , "NK"  ,  "DC"  ,    "Mono","TAM", "Mast"))

##CD4
tmp_table<-data.frame(Cluster=combined$Cluster,Type=combined$Type,sample_ID=combined$Sample_ID,num=1)
tmp_table<-na.omit(tmp_table)


sum_table1<-dplyr::summarise(group_by(tmp_table,Cluster,sample_ID),num=sum(num))
sum_table1 <-data.frame(sum_table1)
sum_table1 <- tidyr::complete(sum_table1,Cluster,sample_ID, fill = list(num = 0))
sum_table2<-dplyr::summarise(group_by(tmp_table,Type,sample_ID),total_num=sum(num))
sum_table<-merge(sum_table1,sum_table2,by="sample_ID")
sum_table$per<-sum_table$num/sum_table$total_num*100

sum_table$Cluster<-gsub("\\/","_",sum_table$Cluster)
cluster_list<-levels(tmp_table$Cluster)

color_list<-RColorBrewer::brewer.pal(7,"Set1")[c(2,1)]

names(color_list)<-c( "WT","KO"  )
sum_table$Type<-factor(sum_table$Type,levels=c( "WT","KO"  ))


select_table<-sum_table[which(sum_table$Cluster %in% c(  "CAF"  , "Endo" )),]
#my_comparisons <- list( c( "Intestinal"), c( "Diffuse"), c( "Mixed"),c( "Metastatic") )
box_pp<-ggplot(select_table, aes(Type, per, color = Type))+
  geom_boxplot(width=0.8,position=position_dodge(0),outlier.shape=NA)+
  geom_jitter( size=0.8, alpha=0.9,width = 0.1)+
  stat_compare_means(label = "p.format", method = "t.test",label.y.npc = 0.9)+
  theme_classic()+
  scale_color_manual(values = color_list)+
  labs(x = 'Region', y = 'Pecentage in immune cells') +
  #theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent'), strip.text = element_text(size = 12)) +
  theme(axis.text = element_text(size = 11), axis.title = element_text(size = 11), legend.text = element_text(size = 11),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        plot.title = element_text(size = 12,vjust = 0.5,hjust=0.5,face="bold"),
        strip.text  = element_text(size = 12),
        strip.background = element_blank())+
  facet_wrap(~Cluster,scales = "free")
print(box_pp)


library(patchwork)
total_p<-stack_p+box_pp+plot_layout(ncol=2,width=c(0.4,0.8))
pdf("Figures/TME_cells_other.pdf",width = 8,height = 3.5)
print(total_p)
dev.off()



###################################################################
###extended Data Fig.4m,n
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


sub_sce<-readRDS("3.Cluster/13.Annotation/combined_annotation.rds")
sub_sce<-subset(sub_sce,subset=Type %in% c("WT", "KO"))
sub_sce$Type<-factor(sub_sce$Type,levels = c("WT", "KO"))
sub_sce<-subset(sub_sce,subset=Cluster %in% c("CD4","CD8"))
sub_sce$Cluster<-as.character(sub_sce$Cluster)
sub_sce$Cluster[which(grepl("Treg",sub_sce$SubCluster))]<-"CD4_Treg"
#sub_sce$SubCluster<-gsub("DC_|Neutro_|TAM_|Mono_","",sub_sce$SubCluster)
sub_sce <- RunUMAP(sub_sce, reduction = "pca", dims = 1:15)

sub_sce$Cluster<-factor(sub_sce$Cluster,levels=c( "CD4" ,    
                                                  "CD4_Treg"    ,     
                                                  "CD8"    ))       

Idents(sub_sce)<-sub_sce$SubCluster
new.cluster.id<-c(
  "CD4_C1_Tn"     , "CD4_C2_Tn"    ,  "CD4_C3_Tcm"    , "CD4_C4_Th2" ,    
  "CD4_C5_Treg" ,"CD4_C6_Treg"  ,  "CD4_C7_Treg" , "CD4_C8"    ,     
  "CD8_C1_Tn"    ,  "CD8_C1_Tpex"  ,  "CD8_C2_Tem"  ,   "CD8_C2_Tex" ,  
  "CD8_C3"     ) 



names(new.cluster.id)<-levels(sub_sce)
sub_sce<-RenameIdents(sub_sce,new.cluster.id)
sub_sce$SubCluster1<-Idents(sub_sce)


sce<-as.SingleCellExperiment(sub_sce)
reducedDim(sce, "umap")<-Embeddings(object = sub_sce, reduction = "umap")
reducedDim(sce, "tsne")<-Embeddings(object = sub_sce, reduction = "tsne")

Cluster<-unique(sort(sce$Cluster))
library(RColorBrewer)
g.colSet1 <- c("#A6CEE3", "#62A3CB", "#6A3D9A" ,"#FDBF6F", "#C99B7D", "#68AB9F",
               "#1F78B4" ,"#B2DF8A" , "#33A02C", "#FB9A99", "#EF595A", "#CAB2D6",
               "#9A77B8" ,"#D7A5A0" ,"#E31A1C" ,"#E4986B", "#FF7F00")
g.colSet1<-g.colSet1[1:length(Cluster)]
names(g.colSet1)<-Cluster
#g.colSet1<-list("SubCluster"=g.colSet1)

library(ggforce)
sub_sce<-AddMetaData(sub_sce,sub_sce@reductions$umap@cell.embeddings,col.name = colnames(sub_sce@reductions$umap@cell.embeddings))
class_avg <- sub_sce@meta.data %>%
  group_by(Cluster) %>%
  dplyr::summarise(
    UMAP_1 = median(UMAP_1),
    UMAP_2 = median(UMAP_2)
  )


p1<-ggplot(sub_sce@meta.data ,aes(x=UMAP_1,y=UMAP_2,color=Cluster))+
  geom_point(aes(color=Cluster),size=0.1) +
  scale_color_manual(breaks = c(levels(sub_sce$Cluster)),
                     labels= c(   "CD4" ,    
                                  "CD4_Treg"    ,     
                                  "CD8"         ),
                     values = g.colSet1)+
  ggtitle("Clustering of T cells")+
  geom_text(aes(label = Cluster), data = class_avg,color="black",size=3)+
  theme_classic()+
  #theme(text=element_text(family="Arial",size=10)) +
  theme(plot.title = element_text(size = 12,hjust = 0.5),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.text = element_blank(), 
        legend.title = element_text(size = 10),
        
        legend.text = element_text(size = 9))+ 
  guides(colour = guide_legend(override.aes = list(size=3)))


p1


p2<-ggplot(sub_sce@meta.data ,aes(x=UMAP_1,y=UMAP_2,color=Cluster))+
  geom_point(aes(color=Cluster),size=0.1) +
  scale_color_manual(breaks = c(levels(sub_sce$Cluster)),
                     labels= c(   "CD4" ,    
                                  "CD4_Treg"    ,     
                                  "CD8"         ),
                     values = g.colSet1)+
  ggtitle("Clustering of T cells")+
  geom_text(aes(label = Cluster), data = class_avg,color="black",size=3)+
  theme_classic()+
  #theme(text=element_text(family="Arial",size=10)) +
  theme(plot.title = element_text(size = 12,hjust = 0.5),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.text = element_blank(), 
        legend.title = element_text(size = 10),
        
        legend.text = element_text(size = 9))+ 
  guides(colour = guide_legend(override.aes = list(size=3)))+ 
  facet_wrap(~Type,ncol=1)
p2




library(ggdensity)
library(viridis)


Idents(sub_sce)<-"Type"
type_list<-c("WT", "KO")
for (i in 1:length(type_list)){
  sub_sce1<-subset(sub_sce,idents=type_list[i])
  sample_ID<-runif(20000,1,ncol(sub_sce1))
  cell_ID<-colnames(sub_sce1)[sample_ID]
  if (i==1){
    total_lst<-cell_ID
  }else{
    total_lst<-c(total_lst,cell_ID)
  }
}

sub_sce$merge_var<-"Drop"
sub_sce$merge_var[colnames(sub_sce) %in% total_lst]<-"Keep"
Idents(sub_sce)<-sub_sce$merge_var
combined<-subset(sub_sce,idents="Keep")


UMAP_data<-combined@meta.data


sample_ID<-runif(10000,1,ncol(combined))
cell_ID<-colnames(combined)[sample_ID]
combined$merge_var<-"Drop"
combined$merge_var[colnames(combined) %in% cell_ID]<-"Keep"
Idents(combined)<-combined$merge_var
sub_sce<-subset(combined,idents="Keep")

UMAP_data1<-sub_sce@meta.data

library(ggpointdensity)

p3<-ggplot(data=UMAP_data,aes(UMAP_1,UMAP_2))+
  
  #geom_hex(bins=150,size=0) +
  geom_pointdensity(data=UMAP_data1,aes(UMAP_1,UMAP_2),size=1)+
  #scale_fill_viridis(option = "C",begin = 0.8)+
  #scale_fill_gradient2(low="#0D0887FF",high = "#F0F921FF",mid = "#ED7953FF",midpoint = 30)+
  scale_color_gradientn(colors=c("black" ,"#0D0887FF" ,"#47039FFF" ,"#7301A8FF" ,"#9C179EFF",
                                 "#BD3786FF" ,"#D8576BFF" ,"#ED7953FF", "#FA9E3BFF",
                                 "#FA9E3BFF", "#FDC926FF","#FDC926FF",
                                 "#F0F921FF","#F0F921FF","#F0F921FF"),
                        #values = scales::rescale(c(0,4,30), 
                        #                         from = range(0,30)),
                        #breaks=c(0,10,20,30)
                        
  )+
  #scale_fill_gradient2(low = "#4900FF", mid = "#00FF92", high = "#FF0000",
  #                       midpoint = 70)+
  
  geom_text_repel(aes(label = Cluster), data = class_avg,color="white",size=3)+
  #scale_fill_distiller(palette= "Spectral", direction=1) +
  #scale_fill_gradient2(low = "blue",mid = "green",high = "red4",midpoint = 50)+
  #scale_fill_viridis(option = "A",begin = 0,end = 1 )+
  
  theme_classic()+
  theme(plot.title = element_text(size = 12,hjust = 0.5),panel.background = element_rect(fill="black"),
        panel.border = element_rect(fill=NA,color="grey",size=0.5),
        axis.text = element_blank(),
        axis.title = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        legend.position = "right",
        legend.text = element_text(size = 10),
        strip.text  = element_text(size = 12),
        strip.background = element_blank())+ 
  facet_wrap(~Type,ncol=2)
p3







combined1<-readRDS("3.Cluster/13.Annotation/combined_annotation.rds")
Idents(combined1)<-combined1$Type
combined<-subset(combined1,idents=c("KO","WT"))
combined<-subset(combined,subset=Cluster %in% c("CD4"))


combined$Cluster<-as.character(combined$Cluster)
combined$Cluster[which(grepl("Treg",combined$SubCluster))]<-"CD4_Treg"

combined$Cluster<-factor(combined$Cluster,levels=c( "CD4" ,    
                                                    "CD4_Treg"  ))       


##CD4
tmp_table<-data.frame(Cluster=combined$Cluster,Type=combined$Type,sample_ID=combined$Sample_ID,num=1)
tmp_table<-na.omit(tmp_table)


sum_table1<-dplyr::summarise(group_by(tmp_table,Cluster,sample_ID),num=sum(num))
sum_table1 <-data.frame(sum_table1)
sum_table1 <- tidyr::complete(sum_table1,Cluster,sample_ID, fill = list(num = 0))
sum_table2<-dplyr::summarise(group_by(tmp_table,Type,sample_ID),total_num=sum(num))
sum_table<-merge(sum_table1,sum_table2,by="sample_ID")
sum_table$per<-sum_table$num/sum_table$total_num*100

sum_table$Cluster<-gsub("\\/","_",sum_table$Cluster)
cluster_list<-levels(tmp_table$Cluster)

color_list<-RColorBrewer::brewer.pal(7,"Set1")[c(2,1)]

names(color_list)<-c( "WT","KO"  )
sum_table$Type<-factor(sum_table$Type,levels=c( "WT","KO"  ))


select_table<-sum_table

box_pp<-ggplot(select_table, aes(Type, per, color = Type))+
  geom_boxplot(width=0.8,position=position_dodge(0),outlier.shape=NA)+
  geom_jitter( size=0.8, alpha=0.9,width = 0.1)+
  stat_compare_means(label = "p.format", method = "t.test",label.y.npc = 0.9)+
  theme_classic()+
  scale_color_manual(values = color_list)+
  labs(x = 'Region', y = 'Pecentage in\nCD4+ T cells') +
  #theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent'), strip.text = element_text(size = 12)) +
  theme(axis.text = element_text(size = 11), axis.title = element_text(size = 11), legend.text = element_text(size = 11),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        plot.title = element_text(size = 12,vjust = 0.5,hjust=0.5,face="bold"),
        strip.text  = element_text(size = 10),
        strip.background = element_blank())+
  facet_wrap(~Cluster,ncol=7,scales = "free")
print(box_pp)



##extended Data Fig.4q
####################################################################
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


library(GSVA)
combined1<-readRDS("3.Cluster/13.Annotation/3.myeloid_annotation.rds")

mymatrix <- combined1@assays$RNA@counts
mymatrix <- as.matrix(mymatrix)
mymatrix[1:5,1:5]
##load the gene set 

Features=list("M1"=c("Tnf","Irf5","Cd80","Cxcl5","Cxcl3","Csf3","Ifnb1","Ifna4","Inhba","Cxcl1","Cxcl8","Il1b","Il1a","Kynu","Irf1","Ccr7","Cd40","Il23a"),
              "M2"=c("Clec7a","Ccl4","Ccl20","Tgfb1","Ctsd","Ctsc","Ctsb","Ctsa","Fn1","Msr1","Tnfsf12","Lyve1","Il4r","Mmp19","Mmp14","Ccl18","Cd276","Spp1","Vegfb"),
              "Angiogenesis"=c("Tymp","Vcan","Cd44","Fyn","Vegfa","Tnfaip6","E2f3","Mmp9","Itgav","Spp1","Cxcr4","Ptk2","Ccnd2","Ezh2"),
              "Phagocytosis"=c("Cd163","C1qb","Mertk","Mrc1"),
              "Checkpoint"=c("Lair1","Sirpa","Havcr2","Nectin2","Pvr","Cd274","Adora2a","Ido1","Btla")
)

es.dif <- gsva(mymatrix, Features, method = "ssgsea", ssgsea.norm = T, mx.diff=TRUE, verbose=FALSE, parallel.sz=20)

melt_tab<-reshape2::melt(es.dif)
colnames(melt_tab)<-c("Pathway","Cell_ID","value")
cell_info<-data.frame(Cell_ID=colnames(combined1),
                      Cluster=combined1$Cluster,
                      Type=combined1$Type)

merged_tab<-merge(melt_tab,cell_info,by="Cell_ID")
merged_tab<-merged_tab[merged_tab$Cluster %in% c("TAM"),]

merged_tab<-merged_tab[which(merged_tab$Pathway %in% c("M1","M2")),]
FSbox_p<-ggplot(merged_tab, aes(Type, value, fill = Type))+
  geom_boxplot(width=0.8,position=position_dodge(0),outlier.shape=NA)+
  #geom_jitter( size=0.8, alpha=0.9,width = 0.1)+
  #ggrepel::geom_label_repel(aes(label=sample_ID))+
  stat_compare_means(label = "p.format",label.y.npc = 0.9)+
  theme_classic()+
  #scale_fill_manual(values = color_list)+
  labs(x = 'Type of tissue', y = 'ssGSVA score') +
  #theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent'), strip.text = element_text(size = 12)) +
  theme(axis.text = element_text(size = 10), 
        legend.position = "none",
        axis.title = element_text(size = 10), legend.text = element_text(size = 10),
        axis.text.x = element_text(size = 10,angle = 45,vjust=1,hjust=1),
        axis.title.x = element_text(size = 10),
        plot.title = element_text(size = 10,vjust = 0.5,hjust=0.5,face="bold"),
        strip.background = element_blank())+
  facet_wrap(~Pathway,scales = "free_y")

print(FSbox_p)





