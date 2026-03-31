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

######Figure 2a left########
sub_sce<-readRDS("3.Cluster/13.Annotation/combined_annotation.rds")
Idents(sub_sce)<-"Cluster"

sub_sce<-subset(sub_sce,subset=Type %in% c("WT", "KO"))
sub_sce$Type<-factor(sub_sce$Type,levels = c("WT", "KO"))
#sub_sce<-subset(sub_sce,idents=c("CD8"))


sub_sce$Cluster<-as.character(sub_sce$Cluster)
#sub_sce$Cluster[which(sub_sce$Cluster=="Mono"|sub_sce$Cluster=="TAM")]<-"Mono/Mph"


sub_sce$Cluster<-factor(sub_sce$Cluster,levels = c(  "B"  ,  "CD4" ,  "CD8" , "Tgd" , "NK"  ,  "DC"  ,   "Mono","TAM", "Mast",
                                                    "CAF"  , "Endo" ,     "Epi", "Tumor"        
))

g.colSet1<- c("#A6CEE3", "#62A3CB", "#6A3D9A" ,"#FDBF6F", "#C99B7D", "#68AB9F",
              "#1F78B4" ,"#B2DF8A" , "#33A02C", "#FB9A99", "#EF595A", "#CAB2D6",
               "#9A77B8" ,"#D7A5A0" ,"#E31A1C" ,"#E4986B", "#FF7F00")
names(g.colSet1)<-c( "B"  ,  "CD4" ,  "CD8" , "Tgd" , "NK"  ,  "DC"  ,    "Mono","TAM","Mast",
                     "CAF"  , "Endo" ,     "Epi", "Tumor"           
)
library(ggforce)
sub_sce<-AddMetaData(sub_sce,sub_sce@reductions$umap@cell.embeddings,col.name = colnames(sub_sce@reductions$umap@cell.embeddings))
sub_sce$keep<-"keep"
#sub_sce$keep[sub_sce$UMAP_1< -4 | sub_sce$UMAP_2< -4]<-"drop"
sub_sce<-subset(sub_sce,subset = keep =="keep")
class_avg <- sub_sce@meta.data %>%
  group_by(Cluster) %>%
  dplyr::summarise(
    UMAP_1 = median(UMAP_1),
    UMAP_2 = median(UMAP_2)
  )


p1<-ggplot(sub_sce@meta.data ,aes(x=UMAP_1,y=UMAP_2,color=Cluster))+
  geom_point(aes(color=Cluster),size=0.1) +
  scale_color_manual(values = g.colSet1)+
  ggtitle("Clustering of TME cells")+
  geom_text_repel(aes(label = Cluster), data = class_avg,color="black",size=3)+
  theme_classic()+
  #  scale_x_continuous(limits = c(-4,8),breaks = seq(-4,8,4))+
  #  scale_y_continuous(limits = c(-4,8),breaks = seq(-4,8,4))+
  #theme(text=element_text(family="Arial",size=10)) +
  theme(plot.title = element_text(size = 12,hjust = 0.5),
        ##axis.title = element_text(size = 10),
        panel.border = element_rect(fill=NA,color="grey",size=0.5),
        axis.text = element_blank(),
        axis.title = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        legend.position = "none",
        legend.text = element_text(size = 10),
        strip.text  = element_text(size = 12),
        strip.background = element_blank())+ 
  guides(colour = guide_legend(ncol=1,override.aes = list(size=4)))
p1


p2<-ggplot(sub_sce@meta.data ,aes(x=UMAP_1,y=UMAP_2,color=Cluster))+
  geom_point(aes(color=Cluster),size=0.1,alpha=0.6) +
  scale_color_manual(breaks = c(levels(sub_sce$Cluster)),
                     labels= c(   "B"  ,  "CD4" ,  "CD8" , "Tgd" , "NK"  ,  "DC"  ,    "Mono","TAM", "Mast",
                                  "CAF"  , "Endo" ,     "Epi", "Tumor"    ),
                     values = g.colSet1)+
  theme_classic()+
  theme(plot.title = element_text(size = 12,hjust = 0.5),
        ##axis.title = element_text(size = 10),
        panel.border = element_rect(fill=NA,color="grey",size=0.5),
        axis.text = element_blank(),
        axis.title = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        legend.position = "none",
        legend.text = element_text(size = 10),
        strip.text  = element_text(size = 12),
        strip.background = element_blank())+ 
  facet_wrap(~Type,ncol=1)
p2



######Figure 2a right########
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


umap_data<-combined@meta.data


sample_ID<-runif(10000,1,ncol(combined))
cell_ID<-colnames(combined)[sample_ID]
combined$merge_var<-"Drop"
combined$merge_var[colnames(combined) %in% cell_ID]<-"Keep"
Idents(combined)<-combined$merge_var
sub_sce<-subset(combined,idents="Keep")

umap_data1<-sub_sce@meta.data

library(ggpointdensity)

p3<-ggplot(data=umap_data,aes(UMAP_1,UMAP_2))+
  
  #geom_hex(bins=150,size=0) +
  geom_pointdensity(data=umap_data1,aes(UMAP_1,UMAP_2),size=1)+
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
  theme(plot.title = element_text(size = 12,hjust = 0.5),
        panel.background = element_rect(fill="black"),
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


######Figure 2b########
combined1<-readRDS("3.Cluster/13.Annotation/combined_annotation.rds")
Idents(combined1)<-combined1$Type
combined<-subset(combined1,idents=c("KO","WT"))
combined<-subset(combined,subset=Cluster %in% c("B"  ,  "CD4" ,  "CD8" , "Tgd" , "NK"  ,  "DC"  ,    "Mono","TAM", "Mast"))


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


select_table<-sum_table[which(sum_table$Cluster %in% c(   "CD4" ,  "CD8" , "Tgd" ,  "NK"  ,  "DC"  ,    "Mono", "TAM", "Mast")),]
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
total_p<-p1+p3+box_pp+plot_layout(ncol=3,width=c(1,2,0.8))
pdf("Figures/TME_cells.pdf",width = 12,height = 3.5)
print(total_p)
dev.off()




######Figure 2f########
Cal_average_exp<-function(obj,group_mat,markers){
  DefaultAssay(obj)<-"RNA"
  obj<-ScaleData(obj)
  obj<-subset(obj,features = markers)
  Exp<-t(obj@assays$RNA@scale.data)
}


##T_NK
combined<-readRDS("3.Cluster/13.Annotation/2.CD8_annotation.rds")
Idents(combined)<-combined$Cluster
combined<-subset(combined,idents=c("CD8","NK" ))
combined$Type1<-paste(combined$Cluster,combined$Type,sep="-")

markers<-c(
  "Tcf7","Sell","Lef1","Ccr7","Ltb", "Mal", #Naive markers
  
  "Nkg7","Gzmk","Ifng","Ccl5","Ccl4","Prf1","Cxcr6","Cxcr3",  ##Cytokines and effector molecules
  
  "Pdcd1","Havcr2","Lag3","Ctla4","Tigit", ##Inhibitory receptors
  
  "Top2a","Hist1h2an","Tubb5","Mki67" ##Transcription factors
  
  
  
)

DefaultAssay(combined)<-"RNA"
combined<-ScaleData(combined)
combined<-subset(combined, features =markers )
combined$Type1<-factor(combined$Type1,levels=c( "CD8-WT" ,"CD8-KO" , "NK-WT" , "NK-KO"  ))


Exp_table<-data.frame(Cluster=combined$Type1,t(combined@assays$RNA@counts))
ave_Exp_table<-aggregate(.~Cluster,data=Exp_table,mean)
rownames(ave_Exp_table)<-ave_Exp_table$Cluster
ave_Exp_table<-ave_Exp_table[,-1]
ave_Exp_table<-t(data.frame(ave_Exp_table))

colData1<-data.frame(Cluster=c(rep("CD8",2),rep("NK",2)))
rownames(colData1)<-colnames(ave_Exp_table)

rowData1<-data.frame(Markers=c(
  rep("Naive markers",6),

  rep("Cytotoxic markers",8),
  rep("Inhibitory receptors",5),
  rep("Proliferating makers",4)
  
))
rownames(rowData1)<-markers
ave_Exp_table<-ave_Exp_table[markers,]

p1<-pheatmap::pheatmap(ave_Exp_table,
                       color=colorRampPalette(c("navy" ,"navy" ,'white','#D97777','#7E2324'), bias=1)(50), border_color=NA,
                       #color=colorRampPalette(c('#3C5488FF','white','#DC0000FF'), bias=1)(50), border_color=NA,
                       
                       #color=colorRampPalette(c('red',"blue"), bias=1)(50), border_color=NA,
                       annotation_row = rowData1,
                       annotation_col = colData1,
                       cluster_rows = F,
                       cluster_cols = F,
                       scale = "row",
                       gaps_row=c(6,14,19),
                       gaps_col = c(2),
                       angle_col = 45
)
print(p1)
p1<-plot_grid(p1$gtable)
pdf("Figures/CD8_markers.pdf",width = 4.6,height =5)
print(p1)
dev.off()




######Figure 2g,h########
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


sub_sce<-readRDS("3.Cluster/13.Annotation/2.CD8_annotation.rds")
sub_sce<-subset(sub_sce,subset=Type %in% c("WT", "KO"))
sub_sce$Type<-factor(sub_sce$Type,levels = c("WT", "KO"))
sub_sce<-subset(sub_sce,subset=Cluster %in% c("CD8"))
#sub_sce$SubCluster<-gsub("DC_|Neutro_|TAM_|Mono_","",sub_sce$SubCluster)
sub_sce <- RunUMAP(sub_sce, reduction = "pca", dims = 1:15)

sub_sce$SubCluster<-factor(sub_sce$SubCluster,levels=c("CD8_C1_Tpex-Ccr7", "CD8_C2_Tem-Nkg7",  "CD8_C3_Tex-Pdcd1", "CD8_C4_ISG-Ifit1" ,"CD8_C5-Prolif"  ))       

Idents(sub_sce)<-sub_sce$SubCluster
new.cluster.id<-c("CD8_C1_Tpex"    ,  "CD8_C2_Tem"  ,    "CD8_C3_Tex" ,  
                  "CD8_C4_ISG" ,"CD8_C5"    ) 



names(new.cluster.id)<-levels(sub_sce)
sub_sce<-RenameIdents(sub_sce,new.cluster.id)
sub_sce$SubCluster1<-Idents(sub_sce)


sce<-as.SingleCellExperiment(sub_sce)
reducedDim(sce, "umap")<-Embeddings(object = sub_sce, reduction = "umap")
reducedDim(sce, "tsne")<-Embeddings(object = sub_sce, reduction = "tsne")

Cluster<-unique(sort(sce$SubCluster))
library(RColorBrewer)
g.colSet1<- c("#A6CEE3", "#62A3CB", "#6A3D9A" ,"#FDBF6F", "#C99B7D", "#68AB9F",
              "#1F78B4" ,"#B2DF8A" , "#33A02C", "#FB9A99", "#EF595A", "#CAB2D6",
              "#9A77B8" ,"#D7A5A0" ,"#E31A1C" ,"#E4986B", "#FF7F00")
g.colSet1<-g.colSet1[1:length(Cluster)]
names(g.colSet1)<-Cluster
#g.colSet1<-list("SubCluster"=g.colSet1)

library(ggforce)
sub_sce<-AddMetaData(sub_sce,sub_sce@reductions$umap@cell.embeddings,col.name = colnames(sub_sce@reductions$umap@cell.embeddings))
class_avg <- sub_sce@meta.data %>%
  group_by(SubCluster1) %>%
  dplyr::summarise(
    umap_1 = median(umap_1),
    umap_2 = median(umap_2)
  )


p1<-ggplot(sub_sce@meta.data ,aes(x=umap_1,y=umap_2,color=SubCluster))+
  geom_point(aes(color=SubCluster),size=0.1) +
  scale_color_manual(breaks = c(levels(sub_sce$SubCluster)),
                     labels= c( "CD8_C1_Tpex-Ccr7", "CD8_C2_Tem-Nkg7",  "CD8_C3_Tex-Pdcd1", "CD8_C4_ISG-Ifit1" ,"CD8_C5-Prolif"        ),
                     values = g.colSet1)+
  ggtitle("Clustering of T cells")+
  geom_text(aes(label = SubCluster1), data = class_avg,color="black",size=3)+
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


p2<-ggplot(sub_sce@meta.data ,aes(x=umap_1,y=umap_2,color=SubCluster))+
  geom_point(aes(color=SubCluster),size=0.1,alpha=0.6) +
  scale_color_manual(breaks = c(levels(sub_sce$SubCluster)),
                     labels= c( "CD8_C1_Tpex-Ccr7", "CD8_C2_Tem-Nkg7",  "CD8_C3_Tex-Pdcd1", "CD8_C4_ISG-Ifit1" ,"CD8_C5-Prolif"   ),
                     values = g.colSet1)+
  theme_classic()+
  theme(plot.title = element_text(size = 12,hjust = 0.5),
        ##axis.title = element_text(size = 10),
        panel.border = element_rect(fill=NA,color="grey",size=0.5),
        axis.text = element_blank(),
        axis.title = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        legend.position = "none",
        legend.text = element_text(size = 10),
        strip.text  = element_text(size = 12),
        strip.background = element_blank())+ 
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


umap_data<-combined@meta.data


sample_ID<-runif(10000,1,ncol(combined))
cell_ID<-colnames(combined)[sample_ID]
combined$merge_var<-"Drop"
combined$merge_var[colnames(combined) %in% cell_ID]<-"Keep"
Idents(combined)<-combined$merge_var
sub_sce<-subset(combined,idents="Keep")

umap_data1<-sub_sce@meta.data

library(ggpointdensity)

p3<-ggplot(data=umap_data,aes(umap_1,umap_2))+
  
  #geom_hex(bins=150,size=0) +
  geom_pointdensity(data=umap_data1,aes(umap_1,umap_2),size=1)+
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
  
  geom_text_repel(aes(label = SubCluster1), data = class_avg,color="white",size=3)+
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

