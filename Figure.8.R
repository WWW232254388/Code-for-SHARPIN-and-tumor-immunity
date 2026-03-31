rm(list = ls())

library(tidyverse)
library(data.table)
library(Seurat)
library(Matrix)
library(dplyr)
library(hdf5r)

library(tidyverse)
library(data.table)
library(Seurat)
library(Matrix)
library(dplyr)
library(hdf5r)



scRNA = qs::qread("~/scRNA_with_response/GSE123813_BCC/scRNA_final.qs")




#####Fig.8b
###BCC cohort
###################################################################
lubac=FetchData(scRNA,vars = c("SHARPIN","RNF31","RBCK1"))

meta = scRNA@meta.data

meta = cbind(lubac,meta)
table(meta$Celltype..malignancy.)
meta_mal = meta %>% dplyr::filter(Celltype..malignancy.=="Malignant cells") %>% 
  dplyr::select(Patient,Response,TimePoint,Treatment,SHARPIN,RNF31,RBCK1) %>% 
  dplyr::mutate(lubac=(SHARPIN+RNF31+RBCK1)/3)#%>% 
  #pivot_longer(cols = 5:7,names_to = "gene",values_to = "expr")

library(ggpubr)
ggplot(meta_mal,aes(x=TimePoint,y=lubac))+
  geom_boxplot()+
  # ylim(0,3)+
  stat_compare_means(comparisons = list(c("pre","post")))#+
 # facet_grid(~gene)




meta_mal = meta %>% dplyr::filter(Celltype..malignancy.=="Malignant cells") %>% 
  dplyr::select(Patient,Response,TimePoint,Treatment,SHARPIN,RNF31,RBCK1) %>% 
  dplyr::mutate(lubac=(SHARPIN+RNF31+RBCK1)/3)%>% 
  pivot_longer(cols = 5:8,names_to = "gene",values_to = "expr")

ggplot(meta_mal,aes(x=TimePoint,y=expr))+
  geom_boxplot()+
  # ylim(0,3)+
  stat_compare_means(comparisons = list(c("pre","post")))+
  facet_grid(~gene)


lubac_ls = list(c("SHARPIN","RNF31","RBCK1"))
names(lubac_ls[1])="lubac"

scRNA = AddModuleScore(scRNA,features = lubac_ls,assay = 'RNA',slot = "count",name = "lubac")
meta = scRNA@meta.data
meta = cbind(lubac,meta)

meta_mal = meta %>% dplyr::filter(Celltype..malignancy.=="Malignant cells") %>% 
  dplyr::select(Patient,Response,TimePoint,Treatment,SHARPIN,RNF31,RBCK1,lubac1) %>% 
  dplyr::mutate(lubac=(SHARPIN+RNF31+RBCK1)/3)%>% 
  dplyr::filter(lubac>0) %>% 
  pivot_longer(cols = 5:9,names_to = "gene",values_to = "expr") %>% 
  dplyr::filter(gene=="lubac1") #%>%
  # dplyr::filter(expr>0)

meta_mal$TimePoint = factor(meta_mal$TimePoint,levels = c("pre","post"),ordered = T)

meta_mal_pair = meta_mal %>% group_by(Patient,TimePoint,gene) %>% dplyr::summarize(mean_expr=mean(expr),median_expr=median(expr))
meta_mal_pair = meta_mal_pair %>% dplyr::filter(!Patient %in% c("su001","su002","su010"))
table(meta_mal$TimePoint)

pdf("~/help_for_others/www/gdt/SCC_sep_mean.pdf",width = 2,height = 4)
ggplot(meta_mal_pair,aes(x=TimePoint,y=mean_expr))+
  geom_violin(aes(col=TimePoint),fill="transparent",alpha = 1)+
  geom_violin(aes(fill=TimePoint),color="transparent",alpha = 0.7)+
  geom_boxplot(aes(col=TimePoint),fill="transparent",alpha = 1,width=0.3,outliers = FALSE)+
  geom_boxplot(aes(fill=TimePoint),color="transparent",alpha = 0.3,width=0.3,outliers = FALSE)+
  geom_point()+
  geom_line(aes(group=Patient))+
  stat_compare_means(comparisons = list(c("pre","post")))+
  scale_color_manual(values = c("#A0A0A4","#8BABD3"))+
  scale_fill_manual(values = c("#A0A0A4","#8BABD3"))+
  ggtitle("LUBAC")+
  # facet_grid(~gene)+
  RotatedAxis()+
  theme_bw()+
  theme(legend.position = "none")
  # facet_grid(~gene)
dev.off()

pdf("~/help_for_others/www/gdt/SCC.pdf",width = 2,height = 4)
ggplot(meta_mal,aes(x=TimePoint,y=expr))+
  geom_violin(aes(col=TimePoint),fill="transparent",alpha = 1)+
  geom_violin(aes(fill=TimePoint),color="transparent",alpha = 0.7)+
  geom_boxplot(aes(col=TimePoint),fill="transparent",alpha = 1,width=0.3,outliers = FALSE)+
  geom_boxplot(aes(fill=TimePoint),color="transparent",alpha = 0.3,width=0.3,outliers = FALSE)+
  
  # geom_boxplot(aes(fill=time),col="white",width=0.3,outliers = FALSE)+
  # ylim(-5,2)+
  scale_color_manual(values = c("#A0A0A4","#8BABD3"))+
  scale_fill_manual(values = c("#A0A0A4","#8BABD3"))+
  stat_compare_means(comparisons = list(c("pre","post")),method = "wilcox.test")+
  ggtitle("LUBAC")+
  # facet_grid(~gene)+
  RotatedAxis()+
  theme_bw()+
  theme(legend.position = "none")
dev.off()


####RCC cohort
########################################################################################
rm(list = ls())

load("~/scRNA_with_response/SRP308561_ccRCC/scRNA.RData")

meta = scRNA@meta.data

gl = rownames(scRNA) %>% data.frame()

scRNA_br = subset(scRNA,type=="Tumor")

library(org.Hs.eg.db)
library(clusterProfiler)

keytypes(org.Hs.eg.db)

Ensembl_ID <- gl$.

gene_symbol <- bitr(Ensembl_ID, fromType="ENSEMBL", toType="SYMBOL", OrgDb="org.Hs.eg.db")

head(gene_symbol)
sel_gene = gene_symbol %>% dplyr::filter(SYMBOL %in% c("SHARPIN","RNF31","RBCK1")) %>% pull(ENSEMBL)

meta = scRNA_br@meta.data


lubac=FetchData(scRNA_br,vars = sel_gene)
lubac_ls = list(c(sel_gene))
names(lubac_ls[1])="lubac"

scRNA = AddModuleScore(scRNA_br,features = lubac_ls,assay = 'RNA',slot = "data",name = "lubac")
meta = scRNA@meta.data
meta = cbind(lubac,meta)

table(meta$Sample_name)
meta_mal = meta %>% #dplyr::filter(Celltype..malignancy.=="Malignant cells") %>% 
  dplyr::select(Sample_name,ENSG00000179526,ENSG00000092098,ENSG00000125826,lubac1) %>% 
  dplyr::mutate(lubac=(ENSG00000179526+ENSG00000092098+ENSG00000125826)/3)%>% 
  dplyr::filter(lubac>0) %>% 
  pivot_longer(cols = 2:6,names_to = "gene",values_to = "expr") %>% 
  dplyr::mutate(time=ifelse(Sample_name %in% c("Untreated 1","Untreated 2"),"pre","post")) %>% 
  dplyr::filter(gene=="lubac1")


meta_mal$time = factor(meta_mal$time,levels = c("pre","post"),ordered = T) 
table(meta_mal$time)


pdf("~/help_for_others/www/gdt/ccRCC.pdf",width = 2,height = 4)
ggplot(meta_mal,aes(x=time,y=expr))+
  geom_violin(aes(col=time),fill="transparent",alpha = 1)+
  geom_violin(aes(fill=time),color="transparent",alpha = 0.7)+
  geom_boxplot(aes(col=time),fill="transparent",alpha = 1,width=0.3,outliers = FALSE)+
  geom_boxplot(aes(fill=time),color="transparent",alpha = 0.3,width=0.3,outliers = FALSE)+
  
  # geom_boxplot(aes(fill=time),col="white",width=0.3,outliers = FALSE)+
  # ylim(-1,2)+
  scale_color_manual(values = c("#A0A0A4","#8BABD3"))+
  scale_fill_manual(values = c("#A0A0A4","#8BABD3"))+
  stat_compare_means(comparisons = list(c("pre","post")))+
  ggtitle("LUBAC")+
  # facet_grid(~gene)+
  RotatedAxis()+
  theme_bw()+
  theme(legend.position = "none")
dev.off()

