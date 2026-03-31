library(CellChat)
library(ggplot2)
library(ggalluvial)
library(svglite)
library(Seurat)
setwd("/home/zhengyq/data/single_cell/Luohy/3.scRNA_PD1_wang/")



######Figure 7g######
cellchat1<-readRDS("6.cell_chat/1.major/WT.RDS")
cellchat2<-readRDS("6.cell_chat/1.major/KO.RDS")
cellchat <- mergeCellChat(list(cellchat1, cellchat2), add.names = c("WT", "KO"))

groupSize <- as.numeric(table(cellchat@idents))
levels(cellchat@idents) 
vertex.receiver = seq(1,4) # a numeric vector


pdf("6.cell_chat/1.major/Tgd_chat.pdf",width = 6,height = 4)
pathways.show <- "COMPLEMENT"
select_list<-"LAMA|PDCD1|CCR|CCL|CXCL|KLR"
pairLR.use = data.frame(interaction_name=cellchat1@LR$LRsig$interaction_name[grepl(select_list,cellchat1@LR$LRsig$interaction_name)])
cell_chat_p1<-netVisual_bubble(cellchat, pairLR.use = pairLR.use,  comparison = c(1, 2) , sources.use = c(1:19), targets.use = 12, remove.isolate = FALSE)
print(cell_chat_p1)

dev.off()

pdf("6.cell_chat/1.major/CD8_chat.pdf",width = 6,height = 6)
pathways.show <- "COMPLEMENT"
select_list<-"LAMA|PDCD1|CCR|CCL|CXCL|CD8|KLR"
pairLR.use = data.frame(interaction_name=cellchat1@LR$LRsig$interaction_name[grepl(select_list,cellchat1@LR$LRsig$interaction_name)])
cell_chat_p1<-netVisual_bubble(cellchat, pairLR.use = pairLR.use,  comparison = c(1, 2) , sources.use = c(1:19), targets.use = 3, remove.isolate = FALSE)
print(cell_chat_p1)

dev.off()

gg1<-rankNet(cellchat,mode = "comparison",targets.use = 12,stacked = T,
             do.stat = T,sources.use = "Epi",
             color.use = RColorBrewer::brewer.pal(3,"Set1")[2:1])+
  ggtitle("Epi to Tgd cells")
pdf("6.cell_chat/1.major/Tgd_flow.pdf",width = 3,height = 3)
gg1
dev.off()


gg1<-rankNet(cellchat,mode = "comparison",targets.use = 3,stacked = T,
             do.stat = T,sources.use = "Epi",
             color.use = RColorBrewer::brewer.pal(3,"Set1")[2:1])+
  ggtitle("Epi to CD8 cells")
pdf("6.cell_chat/1.major/CD8_flow.pdf",width =3,height = 3.5)
gg1
dev.off()





#####Figure 7h######
sub_sce<-readRDS("3.Cluster/13.Annotation/2.CD8_annotation.rds")
Idents(sub_sce)<-sub_sce$Type
DefaultAssay(sub_sce)<-"RNA"
sub_sce<-ScaleData(sub_sce)
sub_sce$Type<-factor(sub_sce$Type,levels = c("WT", "KO"))
Vln_P1<-VlnPlot(sub_sce,features = c("Klrk1") ,
cols = RColorBrewer::brewer.pal(3,"Set1")[2:1],
group.by = "Cluster",
split.by = "Type",
ncol = 2,pt.size=0.1,combine = F)

Vln_P1
pdf("Figures/Tgd_Nkg_exp.pdf",width = 5,height = 3.5)
print(Vln_P1)
dev.off()






#####Figure 7o######

library(ggpubr)
library(magrittr)
library(ggsignif)
library(ggplot2)
library(ggsci)
library(RColorBrewer)
library(survminer)
library(survival)

Gene_name="Tgd"
Markers<-c("MTDH","SH2D1A","GLMN","PIAS4","CCR5","CIAO1","NCR3","RGS9","GPR171","CD2","CXCR3","PSMD4","MELK","CDC123","CDC5L","CENPA","CD101","DCAF7","LAG3","LAIR2","PSMA1","DBR1","RC3H2","PDE4A","TMEM110","RNF167","ACTR8","IL4","PSTPIP1","ARPC2","ABCD2","BUB1","ASXL2","SCAMP2","CCNF","NCDN","SPC25","PPID","RAD50","ZNF668","IL2RA","PRF1","GZMA","DGCR14","STX8","FAF1","GRAP2","KIF2C","CD300A","FASLG","GMIP","NUSAP1","CCR3","TAB2","KIF22","BARD1","RRM2","GNLY","SMC2","ZBTB32","CSNK1G1","LCP2","GPKOW","SLC26A4","GLE1","CD244","NKG7","MNAT1","GZMB","IL5","ARMC1","RB1","UCHL5","SRF","USP1","DLGAP5","COMMD8","COX8A","IFNG","CCR2","ECT2","RALY","RNF6","LTA","MKI67","MSH3","GLO1","PEX2","GPR68","SF3B4","CENPN","TIPRL","CCL1","HAT1","CHEK1","SAC3D1","IL2RB","NEK2","CLIC1","DR1","H2AFX","PTP4A2","TOP3B","CTLA4","POP4","SHMT2","CSTF1","DCLRE1A","AK2","SFXN1","TACC3","GYG1","UEVLD","PSMC4","HIC1","PSMA3","TOR1A","TDP1","IL12RB1","ATP8B4","KLHL7","TMPO","RPA1","MMP25","PTPN7","ARPP19","PSMD13","SOS1","NCAPD3","HMOX2","PSMD7","PTPN4","STIP1","GMEB1","SLAMF1","PSMB2","NFKBIB","RRM1","SLC25A32","RANBP3","PTPN9","CENPJ","ITGB7","WBP11","DAXX","ASCC1","ARPC5L","GZMH","CLPP","HSPB11","PFN1","CHMP4A","ITGAL","HNRNPF","CEP55","HIVEP3","KLRG1","HMGN4","RAD21","TINF2","RBL1","TBX21","LIM2","CCNA2","IL26","MFSD5","GPI","AURKA","CDC25C","SASH3","PDE6D","PLK4","HNRNPUL1","IL13","ZBTB16","TPX2","KIF2A","CD96","DBF4","NMT1","FZR1","CD40LG","PBK","CD247","CXCR6","ZCCHC4","CDK1","INPP4A","PPP1CA","TAF1B","PSMD14","FAM96B","IL18RAP","GPR15","MRPS15","PVRIG","KIF14","AGGF1","GZMK","CHST12","ZNF174","COLQ","VANGL1","KIF11","PUF60","FAM120A","HJURP","G3BP2","DRG2","TOR1AIP1","TTK","RACGAP1","ZMAT5","ACD","AMZ2","ATG5","IKZF4")
mysymbol1<-data.frame(Gene_set="Tgd",Gene_symbol=Markers)
Gene_name="IFN"
Markers<-c("ADAR","APOL6","ARID5B","ARL4A","AUTS2","B2M","BANK1","BATF2","BPGM","BST2","BTG1","C1R","C1S","CASP1","CASP3","CASP4","CASP7","CASP8","CCL2","CCL5","CCL7","CD274","CD38","CD40","CD69","CD74","CD86","CDKN1A","CFB","CFH","CIITA","CMKLR1","CMPK2","CSF2RB","CXCL10","CXCL11","CXCL9","DDX58","DDX60","DHX58","EIF2AK2","EIF4E3","EPSTI1","FAS","FCGR1A","FGL2","FPR1","FTSJD2","GBP4","GBP6","GCH1","GPR18","GZMA","HERC6","HIF1A","HLA-A","HLA-B","HLA-DMA","HLA-DQA1","HLA-DRB1","HLA-G","ICAM1","IDO1","IFI27","IFI30","IFI35","IFI44","IFI44L","IFIH1","IFIT1","IFIT2","IFIT3","IFITM2","IFITM3","IFNAR2","IL10RA","IL15","IL15RA","IL18BP","IL2RB","IL4R","IL6","IL7","IRF1","IRF2","IRF4","IRF5","IRF7","IRF8","IRF9","ISG15","ISG20","ISOC1","ITGB7","JAK2","KLRK1","LAP3","LATS2","LCP2","LGALS3BP","LY6E","LYSMD2","1-Mar","METTL7B","MT2A","MTHFD2","MVP","MX1","MX2","MYD88","NAMPT","NCOA3","NFKB1","NFKBIA","NLRC5","NMI","NOD1","NUP93","OAS2","OAS3","OASL","OGFR","P2RY14","PARP12","PARP14","PDE4B","PELI1","PFKP","PIM1","PLA2G4A","PLSCR1","PML","PNP","PNPT1","PRIC285","PSMA2","PSMA3","PSMB10","PSMB2","PSMB8","PSMB9","PSME1","PSME2","PTGS2","PTPN1","PTPN2","PTPN6","RAPGEF6","RBCK1","RIPK1","RIPK2","RNF213","RNF31","RSAD2","RTP4","SAMD9L","SAMHD1","SECTM1","SELP","SERPING1","SLAMF7","SLC25A28","SOCS1","SOCS3","SOD2","SP110","SPPL2A","SRI","SSPN","ST3GAL5","ST8SIA4","STAT1","STAT2","STAT3","STAT4","TAP1","TAPBP","TDRD7","TNFAIP2","TNFAIP3","TNFAIP6","TNFSF10","TOR1B","TRAFD1","TRIM14","TRIM21","TRIM25","TRIM26","TXNIP","UBE2L6","UPP1","USP18","VAMP5","VAMP8","VCAM1","WARS","XAF1","XCL1","ZBP1","ZNFX1")
mysymbol2<-data.frame(Gene_set="IFN",Gene_symbol=Markers)
mysymbol<-rbind(mysymbol1,mysymbol2)

colnames(mysymbol)<-c("Gene_set","Gene_symbol")
head(mysymbol)
table(mysymbol$Gene_set)



type <- unique(mysymbol$Gene_set)
type
gs <- list()
for (i in type){
  tmp <- mysymbol$Gene_symbol[which(mysymbol$Gene_set == i)]
  tmp <- list(tmp)
  gs <- c(gs,tmp)
}
names(gs) <- type
gs

library(GSVA)


pdf_path=paste0("/home/zhengyq/data/single_cell/Luohy/3.scRNA_PD1_wang/",Gene_name,"_ICB_survival.pdf")
pdf(pdf_path,width = 8,height =5)

##Gide2019

study_name<-"Gide2019_PD1/PD1+CTLA4"
surv_table<-read.table("/home/zhengyq/data/TCGA/TIDE_ICB_data/Gide2019_PD1_Melanoma_RNASeq/ICB.Gide2019_Pembrolizumab-Nivolumab_Melanoma.clinical",header = T,stringsAsFactors = F,sep="\t")
colnames(surv_table)[1]<-"Tumor_ID"
surv_table<-na.omit(surv_table)
surv_table1<-surv_table
path<-paste("/home/zhengyq/data/TCGA/TIDE_ICB_data/Gide2019_PD1_Melanoma_RNASeq/ICB.Gide2019_Pembrolizumab-Nivolumab_Melanoma.self_subtract",sep="")
RNA_matrix<-read.table(path,header = T,stringsAsFactors = F)
RNA_matrix<-data.frame(ENTREZID=rownames(RNA_matrix),RNA_matrix)



gene_probe<-data.table::fread("/home/zhengyq/data/TCGA/TIDE_ICB_data/Homo_sapiens.gene_info",header = T,stringsAsFactors = F)
gene_probe<-data.frame(gene_probe[,c("GeneID","Symbol")])
colnames(gene_probe)[1]<-"ENTREZID"
colnames(RNA_matrix)[1]<-"ENTREZID"
RNA_matrix<-merge(gene_probe,RNA_matrix,by="ENTREZID")
RNA_matrix<-data.frame(RNA_matrix)
RNA_matrix<-RNA_matrix[which(!(duplicated(RNA_matrix$Symbol))),]
rownames(RNA_matrix)<-RNA_matrix$Symbol

RNA_matrix1<-RNA_matrix[,-1]


study_name<-"Gide2019_PD1_Melanoma_RNASeq"
surv_table<-read.table("/home/zhengyq/data/TCGA/TIDE_ICB_data/Gide2019_PD1+CTLA4_Melanoma_RNASeq/ICB.Gide2019_Pembrolizumab-Nivolumab+Ipilimumab_Melanoma.clinical",header = T,stringsAsFactors = F,sep="\t")
colnames(surv_table)[1]<-"Tumor_ID"
surv_table$Tumor_ID<-paste0("M",surv_table$Tumor_ID)
surv_table<-na.omit(surv_table)
surv_table2<-surv_table

path<-paste("/home/zhengyq/data/TCGA/TIDE_ICB_data/Gide2019_PD1+CTLA4_Melanoma_RNASeq/ICB.Gide2019_Pembrolizumab-Nivolumab+Ipilimumab_Melanoma.self_subtract",sep="")
RNA_matrix<-read.table(path,header = T,stringsAsFactors = F)
RNA_matrix<-data.frame(ENTREZID=rownames(RNA_matrix),RNA_matrix)



gene_probe<-data.table::fread("/home/zhengyq/data/TCGA/TIDE_ICB_data/Homo_sapiens.gene_info",header = T,stringsAsFactors = F)
gene_probe<-data.frame(gene_probe[,c("GeneID","Symbol")])
colnames(gene_probe)[1]<-"ENTREZID"
colnames(RNA_matrix)[1]<-"ENTREZID"
RNA_matrix<-merge(gene_probe,RNA_matrix,by="ENTREZID")
RNA_matrix<-data.frame(RNA_matrix)
RNA_matrix<-RNA_matrix[which(!(duplicated(RNA_matrix$Symbol))),]
rownames(RNA_matrix)<-RNA_matrix$Symbol
colnames(RNA_matrix)<-gsub("X","M",colnames(RNA_matrix))
RNA_matrix2<-RNA_matrix[,-1]


RNA_matrix<-merge(RNA_matrix1,RNA_matrix2,by="Symbol")
surv_table<-rbind(surv_table1,surv_table2)

rownames(RNA_matrix)<-RNA_matrix$Symbol
RNA_matrix<-data.frame(RNA_matrix[,2:ncol(RNA_matrix)])
RNA_matrix<-as.matrix(RNA_matrix)

es.dif <- gsva(RNA_matrix, gs, method = "ssgsea", ssgsea.norm = T, mx.diff=TRUE, verbose=FALSE, parallel.sz=20)

##survplot

select_fpkm_matrix<-data.frame(Tumor_ID=colnames(RNA_matrix),
                               gene1=as.numeric(es.dif[1,]),
                               gene2=as.numeric(es.dif[2,]))
select_fpkm_matrix$Tumor_ID<-gsub("X","",select_fpkm_matrix$Tumor_ID)

##Cut off by OS
merged_matrix<-merge(select_fpkm_matrix,surv_table,by="Tumor_ID")
Gene_name="IFN-H"
merged_matrix$gene_level<-"NK-L + IFN-L"
merged_matrix$gene_level[merged_matrix$gene1>median(merged_matrix$gene1)&merged_matrix$gene2>median(merged_matrix$gene2)]<-"NK-H + IFN-H"
merged_matrix$gene_level[merged_matrix$gene1<median(merged_matrix$gene1)&merged_matrix$gene2>median(merged_matrix$gene2)]<-"NK-L + IFN-H"
merged_matrix$gene_level[merged_matrix$gene1>median(merged_matrix$gene1)&merged_matrix$gene2<median(merged_matrix$gene2)]<-"NK-H + IFN-L"
merged_matrix<-merged_matrix[merged_matrix$gene_level %in% c("NK-H + IFN-H","NK-L + IFN-H"),]



res.cut <- surv_cutpoint(merged_matrix, #数据集
                         time = "PFS", #生存状态
                         event = "PFS.Event", #生存时间
                         variables = c("gene1") #需要计算的数据列名
)
merged_matrix$gene_level<-"NK-L"
merged_matrix$gene_level[merged_matrix$gene1>res.cut$cutpoint$cutpoint]<-"NK-H"


surv_fit<-survfit(Surv(PFS , PFS.Event) ~ gene_level,data= merged_matrix)
gg_surv1<-ggsurvplot(surv_fit,
                     conf.int = F,
                     #fun = "cumhaz",
                     linetype =  1, # Change line type by groups
                     size=0.5,
                     censor = F,
                     #surv.median.line = "hv", # Specify median survival
                     ggtheme = theme_classic(),# Change ggplot2 theme
                     
                     palette = c("#E72C19", "#224FA2"),
                     title = paste(study_name),
                     #font.family = "Arial",
                     #axis
                     xscale = "d_y",
                     pval = T,
                     surv.scale = "percent",
                     #xlim = c(0, 2920), 
                     #break.time.by=730.5,
                     xlab = "Time from diagnosis (years)",
                     #ylim = c(0, 0.05),
                     break.y.by=NULL,
                     ylab = "PFS rate (%)",
                     #legend
                     legend = c(0.75,0.75),
                     legend.title = Gene_name,
                     legend.labs = c("NK-H","NK-L"),
                     #risk table
                     risk.table = T,# Add risk table
                     
                     #字体
                     font.tickslab = c(10, "black"),
                     font.x = c(10, "black"),
                     font.y = c(10, "black"),
                     font.main = c(10, "black"),
                     font.legend = c(10, "black"),
)
gg_surv1$plot<-gg_surv1$plot+theme(plot.title = element_text(hjust = 0.5)) 


select_fpkm_matrix<-data.frame(Tumor_ID=colnames(RNA_matrix),
                               gene1=as.numeric(es.dif[1,]),
                               gene2=as.numeric(es.dif[2,]))
select_fpkm_matrix$Tumor_ID<-gsub("X","",select_fpkm_matrix$Tumor_ID)

##Cut off by OS
merged_matrix<-merge(select_fpkm_matrix,surv_table,by="Tumor_ID")
Gene_name="IFN-L"
merged_matrix$gene_level<-"NK-L + IFN-L"
merged_matrix$gene_level[merged_matrix$gene1>median(merged_matrix$gene1)&merged_matrix$gene2>median(merged_matrix$gene2)]<-"NK-H + IFN-H"
merged_matrix$gene_level[merged_matrix$gene1<median(merged_matrix$gene1)&merged_matrix$gene2>median(merged_matrix$gene2)]<-"NK-L + IFN-H"
merged_matrix$gene_level[merged_matrix$gene1>median(merged_matrix$gene1)&merged_matrix$gene2<median(merged_matrix$gene2)]<-"NK-H + IFN-L"
merged_matrix<-merged_matrix[merged_matrix$gene_level %in% c("NK-H + IFN-L","NK-L + IFN-L"),]

merged_matrix$gene_level<-"Low"
merged_matrix$gene_level[merged_matrix$gene1>res.cut$cutpoint$cutpoint]<-"High"


surv_fit<-survfit(Surv(PFS , PFS.Event) ~ gene_level,data= merged_matrix)
gg_surv11<-ggsurvplot(surv_fit,
                     conf.int = F,
                     #fun = "cumhaz",
                     linetype =  1, # Change line type by groups
                     size=0.5,
                     censor = F,
                     #surv.median.line = "hv", # Specify median survival
                     ggtheme = theme_classic(),# Change ggplot2 theme
                     
                     palette = c("#E72C19", "#224FA2"),
                     title = paste(study_name),
                     #font.family = "Arial",
                     #axis
                     xscale = "d_y",
                     pval = T,
                     surv.scale = "percent",
                     #xlim = c(0, 2920), 
                     #break.time.by=730.5,
                     xlab = "Time from diagnosis (years)",
                     #ylim = c(0, 0.05),
                     break.y.by=NULL,
                     ylab = "PFS rate (%)",
                     #legend
                     legend = c(0.75,0.75),
                     legend.title = Gene_name,
                     legend.labs = c("NK-H","NK-L"),
                     #risk table
                     risk.table = T,# Add risk table
                     
                     #字体
                     font.tickslab = c(10, "black"),
                     font.x = c(10, "black"),
                     font.y = c(10, "black"),
                     font.main = c(10, "black"),
                     font.legend = c(10, "black"),
)
gg_surv11$plot<-gg_surv11$plot+theme(plot.title = element_text(hjust = 0.5)) 
print(gg_surv1$plot+gg_surv11$plot+gg_surv1$table+gg_surv11$table+plot_layout(heights = c(3,1)))


dev.off()