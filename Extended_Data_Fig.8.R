library(ggplot2)
library(ggpubr)


########Figure S8l########
up_path<-paste("my_analysis.Gsea.1730722689578/gsea_report_for_SG1_1730722689578.tsv",sep="")
up_table<-read.table(up_path,sep="\t", header = T)
up_table<-up_table[,-ncol(up_table)]
up_table<-na.omit(up_table)
up_table<-up_table
up_table$FDR.q.val[which(up_table$FDR.q.val==0)]<-1*10^-4
up_table$FDR<-up_table$FDR.q.val
#up_table<-up_table[which(up_table$FDR<0.05),]
if (nrow(up_table)>5){
  up_table<-up_table[1:5,]  
}


down_path<-paste("my_analysis.Gsea.1730722689578/gsea_report_for_NC_1730722689578.tsv",sep="")
down_table<-read.table(down_path,sep="\t", header = T)
down_table<-down_table[,-ncol(down_table)]
down_table<-na.omit(down_table)
down_table<-down_table
down_table$FDR.q.val[which(down_table$FDR.q.val==0)]<-1*10^-4
down_table$FDR<-down_table$FDR.q.val
if (nrow(down_table)>5){
  down_table<-down_table[1:5,]  
}

total_table<-rbind(up_table,down_table)


p1<-ggplot(total_table, aes(x=reorder(NAME, NES), y=NES,fill=FDR))+
  geom_bar(stat="identity",width=0.8)+
  scale_fill_gradient(low = "red", high = "blue")+
  theme_bw()+
  ggtitle(paste("Hallmarks (SG1 vs. CTL)",sep="-")) +
  theme()+
  xlab("Pathways")+
  coord_flip()
print(p1)



up_path<-paste("my_analysis.Gsea.1730723118767/gsea_report_for_SG2_1730723118767.tsv",sep="")
up_table<-read.table(up_path,sep="\t", header = T)
up_table<-up_table[,-ncol(up_table)]
up_table<-na.omit(up_table)
up_table<-up_table
up_table$FDR.q.val[which(up_table$FDR.q.val==0)]<-1*10^-4
up_table$FDR<-up_table$FDR.q.val
#up_table<-up_table[which(up_table$FDR<0.05),]
if (nrow(up_table)>5){
  up_table<-up_table[1:5,]  
}



down_path<-paste("my_analysis.Gsea.1730723118767//gsea_report_for_NC_1730723118767.tsv",sep="")
down_table<-read.table(down_path,sep="\t", header = T)
down_table<-down_table[,-ncol(down_table)]
down_table<-na.omit(down_table)
down_table<-down_table
down_table$FDR.q.val[which(down_table$FDR.q.val==0)]<-1*10^-4
down_table$FDR<-down_table$FDR.q.val
if (nrow(down_table)>5){
  down_table<-down_table[1:5,]  
}

total_table<-rbind(up_table,down_table)


p2<-ggplot(total_table, aes(x=reorder(NAME, NES), y=NES,fill=FDR))+
  geom_bar(stat="identity",width=0.8)+
  scale_fill_gradient(low = "red", high = "blue")+
  theme_bw()+
  ggtitle(paste("Hallmarks (SG2 vs. CTL)",sep="-")) +
  theme()+
  xlab("Pathways")+
  coord_flip()
print(p2)

pdf("GSEA_plot.pdf",width = 6,height = 6)
print(p1+p2+plot_layout(ncol=1,nrow = 2))
dev.off()
