library(tidyverse);library(data.table);library(stringr)
library(ggplot2)
library(survival);library(survminer)
library(meta)
options(stringsAsFactors = F)

#### Extended Data Fig.2b
c = read.csv("./cor_CNV_expr_SHARPIN.csv")
c$CA = str_remove(c$CA,".rdata")
c = c %>% arrange(spearman_r) %>% dplyr::mutate(X=seq(1,nrow(.),1))
c$CA = factor(c$CA,levels = unique(c$CA),ordered = T)

label_data <- c
number_of_bar <- nrow(label_data)

angle <-  90 - 360 * (label_data$X-0.5) /number_of_bar     # I substract 0.5 because the letter must have the angle of the center of the bars. Not extreme right(1) or extreme left (0)
# calculate the alignment of labels: right or left
# If I am on the left part of the plot, my labels have currently an angle < -90
label_data$hjust<-ifelse( angle < -90, 1, 0)
# flip angle BY to make them readable
label_data$angle<-ifelse(angle < -90, angle+180, angle)
head(label_data)
#  id individual value
#1  1   Mister 1    36
#2  2   Mister 2    61
#3  3   Mister 3    36
#4  4   Mister 4   100
#5  5   Mister 5    20
#6  6   Mister 6    77
p <- ggplot(c, aes(x=as.factor(CA), y=spearman_r,fill=-log(pv_adj+10^(-125)))) +       # Note that id is a factor. If x is numeric, there is some space between the first bar
  # This add the bars with a blue color
  geom_bar(stat="identity") +
  scale_fill_gradient2(low = "white",mid = "#FFF0F5",high = "#D1A3D1")+
  # Limits of the plot = very important. The negative value controls the size of the inner circle, the positive one is useful to add size over each bar
  ylim(-0.3,1) +
  
  # Custom the theme: no axis title and no cartesian grid
  theme_minimal() +
  theme(
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank()
    # plot.margin = unit(rep(-1,4), "cm")      # Adjust the margin to make in sort labels are not truncated!
  ) +
  
  # This makes the coordinate polar instead of cartesian.
  coord_polar(start = 0) +
  
  # Add the labels, using the label_data dataframe that we have created before
  geom_text(data=label_data, aes(x=as.factor(CA), y=spearman_r+0.01,label=CA, hjust=hjust), 
            color="black", fontface="bold",alpha=0.6, size=2.5, 
            angle= label_data$angle, inherit.aes = FALSE ) +
  geom_text(data=label_data, aes(x=as.factor(CA), y=spearman_r-0.18,label=round(spearman_r,2), hjust=hjust), 
            color="black", fontface="bold",alpha=0.6, size=2.5, 
            angle= label_data$angle, inherit.aes = FALSE ) 

pdf("./cor_barplot.pdf",width = 7,height = 5)
p
dev.off()



#### Extended Data Fig.2d 
wdfx = readRDS('fig20250227_www/data/SHARPIN_DEG_results.rds') 

format_pvalue_sci <- function(p_value, digits = 1) {

  result <- formatC(p_value, format = "e", digits = digits)
  
  return(result)
}

pdt = readRDS('SHARPIN_expr_tcga_for_deg.rds')
pdt2 = pdt %>% inner_join(wdfx) %>% 
  #mutate(sig = ifelse(padj<.001/2,'***',ifelse(padj<.01/2,'**',ifelse(padj<.05/2,'*','')))) %>% 
  mutate(sig = format_pvalue_sci(padj,digits = 1)) %>% 
  mutate(CA2=paste0(CA,'\n',sig))

FigS2D= ggplot(pdt2,aes(x=type,y=X))+
  geom_jitter(aes(col=type),size=.0001,alpha=.3)+
  geom_boxplot(aes(col=type),alpha=0,size=.25)+
  scale_fill_manual(values = c(rgb(67, 86, 195,maxColorValue = 255),rgb(195, 61, 49,maxColorValue = 255)))+
  scale_color_manual(values = c(rgb(67, 86, 195,maxColorValue = 255),rgb(195, 61, 49,maxColorValue = 255)))+
  ylab('SHARPIN Expression, log2(TPM+0.001)')+
  coord_flip()+
  facet_wrap(~CA2,ncol=1,strip.position='left')+
  #facet_wrap(.~CA2,nrow=1,strip.position='left')
  theme_bw()+
  theme(legend.position = 'top',legend.title = element_blank(),
        strip.text.y.left = element_text(angle = 0, hjust = 0.5), 
        #strip.text.x.left = element_text(angle = 90),
        axis.title.y = element_blank(),axis.text.y = element_blank(),axis.ticks.y = element_blank())

#### Extended Data Fig.2e 
io_data = readRDS('fig20250227_www/data/SHARPIN_IO_response.rds')

io_data2 = io_data %>% 
  mutate(n=c(120,16,51)) %>% 
  mutate(dat2=c('Braun-CM025, RCC','Cho, NSCLC', 'Riaz, SKCM')) %>% 
  mutate(ID=paste0(dat2,' (n=',n,')'))

mta = metagen(ce_orr, 
              lower = ce_orr-se_orr, 
              upper = ce_orr+se_orr,
              studlab = dat2, 
              sm = "OR", 
              data = io_data2, 
              backtransf = F)

FigS1I = forest(mta,layout = 'meta',
       leftcols = c('ID','w.random','effect','ci'),
       rightcols = F,
       width = c(.1),
       col.square = rgb(67,135,192, maxColorValue = 255),
       col.diamond.random = rgb(128,128,192, maxColorValue = 255),
       xlim = c(-10,2),
       common = F,
       spacing = 2)
