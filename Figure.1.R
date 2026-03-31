library(tidyverse);library(data.table);library(stringr)
library(ggplot2)
library(survival);library(survminer)
library(RobustRankAggreg)
library(ggvenn)
options(stringsAsFactors = F)

# Fig 1B ------
load('fig20250227_www/data/1B.rdata')
les_seq = pdt %>% arrange(ce) %>% pull(les)
dev_len = .05
pdt2 = pdt %>% mutate(les2 = factor(les,levels = les_seq)) %>% 
  mutate(lab_pos = ifelse(ce>0,ce+dev_len,ce-dev_len)) %>% 
  mutate(lab_pos2 = ce + ifelse(ce>0,1,-1)*dev_len)

filter <- 0.15
temp <- 0.1
sep <- 0.02

pdf(file = 'Fig1b.pdf', width = 5, height = 5); pdt2 %>% 
  filter(abs(ce)>=filter) %>% 
  mutate(ce2 = ifelse(ce>0, ce-temp, ce+temp)) %>% 
  {ggplot(data = ., aes(x = ce2, y = les2)) +
      geom_segment(aes(x = 0, xend = ce2, y = les2, yend = les2, color = Effect), 
                   linewidth = 1.5, show.legend = F) +
      geom_vline(xintercept = 0) +
      geom_hline(yintercept = 0.45) +
      annotate(geom = 'rect', xmin = (-filter + temp)*0.9, xmax = -sep, ymin = -Inf, ymax = Inf, fill = 'white') +
      annotate(geom = 'rect', xmin = sep*0.9, xmax = (filter - temp)*0.9, ymin = -Inf, ymax = Inf, fill = 'white') +
      geom_point(aes(size = Proportion, fill = Effect), shape=21) +
      geom_text(aes(label = les), hjust = ifelse(.$ce2 < 0, 1.15, -0.15)) +
      # scale_x_continuous(breaks = c(-5:-2/10 + temp, 0, 2:5/10 - temp), 
      #                    labels = as.character(c(-5:-2/10, 0,  2:5/10)),
      #                    expand = expansion(mult = c(0.5,0.5))) +
      scale_x_continuous(breaks = c(c(-6,-4.5,-3,-1.5)/10+temp,0,c(1.5,3,4.5,6)/10-temp), 
                         labels = as.character(c(-6,-4.5,-3,-1.5,0,1.5,3,4.5,6)/10),
                         expand = expansion(mult = c(0.5,0.5))) +
      scale_color_manual(values = c(rgb(117, 210, 231, maxColorValue = 255),
                                    rgb(243, 128, 131, maxColorValue = 255),
                                    rgb(67, 86, 195, maxColorValue = 255),
                                    rgb(195, 61, 49, maxColorValue = 255))) +
      scale_fill_manual(values = c(rgb(117, 210, 231, maxColorValue = 255),
                                   rgb(243, 128, 131, maxColorValue = 255),
                                   rgb(67, 86, 195, maxColorValue = 255),
                                   rgb(195, 61, 49, maxColorValue = 255))) +
      # ggbreak::scale_x_break(c(sep, temp)) +
      coord_cartesian(clip = 'off') +
      labs(x = 'Interaction K value') +
      theme_classic() +
      theme(axis.title.x.bottom = element_text(face = 'bold', size = 12),
            axis.text.x = element_text(size = 12, color='black', angle = 45, hjust = 1, vjust = 1),
            axis.line.x = element_line(color = "transparent"),
            axis.title.y = element_blank(),  
            axis.text.y = element_blank(),   
            axis.line.y = element_blank(),   
            axis.ticks.y = element_blank(),
            legend.text = element_text(size=12),
            legend.title.position = 'left',
            legend.direction = 'vertical',
            legend.box = "horizontal",
            legend.position = 'top') +
      guides(
        fill = guide_legend(override.aes = list(shape = 22, size = 5)),  
        size = guide_legend(override.aes = list(fill = NA, shape = 21), ncol = 2)  
      )
  }; dev.off()

# Fig 1C ------
clin0=readRDS('cnv_data_20240405/ESCC_Jupiter06_Clinical_SupplementaryTable1.RDS')
c1=clin0 %>% dplyr::select(1:7,9,83)
names(c1)[9]='amp'
surv1=readRDS('fig20250227_www/data/updated_survdata.rds')
c2=c1 %>%  mutate(SUBJID=as.character(SUBJID)) %>% inner_join(surv1,.)

fls=lapply(split(c2,c2$amp),function(xx){
  f1=survfit(Surv(time,status)~Grouping,xx)
  ggsurvplot(f1,xx,pval = T,
             palette = c(rgb(195, 61, 49,maxColorValue = 255),rgb(67, 86, 195,maxColorValue = 255)),
             xlab = 'Time (months)', break.time.by = 12, xlim=c(0,48),
             legend=c(.7,.9),legend.title='',font.legend=12,legend.labs=c('Placebo group','Anti-PD-1 group'))
})

Fig1C = arrange_ggsurvplots(fls,nrow=3,ncol=1)

# Fig 1D ------
cor_freq = readRDS('fig20250227_www/data/Cor_CNV_expr.rds')
ca_num_cor = 30
deg_freq = readRDS('fig20250227_www/data/DEG.rds')
ca_num_deg = 23
io_freq = readRDS('fig20250227_www/data/GSEA_IO_efficacy.rds')
io_num_sig = 5

perc = .5

gene_cor = cor_freq %>% 
  filter(freq> ca_num_cor * perc) %>% 
  pull(gene)
gene_deg = deg_freq %>% 
  filter(freq> ca_num_deg * perc) %>% 
  pull(gene)
gene_io = io_freq %>% 
  filter(freq> io_num_sig * perc) %>% 
  pull(gene)

gene_list = list(Core_gene=gene_cor,DEG=gene_deg,IO_efficacy=gene_io)
Fig1D = ggvenn(gene_list,fill_color = c("#d7eac5", "#cee0f2", "#fcf1d3"),show_percentage = F)

