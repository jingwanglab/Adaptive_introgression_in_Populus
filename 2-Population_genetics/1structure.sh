#### LD-pruned
vcftools --gzvcf pda_chr.vcf.gz --plink --out pda
plink --file pda --maf 0.05 --geno 0.1 --indep-pairwise 50 10 0.2 --allow-extra-chr --allow-no-sex --make-bed --out pda
sed -i -e '/Contig/d' pda.prune.in
plink --file pda --extract pda.prune.in --recode --allow-extra-chr --allow-no-sex --make-bed --out pda_ldpruned

#### use Admixture to perform structure analyses 
#!/bin/bash
   set -e
 file="/w/00/g/g00/sangyupeng/pda/final_vcf/vcf/structure_410/pda410_ldpruned.bed"
   outdir="/w/00/g/g00/sangyupeng/pda/final_vcf/vcf/structure_410/K"
   AD="/data/apps/admixture/1.3.0/"
   for K in 1 2 3 4 5 6 7 8 9 10
   do
          echo "cd $outdir;$AD/admixture --cv $file $K|tee log${K}.out" >> /w/00/u/user201/pda_structure.sh
   done

#### Use Rscript to  plot

.libPaths("I:/R/R_library")
library(ggplot2)
library(reshape2)
library(RColorBrewer)
library(dplyr)
library(gridExtra)
setwd("C:/Users/SYP/Desktop/pro_pda414/structure&pca/STRUCTURE")
pda_410=read.csv("F:/pda_paper/Fig1/structure/pedind410_cline.csv",head=T)
##cbPalette<-c("#3867d6","#2d98da","#F8D0AB","#76c691","#FEBB9F","#eb3b5a")   
cbPalette<-c("#3366CC","#2d98da","#F8E8D8","#76c691","#FECCB7","#f16b88")   

Q2=read.table("Q/pda410_snp_ld.2.Q",header=F)
Q3=read.table("Q/pda410_snp_ld.3.Q",header=F)
Q4=read.table("Q/pda410_snp_ld.4.Q",header=F)
Q5=read.table("Q/pda410_snp_ld.5.Q",header=F)
Q6=read.table("Q/pda410_snp_ld.6.Q",header=F)
Q7=read.table("Q/pda410_snp_ld.7.Q",header=F)

data_Q2=cbind(pda_410,Q2)
#PCA_Q2=data_Q2
data_Q2=data_Q2[order(data_Q2$order_cline),]
Q2_new_t=melt(data_Q2,id=c("pop","vcf_ID","ecotype","plink","order_cline","lon","lat"))

data_Q3=cbind(pda_410,Q3)
data_Q3=data_Q3[order(data_Q3$order_cline),]
Q3_new_t=melt(data_Q3,id=c("pop","vcf_ID","ecotype","plink","order_cline","lon","lat"))

data_Q4=cbind(pda_410,Q4)
data_Q4=data_Q4[order(data_Q4$order_cline),]
Q4_new_t=melt(data_Q4,id=c("pop","vcf_ID","ecotype","plink","order_cline","lon","lat"))

data_Q5=cbind(pda_410,Q5)
data_Q5=data_Q5[order(data_Q5$order_cline),]
Q5_new_t=melt(data_Q5,id=c("pop","vcf_ID","ecotype","plink","order_cline","lon","lat"))

data_Q6=cbind(pda_410,Q6)
data_Q6=data_Q6[order(data_Q6$order_cline),]
Q6_new_t=melt(data_Q6,id=c("pop","vcf_ID","ecotype","plink","order_cline","lon","lat"))

data_Q7=cbind(pda_410,Q7)
data_Q7=data_Q7[order(data_Q7$order_cline),]
Q7_new_t=melt(data_Q7,id=c("pop","vcf_ID","ecotype","plink","order_cline","lon","lat"))

p2=ggplot(Q2_new_t, aes(x=reorder(factor(vcf_ID),order_cline),y=value,fill=factor(variable))) + 
  geom_bar(stat='identity',width=0.75) +
  ylab(label ="K=2")+
  theme_bw() +
  theme(
    axis.text.y=element_text(size=6,family="serif"),
    axis.ticks=element_line(
      colour="black",
      size=.001,
      linetype=1,
      lineend=.1),
    axis.ticks.y=element_line(colour="black",unit(.2,"line")),
    axis.ticks.length = unit(0.1,"lines"),
    legend.position='none',axis.title.y = element_text(size = 9),
    axis.title.x = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin=unit(c(0.5,0.1,0.1,1),"mm"))+
  scale_y_continuous(minor_breaks=seq(0,1,0.1),
                     expand = c(0,0),
                     breaks=seq(0.25,1,0.25))+
  scale_x_discrete(breaks=NULL)+
  scale_fill_manual(values=c(cbPalette[6],cbPalette[1]))
p3=ggplot(Q3_new_t, aes(x=reorder(factor(vcf_ID),order_cline),y=value,fill=factor(variable))) + 
  geom_bar(stat='identity',width=0.75) +
  ylab(label ="K=3")+
  theme_bw() +
  theme(
    axis.text.y=element_text(size=6,family="serif"),
    axis.ticks=element_line(
      colour="black",
      size=.001,
      linetype=1,
      lineend=.1),
    axis.ticks.y=element_line(colour="black",unit(.2,"line")),
    axis.ticks.length = unit(0.1,"lines"),
    legend.position='none',axis.title.y = element_text(size = 9),
    axis.title.x = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin=unit(c(0.1,0.1,1,1),"mm"))+
  scale_y_continuous(minor_breaks=seq(0,1,0.1),
                     expand = c(0,0),
                     breaks=seq(0,1,0.25))+
  scale_x_discrete(breaks=NULL)+
  scale_fill_manual(values=c(cbPalette[4],cbPalette[6],cbPalette[1]))

p4=ggplot(Q4_new_t, aes(x=reorder(factor(vcf_ID),order_cline),y=value,fill=factor(variable))) + 
  geom_bar(stat='identity',width=0.75) +
  ylab(label ="K=4")+
  theme_bw() +
  theme(
    axis.text.y=element_text(size=6,family="serif"),
    axis.ticks=element_line(
      colour="black",
      size=.001,
      linetype=1,
      lineend=.1),
    axis.ticks.y=element_line(colour="black",unit(.2,"line")),
    axis.ticks.length = unit(0.1,"lines"),
    legend.position='none',axis.title.y = element_text(size = 9),
    axis.title.x = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin=unit(c(0.1,0.1,1,1),"mm"))+
  scale_y_continuous(minor_breaks=seq(0,1,0.1),
                     expand = c(0,0),
                     breaks=seq(0,1,0.25))+
  scale_x_discrete(breaks=NULL)+
  scale_fill_manual(values=c(cbPalette[6],cbPalette[1],cbPalette[2],cbPalette[4]))

p5=ggplot(Q5_new_t, aes(x=reorder(factor(vcf_ID),order_cline),y=value,fill=factor(variable))) + 
  geom_bar(stat='identity',width=0.75) +
  ylab(label ="K=5")+
  theme_bw() +
  theme(
    axis.text.y=element_text(size=6,family="serif"),
    axis.text.x=element_text(angle=90,hjust=1,vjust=0.5,size=4),
    axis.ticks=element_line(
      colour="black",
      size=.001,
      linetype=1,
      lineend=.1),
    axis.ticks.y=element_line(colour="black",unit(.2,"line")),
    axis.ticks.length = unit(0.1,"lines"),
    legend.position='none',axis.title.y = element_text(size = 9),
    axis.title.x = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin=unit(c(0.1,0.1,1,1),"mm"))+
  scale_y_continuous(minor_breaks=seq(0,1,0.1),
                     expand = c(0,0),
                     breaks=seq(0,1,0.25))+
  #scale_x_discrete(breaks=NULL)+
  scale_fill_manual(values=c(cbPalette[4],cbPalette[2],cbPalette[1],cbPalette[6],cbPalette[5]))

p6=ggplot(Q6_new_t, aes(x=reorder(factor(vcf_ID),order_cline),y=value,fill=factor(variable))) + 
  geom_bar(stat='identity',width=0.75) +
  ylab(label ="K=6")+
  theme_bw() +
  theme(
    axis.text.y=element_text(size=6,family="serif"),
    axis.text.x=element_text(angle=90,hjust=1,vjust=0.5,size=4),
    axis.ticks=element_line(
      colour="black",
      size=.001,
      linetype=1,
      lineend=.1),
    axis.ticks.y=element_line(colour="black",unit(.2,"line")),
    axis.ticks.length = unit(0.1,"lines"),
    legend.position='none',axis.title.y = element_text(size = 9),
    axis.title.x = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin=unit(c(0.1,0.1,1,1),"mm"))+
  scale_y_continuous(minor_breaks=seq(0,1,0.1),
                     expand = c(0,0),
                     breaks=seq(0,1,0.25))+
  #scale_x_discrete(breaks=NULL)+
  scale_fill_manual(values=c(cbPalette[6],cbPalette[4],cbPalette[5],cbPalette[2],cbPalette[1],cbPalette[3]))

all=grid.arrange(p2,p3,p4,p5,heights=c(1.19/7,1.185/7,1.185/7,2.16/7),ncol=1)
ggsave(all,filename='F:/pda_paper/Fig1/structure/structure6.pdf',width=16,height=7,dpi=600,limitsize = FALSE)