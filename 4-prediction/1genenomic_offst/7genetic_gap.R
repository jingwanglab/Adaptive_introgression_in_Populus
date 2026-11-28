library(LEA)
library(data.table)
library(ggplot2)
library(dplyr)
future_file <- commandArgs(trailingOnly = TRUE)
temp_str=strsplit(future_file, "/")
temp_str2=strsplit(temp_str[[1]][9], "_")
model=temp_str2[[1]][1]
ssp=temp_str2[[1]][2]
year=temp_str2[[1]][3]

Outdir="/usr_storage2/syp/DOCTOR/GF-PK/5model/offset6model/LEA/gap7977"
outdir=paste(Outdir,"/",model,"/",ssp,"_",year,sep="")
setwd(outdir)
#target_data=read.table("/usr_storage2/syp/DOCTOR/GF-PK/5model/offset6model/LEA/commen_yuce.txt",head=T)
#ID_600w=fread("/usr_storage2/syp/DOCTOR/GEA/LEA/pda410/pda410_ID.txt",head=F)
nowenv_raw=read.csv("/usr_storage2/syp/DOCTOR/GEA/LEA/pda410/69bios_410.csv",head=T)
now_env=nowenv_raw[,c("bio2","bio3","bio4","bio6","bio7","bio9","bio11","bio12","bio13","bio14","bio15","bio16","bio17","bio18","bio19")]
future_raw=read.table(future_file,head=T)
future_env=future_raw[,c("bio2","bio3","bio4","bio6","bio7","bio9","bio11","bio12","bio13","bio14","bio15","bio16","bio17","bio18","bio19")]
#positions <- match(target_data$ID, ID_600w$V1)
#input_geno=fread("/usr_storage2/syp/DOCTOR/GEA/LEA/pda410/pda410.lfmm",head=F)
#positions=read.table("/usr_storage2/syp/DOCTOR/GF-PK/5model/offset6model/LEA/positions.txt",head=T)
#positions=as.numeric(positions$x)
#target_geno=subset(input_geno, select = positions)
#write.table(target_geno,file="/usr_storage2/syp/DOCTOR/GF-PK/5model/offset6model/LEA/target7457.geno",quote=F,row.names=F)
input_geno=fread("/usr_storage2/syp/DOCTOR/GF-PK/5model/offset6model/LEA/gap_all/target7977.lfmm",head=F)

a=genetic.gap (input=input_geno, env=now_env,pred.env=future_env, K=5, scale=TRUE)

BIO_data=read.table("/usr_storage2/syp/DOCTOR/GF-PK/5model/BIOs.txt",head=T)
coord_data=read.table("/usr_storage2/syp/DOCTOR/GF-PK/5model/coord410.txt",head=T)
BIO_data$axe1=a$vectors[,1]^2
BIO_data$axe2=a$vectors[,2]^2
outfile_vector=paste(model,"_",ssp,"_",year,"_vector.csv",sep="")
write.csv(BIO_data,file=outfile_vector,quote=F,row.names = F)

outfile_loading=paste(model,"_",ssp,"_",year,"_loadings.pdf",sep="")
pdf(outfile_loading,width=10,height=5)
opar<-par(no.readonly=TRUE)
par(mfrow = c(1,2))
barplot(a$eigenvalues,
        col = "orange",
        xlab = "Axes",
        ylab = "Eigenvalues")
Delta = now_env[,1:15] - future_env[,1:15]
squared.env.dist = rowSums(Delta^2)
plot(squared.env.dist, a$offset, cex = .6)
par(opar)
dev.off()

coord_data$gap=a$offset
outfile_gap=paste(model,"_",ssp,"_",year,"_gap.csv",sep="")
write.csv(coord_data,file=outfile_gap,quote=F,row.names=F)
coord_data$species<- factor(coord_data$species,levels=c("Pro","BC1","Center","BC2","NE"),ordered=TRUE)
colors=c("#DC3A57","#484748","#48B767","#C8CACC","#315FAB")

outfile_pdf=paste(model,"_",ssp,"_",year,"_gap.pdf",sep="")

p1=ggplot(coord_data,aes(x=factor(species),y=gap,fill=factor(species)))+
  geom_boxplot(outlier.shape = NA)+
  scale_fill_manual(values = colors) +
  xlab("")+
  ylab("gap")+
  ggtitle(paste(model,"_",ssp,"_",year,sep=""))+
  theme_bw() +
  theme(text=element_text(family="sans"), 
        axis.text.x=element_text(size=9,family="sans",colour="black"), 
        axis.text.y=element_text(size=9,family="sans",colour="black"), 
        axis.ticks.length = unit(0.25,"lines"),plot.title = element_text(hjust = 0.5),
        axis.ticks=element_line(colour="black",unit(0.4,"line")),
        axis.title.y = element_text(size = 12,family="sans"), 
        axis.title.x = element_text(size = 12,family="sans"),            
        plot.background = element_rect(fill = "white"), 
        panel.background = element_rect(fill = "white"), 
        panel.grid.major =element_line(color = "white"), 
        panel.grid.minor = element_line(color = "white"),
        axis.line = element_line(color = "black", linewidth = 0.1),
        legend.position="none")
ggsave(p1,file=outfile_pdf,width=5.5,height=3.5)

