#! /data/apps/R/4.0.3/bin/Rscript --no-save --no-restore
#conda activate /usr_storage/lzq/software/conda_evns/R
#.libPaths("/w/00/u/user201/R/x86_64-pc-linux-gnu-library/4.0")
library(gradientForest)
library(data.table)
require(raster)
require(geosphere)
require(gdm)
require(foreach)
require(parallel)
require(doParallel)
require(gradientForest)
require(fields)
library(sf)
setwd("/usr_storage2/syp/DOCTOR/GF-PK")
future_dir <- commandArgs(trailingOnly = TRUE)

offset_outdir="/usr_storage2/syp/DOCTOR/GF-PK/5model/local_reverse"
all_SNPs=read.table(file = "/usr_storage2/syp/DOCTOR/GF_new/yuce7977_freq.txt",head=T)
env=read.table("/usr_storage2/syp/DOCTOR/GF_new/pda82_now.txt",head=T)
envGF=env[, c("bio2","bio3","bio4","bio6","bio7","bio9","bio11","bio12","bio13","bio14","bio15","bio16","bio17","bio18","bio19")]
predNames=c("bio2","bio3","bio4","bio6","bio7","bio9","bio11","bio12","bio13","bio14","bio15","bio16","bio17","bio18","bio19")
sites=env[, c("lon", "lat")]
Grid=fread("/usr_storage2/syp/DOCTOR/GF_new/now20w_19bios.txt",header=T)
greengrid=Grid[,c("lon","lat","bio2","bio3","bio4","bio6","bio7","bio9","bio11","bio12","bio13","bio14","bio15","bio16","bio17","bio18","bio19")]
grid=Grid[, c("lon", "lat")]

pops=env[,1:3]

preds <- colnames(envGF)
specs <- colnames(all_SNPs)
nSites <- dim(envGF)[1]
nSpecs <- dim(all_SNPs)[2]
maxLevel <- log2(0.368*nrow(envGF)/2)
gfMod <- gradientForest(cbind(envGF, all_SNPs), predictor.vars=colnames(envGF),           response.vars=colnames(all_SNPs), ntree=500, compact=T, nbin =1001,maxLevel=maxLevel, trace=T, corr.threshold=0.5)
#save(gfMod,file="gfMod.data")
#load("gfMod.data")
##############   lOCAL OFFSET #####################
##### present gf #####
all_tgrid=cbind(greengrid[,c("lon","lat")], predict(gfMod,greengrid[,c("bio2","bio3","bio4","bio6","bio7","bio9","bio11","bio12","bio13","bio14","bio15","bio16","bio17","bio18","bio19")]))

#########  reverse offset ##########

#shp=shapefile("/usr_storage/syp/LZQ/env_data/shp/New_Shapefile.shp")
##### present gf #####
future_env_file=list.files(path=future_dir,full.names = F,pattern = "txt")

for (j in 1:length(future_env_file)){
#    cl <- (2) #### num of cores  
#    registerDoParallel(cl)
    a=unlist(strsplit(future_env_file[j],split="_20w.txt")) 
    outfile_offset=paste(offset_outdir,"/",a[1],"-Pda_reverse_offset.csv",sep="")
    fut_cli=fread(paste(future_dir,future_env_file[j],sep="/"), header=T)
    futClimDatGF <- data.frame(fut_cli[,c("lon","lat")],predict(gfMod,fut_cli[,c("bio2","bio3","bio4","bio6","bio7","bio9","bio11","bio12","bio13","bio14","bio15","bio16","bio17","bio18","bio19")]))
    reverseOffsetGF <- foreach(i = 1:nrow(futClimDatGF), .packages=c("fields","gdm","geosphere")) %dopar%{
       #get the focal population in future climate
       onePopGF <- futClimDatGF[i,]
       #make prediction between focal population and current climate
       combinedDatGF <- data.frame((all_tgrid[,c("lon","lat")]))
       combinedDatGF["gfOffset"] <- c(rdist(onePopGF[,c("bio2","bio3","bio4","bio6","bio7","bio9","bio11","bio12","bio13","bio14","bio15","bio16","bio17","bio18","bio19")], all_tgrid[,c("bio2","bio3","bio4","bio6","bio7","bio9","bio11","bio12","bio13","bio14","bio15","bio16","bio17","bio18","bio19")]))
       ##Get metrics for the focal population
       #coordinate of focal population
       coordGF <- onePopGF[,c("lon","lat")]
       #choose the pixels with the minimum offset
       minCoordsGF <- combinedDatGF[which(combinedDatGF$gfOffset == min(combinedDatGF$gfOffset)),]
       #calculate the distance to the sites with minimum fst, and selct the one with the shortest distance
       minCoordsGF["dists"] <- distGeo(p1=coordGF, p2=minCoordsGF[,1:2])
       minCoordsGF <- minCoordsGF[which(minCoordsGF$dists == min(minCoordsGF$dists)),]
       #if multiple sites have the same fst, and same distance, one is randomly chosen
       minCoordsGF <- minCoordsGF[sample(1:nrow(minCoordsGF),1),]
       #get local offset
       offsetGF <- combinedDatGF[which(combinedDatGF$lon == coordGF$lon & combinedDatGF$lat == coordGF$lat),"gfOffset"]
       #get the minimum predicted offset - reverse offset in this case
       minValGF <- minCoordsGF$gfOffset
       #get distance and coordinates of site that minimizes fst
       toGoGF <- minCoordsGF$dists
       minPtGF <- minCoordsGF[,c("lon","lat")]
       #get bearing to the site that minimizes fst
       bearGF <- bearing(coordGF, minPtGF)
       #write out
       outGF <- c(x1=coordGF[[1]], y1=coordGF[[2]],local=offsetGF, reverseOffset=minValGF, predDist=toGoGF, bearing=bearGF, x2=minPtGF[[1]],y2=minPtGF[[2]])
       }
#    stopCluster(cl)
    reverseOffsetGF <- do.call(rbind, reverseOffsetGF)
    write.csv(reverseOffsetGF,outfile_offset, row.names=FALSE)
}    

#in this resultant dataframe the columns are:
#x1/y1: focal coordinates
#local: local offset
#reverseOffset: reverse offset
#predDist: distance to site of reverse offset
#bearing: bearing to site of reverse offset
#x2/y2: coordinate of site of reverse offset

