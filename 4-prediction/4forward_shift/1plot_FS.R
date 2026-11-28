rm(list=ls())

library(dplyr)
library(tidyr)
library(raster)
library(data.table)
library(ggplot2)
library(sf)
library(terra)
library(ggpubr)

setwd("C:/Users/Administrator/Desktop/NCC必胜/forward_point")
forward_dir="D:/pda_paper/Fig5/5model/GF3/forward/offset"

xmin_plot = 78.9
xmax_plot = 136.3
ymin_plot = 23.5
ymax_plot = 57.4

crop_bbox <- st_bbox(c(xmin = 60, xmax = 150, ymin = 15, ymax = 70), crs = 4326)
crop_sf <- st_as_sfc(crop_bbox)

country_shp=sf::st_read("D:/world_china/world_China_line.shp",crs = 4326) %>% st_intersection(crop_sf)
world_land_sf <- st_read("D:/world_china/ne_10m_land/ne_10m_land.shp") %>% st_intersection(crop_sf)

ssp_list=c("ssp245_2080","ssp585_2080","ssp245_2100","ssp585_2100")
species_list=c("pda","mixed","pro")
color_map <- c(
  pda = "#70a5d9",
  mixed = "#8f5ea4",
  pro = "#D55276"
)

pop_point=read.csv("D:/pda_paper/Fig1/Q2pop.csv",head=T)
pop_point_pda=subset(pop_point,pop_point$species2=="pda")
pop_point_mixed=subset(pop_point,pop_point$species2=="mixed")
pop_point_pro=subset(pop_point,pop_point$species2=="pro")

r_mixed <- rast("D:/pda_paper/Fig5/GDM/biomod2/ensemble/tiff_now/mixed_now.tif")
r_pda <- rast("D:/pda_paper/Fig5/GDM/biomod2/ensemble/tiff_now/pda_now.tif")
r_pro <- rast("D:/pda_paper/Fig5/GDM/biomod2/ensemble/tiff_now/pro_now.tif")

######### species points 
now_mixed=read.table("C:/Users/Administrator/Desktop/NCC必胜/forward_point/coord_mixed.txt",head=T)
now_pda=read.table("C:/Users/Administrator/Desktop/NCC必胜/forward_point/coord_pda.txt",head=T)
now_pro=read.table("C:/Users/Administrator/Desktop/NCC必胜/forward_point/coord_pro.txt",head=T)
setDT(now_mixed)
setDT(now_pda)
setDT(now_pro)

now_pda[, c("x1","y1") := lapply(.SD, function(v) round(v,4)), .SDcols = c("x1","y1")]
pda <- unique(now_pda, by = c("x1","y1"))
pda[, coord_key := sprintf("%.4f_%.4f", x1, y1)]

now_mixed[, c("x1","y1") := lapply(.SD, function(v) round(v,4)), .SDcols = c("x1","y1")]
mixed <- unique(now_mixed, by = c("x1","y1"))
mixed[, coord_key := sprintf("%.4f_%.4f", x1, y1)]

now_pro[, c("x1","y1") := lapply(.SD, function(v) round(v,4)), .SDcols = c("x1","y1")]
pro <- unique(now_pro, by = c("x1","y1"))
pro[, coord_key := sprintf("%.4f_%.4f", x1, y1)]

plot_map=list()

for (SSP in ssp_list) {
  infile_BCC=paste0(forward_dir,"/BCC-CSM2-MR/BCC-CSM2-MR_",SSP,"_20K-Pda_forward_offset_unlimited.csv")
  infile_CMCC=paste0(forward_dir,"/CMCC-ESM2/CMCC-ESM2_",SSP,"_20K-Pda_forward_offset_unlimited.csv")
  infile_MPI=paste0(forward_dir,"/MPI-ESM1-2-HR/MPI-ESM1-2-HR_",SSP,"_20K-Pda_forward_offset_unlimited.csv")
  
  future_BCC=read.csv(infile_BCC,head=T)
  future_CMCC=read.csv(infile_CMCC,head=T)
  future_MPI=read.csv(infile_MPI,head=T)
  setDT(future_BCC)
  setDT(future_CMCC)
  setDT(future_MPI)
  
  future_BCC[, c("x1","y1") := lapply(.SD, function(v) round(v,4)), .SDcols = c("x1","y1")]
  future_CMCC[, c("x1","y1") := lapply(.SD, function(v) round(v,4)), .SDcols = c("x1","y1")]
  future_MPI[, c("x1","y1") := lapply(.SD, function(v) round(v,4)), .SDcols = c("x1","y1")]
  
  future_BCC[, coord_key := sprintf("%.4f_%.4f", x1, y1)]
  future_CMCC[, coord_key := sprintf("%.4f_%.4f", x1, y1)]
  future_MPI[, coord_key := sprintf("%.4f_%.4f", x1, y1)]
  
  for (Species in species_list) {
    sp_dt <- get(Species)
    sp_key <- sp_dt$coord_key
    
    filter_BCC=subset(future_BCC,future_BCC$coord_key %in% sp_key)
    filter_CMCC=subset(future_CMCC,future_CMCC$coord_key %in% sp_key)
    filter_MPI=subset(future_MPI,future_MPI$coord_key %in% sp_key)
    
    dt_BCC_pts  <- filter_BCC[!is.na(x2), .(x2,y2)]
    dt_CMCC_pts <- filter_CMCC[!is.na(x2), .(x2,y2)]
    dt_MPI_pts  <- filter_MPI[!is.na(x2), .(x2,y2)]
    
    study_ext <- ext(60, 150, 15, 70)
    r_template <- rast(study_ext, resolution = 0.04166667, crs = "EPSG:4326")
    
    v_bcc  <- vect(dt_BCC_pts,  geom = c("x2","y2"), crs="EPSG:4326")
    v_cmcc <- vect(dt_CMCC_pts, geom = c("x2","y2"), crs="EPSG:4326")
    v_mpi  <- vect(dt_MPI_pts,  geom = c("x2","y2"), crs="EPSG:4326")
    
    r_bcc  <- rasterize(v_bcc,  r_template, field = 1, background = 0)
    r_cmcc <- rasterize(v_cmcc, r_template, field = 1, background = 0)
    r_mpi  <- rasterize(v_mpi,  r_template, field = 1, background = 0)
    
    r_sum <- r_bcc + r_cmcc + r_mpi
    r_ensemble <- ifel(r_sum >= 2, 1, NA)
    
    sp_color <- color_map[Species]
    outindex=paste0(Species,":",SSP)
    
    r_now <- get(paste0("r_", Species))
    
    df_now_local <- as.data.frame(crop(r_now,ext(xmin_plot,xmax_plot,ymin_plot,ymax_plot)),xy=TRUE,na.rm=TRUE)
    df_now_local <- df_now_local[df_now_local[[3]]==1,]
    
    df_ens_local <- as.data.frame(crop(r_ensemble,ext(xmin_plot,xmax_plot,ymin_plot,ymax_plot)),xy=TRUE,na.rm=TRUE)
    
    plot_map[[outindex]] <- ggplot()+
      geom_sf(fill="#F1F1F1",data=world_land_sf,linewidth=0.08)+
      geom_raster(data = df_now_local, aes(x=x,y=y),fill="#C5C3C5",alpha=0.7)+
      geom_sf(fill="transparent",data=country_shp,linewidth=0.08)+
      geom_point(data = df_ens_local, aes(x=x,y=y), color=sp_color, size=0.4, alpha=1)+
      geom_point(data=get(paste("pop_point",Species,sep="_")),aes(x=lon,y=lat),shape=16,size=2.2,alpha=0.5)+
      labs(x=NULL,y=NULL)+
      coord_sf(crs=4326, xlim = c(xmin_plot, xmax_plot), ylim = c(ymin_plot, ymax_plot))+
      theme_bw()+
      theme(text=element_text(family="sans"),
            axis.text.x=element_text(angle=0,size=10,colour = "black"),
            axis.text.y=element_text(size=10,colour = "black"),
            plot.title = element_blank(),
            axis.title.y = element_blank(),
            plot.subtitle = element_blank(),
            legend.position = "none",
            axis.title.x = element_blank(),
            panel.background=element_rect(fill="white"),
            panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
            plot.background = element_rect(fill = "white"),
            panel.grid.minor = element_blank(),
            panel.grid.major = element_blank(),
            plot.margin=unit(c(1,1,1,1),"mm"))
  }
}

p_all=ggarrange(plot_map[["pda:ssp245_2080"]],plot_map[["pda:ssp585_2080"]],plot_map[["pda:ssp245_2100"]],plot_map[["pda:ssp585_2100"]],
                plot_map[["mixed:ssp245_2080"]],plot_map[["mixed:ssp585_2080"]],plot_map[["mixed:ssp245_2100"]],plot_map[["mixed:ssp585_2100"]],
                plot_map[["pro:ssp245_2080"]],plot_map[["pro:ssp585_2080"]],plot_map[["pro:ssp245_2100"]],plot_map[["pro:ssp585_2100"]],
                nrow=3,ncol=4,
                labels = c("pda:ssp245_2080","pda:ssp585_2080","pda:ssp245_2100","pda:ssp585_2100",
                           "mixed:ssp245_2080","mixed:ssp585_2080","mixed:ssp245_2100","mixed:ssp585_2100",
                           "pro:ssp245_2080","pro:ssp585_2080","pro:ssp245_2100","pro:ssp585_2100"),
                font.label = list(size=9,face="bold"),
                common.legend = FALSE)

p_all <- annotate_figure(p_all,
                         bottom = text_grob("Longitude", size=12),
                         left = text_grob("Latitude", size=12, rot=90))

ggsave(p_all,file="forward_point_slim.pdf",width=20,height = 13)
ggsave(p_all,file="forward_point_slim.png",width=20,height = 13,dpi=400)