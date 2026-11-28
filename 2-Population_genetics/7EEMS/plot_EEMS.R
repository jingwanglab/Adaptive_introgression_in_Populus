.libPaths("I:/R/R_library")
rm(list=ls())
library(rworldmap)
library(rworldxtra)
library(rEEMSplots)
library(ggplot2)
library(RColorBrewer)
library(rgdal)
library(maps)
library(mapdata)
library(raster)
library(rnaturalearth)
library(sf)
library(terra)
library(maptools)
my_mcmcpath1 <- file.path("C:/Users/SYP/Desktop/pro_pda414/EEMS/600/600-101","mcmcpath")
my_mcmcpath2 <- file.path("C:/Users/SYP/Desktop/pro_pda414/EEMS/600/600-102","mcmcpath")
my_mcmcpath3 <- file.path("C:/Users/SYP/Desktop/pro_pda414/EEMS/600/600-103","mcmcpath")
my_mcmcpath4 <- file.path("C:/Users/SYP/Desktop/pro_pda414/EEMS/600/600-104","mcmcpath")
my_mcmcpath5 <- file.path("C:/Users/SYP/Desktop/pro_pda414/EEMS/600/600-105","mcmcpath")
my_mcmcpath6 <- file.path("C:/Users/SYP/Desktop/pro_pda414/EEMS/600/600-106","mcmcpath")
my_mcmcpath7 <- file.path("C:/Users/SYP/Desktop/pro_pda414/EEMS/600/600-107","mcmcpath")
my_mcmcpath8 <- file.path("C:/Users/SYP/Desktop/pro_pda414/EEMS/600/600-108","mcmcpath")
my_mcmcpath9 <- file.path("C:/Users/SYP/Desktop/pro_pda414/EEMS/600/600-109","mcmcpath")
my_mcmcpath10 <- file.path("C:/Users/SYP/Desktop/pro_pda414/EEMS/600/600-110","mcmcpath")
my_mcmcpath <- c(my_mcmcpath1,my_mcmcpath2,my_mcmcpath3,my_mcmcpath4,my_mcmcpath5,my_mcmcpath6,my_mcmcpath7,my_mcmcpath8,my_mcmcpath9,my_mcmcpath10)
name_figures <- file.path(path.expand("C:/Users/SYP/Desktop/pro_pda414/EEMS/600/600_ave"),"pda600")
projection_none <- "+proj=longlat +datum=WGS84"
projection_mercator <- "+proj=merc +datum=WGS84"
#map_world <- getMap()
#map_asia <- map_world[which(map_world@data$continent == "Asia"), ]
#map_asia <- spTransform(map_asia, CRSobj = CRS(projection_mercator))
map_world <- sf::st_read("C:/Users/SYP/Desktop/pro_pda414/EEMS/simple/simple_syp.shp",crs = 4326)
#map_world <- st_transform(map_world, "+init=epsg:4508")

coords <- matrix(c(127.9166667,43.96666667,
                   111.9266667,38.25,
                   128.4,37.1,
                   127.8666667,50.4,
                   127.1,52.2,
                   103.63,32.53,
                   100.35,28.35,
                   127.3166667,43.25,
                   103.2833333,25.46666667,
                   124.8166667,44.78333333,
                   110.2974333,31.471,
                   111.8500556,33.94915,
                   110.9376,35.92536667,
                   112.0744,38.85555,
                   111.2848333,38.21626667,
                   111.2645667,37.20483333,
                   113.4846667,38.95088333,
                   113.8048639,39.57789722,
                   114.7267778,39.22044444,
                   117.4806667,40.58663889,
                   119.1591944,40.9085,
                   119.9179167,41.17952778,
                   121.5665,41.43786111,
                   123.15125,40.99263889,
                   124.38425,40.62366667,
                   126.5994722,41.94136111,
                   127.5297778,41.47919444,
                   128.1434167,41.57469444,
                   126.8848333,42.62916667,
                   128.9276111,42.48758333,
                   129.0338889,43.90666667,
                   129.7575,46.71594444,
                   127.1319444,45.38769444,
                   126.7770833,48.75094444,
                   127.6398333,49.46366667,
                   127.4135,50.16175,
                   126.5409722,49.518,
                   124.1177778,50.43052778,
                   118.1725556,42.10461111,
                   111.7,40.93136111,
                   105.9248056,38.74583333,
                   92.93527778,29.03555556,
                   92.58152778,28.59327778,
                   97.47755556,28.68761111,
                   100.3666667,27.41666667,
                   102.3541667,27.69965,
                   101.2521667,27.96751667,
                   104.1082,26.73855,
                   102.8304167,27.15027778,
                   101.75279,27.56695,
                   96.6905,29.83564,
                   98.31017,29.56415,
                   98.84905,29.72997,
                   100.7648611,28.76525,
                   99.81702,28.98162,
                   99.0575,27.65932,
                   102.0293,31.99135,
                   102.1624694,31.21655556,
                   102.7278889,30.7982,
                   101.5003806,29.71361944,
                   102.91,34.176,
                   107.324,34.276,
                   103.65,25.14,
                   99.378,29.258,
                   98.557,31.767,
                   124.4666667,44.13333333,
                   131.25,47.06666667,
                   103.8333333,35.63333333,
                   102.2791472,28.80625556,
                   101.2531028,25.84286111,
                   100.2423333,25.55144722,
                   99.34420833,27.13961111,
                   95.96082778,29.76238889,
                   98.88611111,28.466775,
                   97.55,29.43905278,
                   93.93111111,29.17615,
                   93.01297222,30.00454722,
                   94.89555556,29.507925,
                   97.22922222,31.205525,
                   101.2234167,30.89185556,
                   101.9578889,30.01171389,
                   107.088221,32.755226),ncol=2,byrow=TRUE)
eems.plots(mcmcpath = my_mcmcpath,
           plotpath = paste0(name_figures, "-shapefile-projected"),
           longlat = FALSE,
           plot.height = 8,
           plot.width = 8,
           res = 600,
           out.png = FALSE,
           projection.in = projection_none,
           projection.out = projection_none,
           #           projection.out = projection_mercator,
           add.map = FALSE,lwd.grid = 0.25,
           add.grid = FALSE,add.demes = TRUE,pch.demes=20,min.cex.demes = 1,max.cex.demes = 1,col.demes = "purple",
           add.outline = TRUE,lwd.outline = 3,col.grid = "#E6E6E6",
           col.outline = "grey",
           col.map = "black",
           lwd.map = 0.5,
           m.plot.xy = { plot(map_world, col = NA, add = TRUE);},
           #text(coords_merc, col = "purple", pch = labels, font = 4);},
           q.plot.xy = { plot(map_world, col = NA, add = TRUE);},
           # text(coords_merc, col = "purple", pch = labels, font = 4);},
           eems.colors = brewer.pal(11, "RdBu"))