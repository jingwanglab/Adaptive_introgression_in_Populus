
library(ecospat)
library(raster)
library(terra)
library(sp)
library(ade4)
library(ggplot2)
library(RColorBrewer)
library(dplyr)
library(ggnewscale)
library(tidyterra)
library(sf)


tif_files <- paste0("C:/Users/xt/Desktop/研究生阶段工作/syp/WZ/now_tif/bio", 1:19, "_cut.tif")
bioclim <- stack(tif_files)
names(bioclim) <- paste0("bio", 1:nlayers(bioclim))


selected_layers <- c("bio2", "bio4", "bio5", "bio12", "bio15")
bioclim <- bioclim[[selected_layers]]


pro <- read.table("C:/Users/xt/Desktop/研究生阶段工作/syp/sypgdm/range_now/pro_now_coord_all.txt", header = TRUE)
pda <- read.table("C:/Users/xt/Desktop/研究生阶段工作/syp/sypgdm/range_now/pda_now_coord_all.txt", header = TRUE)
mixed <- read.table("C:/Users/xt/Desktop/研究生阶段工作/syp/sypgdm/range_now/mixed_now_coord_all.txt", header = TRUE)

pro$group <- "pro"
pda$group <- "pda"
mixed$group <- "mixed"


pro_clim <- raster::extract(bioclim, pro[, c("lon", "lat")])
pda_clim <- raster::extract(bioclim, pda[, c("lon", "lat")])
mixed_clim <- raster::extract(bioclim, mixed[, c("lon", "lat")])


pro_data <- na.omit(cbind(pro, pro_clim))
pda_data <- na.omit(cbind(pda, pda_clim))
mixed_data <- na.omit(cbind(mixed, mixed_clim))


vars <- selected_layers


all_points <- rbind(pro_data, pda_data, mixed_data)
points_data <- all_points[, vars]


pca.cal <- dudi.pca(points_data, center = TRUE, scale = TRUE, scannf = FALSE, nf = 2)
scores_all <- pca.cal$li


n_pro <- nrow(pro_data)
n_pda <- nrow(pda_data)
n_mixed <- nrow(mixed_data)

scores_pro <- scores_all[1:n_pro, ]
scores_pda <- scores_all[(n_pro + 1):(n_pro + n_pda), ]
scores_mixed <- scores_all[(n_pro + n_pda + 1):(n_pro + n_pda + n_mixed), ]


glob <- unique(rbind(scores_pro, scores_pda, scores_mixed))


z1 <- ecospat.grid.clim.dyn(glob, scores_pro, scores_pro, R =200)
z2 <- ecospat.grid.clim.dyn(glob, scores_pda, scores_pda, R = 200)
z3 <- ecospat.grid.clim.dyn(glob, scores_mixed, scores_mixed, R = 200)


z1_spat <- terra::rast(raster(z1$z.uncor))
z2_spat <- terra::rast(raster(z2$z.uncor))
z3_spat <- terra::rast(raster(z3$z.uncor))


extract_density_df <- function(grid_obj, group_name) {
  r <- raster(grid_obj$z.uncor)
  df <- as.data.frame(r, xy = TRUE)
  names(df)[3] <- "layer"
  
  if (all(is.na(df$layer))) {
    df$val <- NA
  } else {
    valid <- !is.na(df$layer)
    df$val <- NA
    df$val[valid] <- df$layer[valid] / sum(df$layer[valid], na.rm = TRUE)
  }
  df$group <- group_name
  return(df)
}

z1_df <- extract_density_df(z1, "pro")
z2_df <- extract_density_df(z2, "pda")
z3_df <- extract_density_df(z3, "mixed")
density_df <- rbind(z1_df, z2_df, z3_df)

density_threshold <- 0.00001
density_df_filtered <- subset(density_df, !is.na(val) & val >= density_threshold)

eig <- pca.cal$eig
var_pc1 <- round(100 * eig[1] / sum(eig), 1)
var_pc2 <- round(100 * eig[2] / sum(eig), 1)

min_val_z1 <- min(z1_spat[z1_spat > 0], na.rm = TRUE)
min_val_z2 <- min(z2_spat[z2_spat > 0], na.rm = TRUE)
min_val_z3 <- min(z3_spat[z3_spat > 0], na.rm = TRUE)


threshold_z1 <- min_val_z1 * 1
threshold_z2 <- min_val_z2 *1
threshold_z3 <- min_val_z3 * 1

D_pda_pro <- ecospat.niche.overlap(z1, z2, cor = FALSE)
D_pda_mixed <- ecospat.niche.overlap(z2, z3, cor = FALSE)
D_pro_mixed <- ecospat.niche.overlap(z1, z3, cor = FALSE)
gg_density_plot <- ggplot() +
  theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    axis.title = element_text(size = 14),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) +

  geom_tile(data = subset(density_df_filtered, group == "pda" & val > 0),
            aes(x = x, y = y, fill = val), alpha = 0.6) +
  scale_fill_gradient(low = "#D6E6F2", high = "#1F567F", guide = "none") +
  new_scale_fill() +

  geom_tile(data = subset(density_df_filtered, group == "pro" & val > 0),
            aes(x = x, y = y, fill = val), alpha = 0.6) +
  scale_fill_gradient(low = "#F4D3D5", high = "#E03243", guide = "none") +
  new_scale_fill() +
  geom_tile(data = subset(density_df_filtered, group == "mixed" & val > 0),
            aes(x = x, y = y, fill = val), alpha = 0.6) +
  scale_fill_gradient(low = "#F4E9F4", high = "#8f5ea4", guide = "none") +
  new_scale_fill() + scale_x_continuous(limits = c(-4, 6))+
  scale_y_continuous(limits = c(-4, 6))+
  # coord_fixed(
  #   xlim = c(-2.940571, 4.920058),
  #   ylim = c(-2.777498, 3.910612),
  #   expand = FALSE
  # )+
  

  geom_spatraster_contour(data = z1_spat, breaks = c(threshold_z1), color = "#F05D65", linewidth = 1, linetype = "dashed") +
  geom_spatraster_contour(data = z2_spat, breaks = c(threshold_z2), color = "#5184B2", linewidth = 1, linetype = "dashed") +
  geom_spatraster_contour(data = z3_spat, breaks = c(threshold_z3), color = "#8f5ea4", linewidth = 1, linetype = "dashed") +
  

  labs(
    x = paste0("PC1 (", var_pc1, "%)"),
    y = paste0("PC2 (", var_pc2, "%)"),
    title = "Niche density in PCA space-present"
  ) +
  

  annotate("text", x = Inf, y = Inf, label = paste0("D (pda-pro) = ", round(D_pda_pro$D, 3)),
           hjust = 1.1, vjust = 2, size = 5, color = "#A3A3A3") +
  annotate("text", x = Inf, y = Inf, label = paste0("D (pda-mixed) = ", round(D_pda_mixed$D, 3)),
           hjust = 1.1, vjust = 3.5, size = 5, color = "#5184B2") +
  annotate("text", x = Inf, y = Inf, label = paste0("D (pro-mixed) = ", round(D_pro_mixed$D, 3)),
           hjust = 1.1, vjust = 5, size = 5, color = "#F05D65")

print(gg_density_plot)
ggsave("C:/Users/xt/Desktop/研究生阶段工作/syp/sypgdm/niche_density_present200-0.00001.pdf",plot=gg_density_plot,width = 20, height = 20, units = "cm")
