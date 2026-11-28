rm(list=ls())
library(data.table)
library(ggplot2)
library(dplyr)
library(tidyr)
library(reshape2)
library(tidyverse)
library(ggpubr)
library(ppcor)
setwd("C:/Users/Administrator/Desktop/NCC/offset/offset_mixed/LR/summary/adjVS_HI/11_4/admixed")
df_raw=read.csv("C:/Users/Administrator/Desktop/NCC/offset/offset_mixed/LR/summary/adjVS_HI/LR_pop_dist37.csv",head=T)
df_sub <- df_raw %>%
  filter(data_type %in% c("LR_GN", "LR_AI"))

run_pcor <- function(df_sub){
  df_clean <- df_sub %>% drop_na(hybrid_index, Local, lon, altitude)
  if(nrow(df_clean) < 5){
    return(tibble(rho = NA, p.value = NA, n = nrow(df_clean)))
  }
  z_mat <- df_clean[, c("lon", "altitude", "env_dist")]
  z_mat <- as.data.frame(z_mat)
  
  p_res <- pcor.test(
    x = df_clean$hybrid_index,
    y = df_clean$Local,
    z = z_mat,
    method = "spearman"
  )
  tibble(
    rho = p_res$estimate,
    p.value = p_res$p.value,
    n = p_res$n
  )
}


pcor_result <- df_sub %>%
  group_by(years, data_type) %>%
  group_modify(~run_pcor(.x)) %>%
  ungroup()

pcor_table <- pcor_result %>%
  mutate(
    sig = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE ~ "ns"
    ),
    p_label = sprintf("%.3f %s", p.value, sig)
  ) %>%
  dplyr::select(years, data_type, rho, n, p_label, p.value)

print(pcor_table, n = Inf)

write_tsv(pcor_table, "new—cor_spearman_hybrid_Local.txt")
