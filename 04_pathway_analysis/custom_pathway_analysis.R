## Script to produce customised figures for the pathway analysis options

library(tidyverse)
library(readxl)
library(dbplyr)
library(RPostgres)
library(keyring)
library(ggforce)
library(ggrepel)
library(ggpubr)
library(viridis)
library(pheatmap)
library(RColorBrewer)
library(umap)
library(lme4)
library(kableExtra)
library(factoextra)
library(FactoMineR)

# source("../src/kegg.R")
source(file.path(here::here(), "02_lcms_analysis/metabolite_base.R"))

qc_passed_metabolites <-
  read.csv(file.path(here::here(), "data", "detected_metabolites.csv"))


# These are samples which failed the QC checks
excluded_lcds <-
  c(
    "X5 ECTO R3 QH01 D7_Worklist Cira Run1_04042022_014.lcd",
    "X5 MESO R3 L01 D4_Worklist Cira Run1_04042022_027.lcd",
    "X5 MESO R5 RCiB10 D1_Worklist Cira Run1_04042022_008.lcd",
    "X5 ECTO R4 QH01 D7_Worklist CiRA Run 2_06042022_080.lcd",
    "X5 MESO R3 QH01 D3_Worklist CiRA Run 7_13042022_079.lcd"# Possible missing 2-isoprop?
  )

sample_df <- sample_df %>%
  filter_failing_metabolites(threshold_ret_time = 120,
                             signal_threshold = 0.5) %>%
  group_by(metabolite) %>%
  filter(!(data_file %in% excluded_lcds)) %>% 
  mutate(scaled_peak_area = scale(finalised_normalised_peak_area)) %>%
  filter(metabolite %in% qc_passed_metabolites$metabolite) %>%
  mutate(run = rep) %>%
  select(-rep)
  


pathways_df <- read_excel(file.path(here::here(), "data", "metabolite_pathways.xlsx"))
combined_pathway_df <- sample_df %>% left_join(pathways_df) %>% 
  filter(cell_line != "Fresh Media", differentiation_process != "Pluri")
fresh_media_df <- sample_df %>% left_join(pathways_df) %>% 
  filter(cell_line== "Fresh Media", differentiation_process != "Pluri")
plot_pathways_heatmap <- function(df, p_way) {
  p_way <- p_way$pathway
  n_metabolites <-
    pathways_df %>% filter(pathway == p_way) %>% distinct(metabolite) %>% pull() %>%
    length()
  if (n_metabolites > 0) {
    df %>%
      ggplot() +
      geom_tile(aes(x = day, y = metabolite, fill = scaled_peak_area)) +
      scale_fill_viridis("Scaled peak area", option = "inferno") +
      facet_grid(cell_line ~ differentiation_process, scale = "free_x") +
      theme_classic() +
      scale_x_continuous("Day") +
      scale_y_discrete("Metabolite") +
      theme(panel.border = element_rect(fill = NA)) +
      ggtitle(p_way) -> p
    pdf(file = file.path(figure_dir, paste0("heatmap_", p_way, ".pdf")), 6, 8)
    print(p)
    dev.off()
  }
}

combined_pathway_df %>% group_by(pathway) %>% 
  group_walk(.f = plot_pathways_heatmap)


plot_pathways_line <- function(df, p_way) {
  p_way <- p_way$pathway
  n_metabolites <-
    pathways_df %>% filter(pathway == p_way) %>% distinct(metabolite) %>% pull() %>%
    length()
  if (n_metabolites > 0) {
    colours <- colorRampPalette(brewer.pal(8, "Set2"))(n_metabolites)
    df %>%
      ggplot(aes(x = day, y = scaled_peak_area, colour=metabolite, group=metabolite)) +
      # geom_line(aes(x = day, y = scaled_peak_area, colour=metabolite)) +
      # stat_summary(geom="ribbon", fun.data=mean_cl_normal, width=0.1, conf.int=0.95)+
      stat_summary(geom="line", fun=mean)+
      # stat_summary(geom="point", fun.y=mean, color="red")
      scale_colour_manual("Metabolite", values=colours) +
      facet_grid(cell_line ~ differentiation_process, scale = "free_x") +
      theme_classic() +
      scale_x_continuous("Day") +
      scale_y_continuous("Scaled peak area") +
      theme(panel.border = element_rect(fill = NA)) +
      ggtitle(p_way) -> p
    pdf(file = file.path(figure_dir, paste0("combined_metabolites_", p_way, ".pdf")), 8, 6)
    print(p)
    dev.off()
  }
}
combined_pathway_df %>% group_by(pathway) %>% 
  group_walk(.f = plot_pathways_line)


plot_pathways_line_by_metabolite <- function(df, p_way){
  p_way <- p_way$pathway
  n_metabolites <-
    pathways_df %>% filter(pathway == p_way) %>% distinct(metabolite) %>% pull() %>%
    length()
  if (n_metabolites > 0) {
    df %>%
      ggplot(aes(x = day, y = scaled_peak_area, colour=cell_line, linetype=cell_line, group=cell_line)) +
      # geom_line(aes(x = day, y = scaled_peak_area, colour=metabolite)) +
      # stat_summary(geom="ribbon", fun.data=mean_cl_normal, width=0.1, conf.int=0.95)+
      stat_summary(geom="line", fun=mean)+
      # stat_summary(geom="point", fun.y=mean, color="red")
      geom_hline(data=fresh_media_df %>% filter(metabolite %in% df$metabolite), 
                 aes(colour="Fresh Media", linetype="Fresh Media", yintercept=scaled_peak_area)) +
      scale_colour_brewer("",type="qual", palette=2) +
      facet_grid(metabolite ~ differentiation_process, scale = "free_x") +
      theme_classic() +
      scale_x_continuous("Day") +
      scale_y_continuous("Scaled peak area") +
      scale_linetype("") + 
      theme(panel.border = element_rect(fill = NA)) +
      ggtitle(p_way) -> p
    pdf(file = file.path(figure_dir, paste0("combined_metabolites_split_", p_way, ".pdf")), 6, 1+0.8*n_metabolites)
    print(p)
    dev.off()
  }
}

combined_pathway_df %>% group_by(pathway) %>% 
  group_walk(.f = plot_pathways_line_by_metabolite)
