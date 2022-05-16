## Plots all the metabolites as individual graphs in a single (large) pdf
library(tidyverse)
library(readxl)
library(dbplyr)
library(RPostgres)
library(keyring)
library(ggforce)

library(viridis)
library(pheatmap)
library(RColorBrewer)

data_dir <- "data"
figure_dir <- "figures"
if(!dir.exists(figure_dir)){
  dir.create(figure_dir)
}

#source("01_metabolite_analysis/metabolite_base.R")

filter_failing_metabolites <-
  function(df,
           threshold_ret_time = 10,
           threshold_ret_time_variance = 4.0,
           signal_threshold=1.0) {
    df %>% group_by(metabolite) %>%
      mutate(
        mean_metabolite_retention_time = mean(mean_retention_time, na.rm = T),
        finalised_normalised_peak_area = ifelse(
          below_blanks_threshold_flag |
            # low_detectability_flag |
            signal_noise_ratio < signal_threshold |
            abs(mean_metabolite_retention_time - mean_retention_time) > threshold_ret_time |
            (!is.na(retention_time_variance) & retention_time_variance > threshold_ret_time_variance),
          0.0,
          normalised_peak_area
        )
      )
  }

sample_df <- filter_failing_metabolites(sample_df, threshold_ret_time = 30,
                                        threshold_ret_time_variance = 10000, 
                                        signal_threshold=0.5)
grouped_df <- sample_df %>%
  filter(!(cell_line == "Fresh Media")) %>% 
  group_by(metabolite, experiment_id, day,differenciation_process,cell_line) %>% 
  summarise(finalised_normalised_peak_area = mean(finalised_normalised_peak_area))


fresh_media_df <- sample_df %>% 
  filter(cell_line == "Fresh Media") %>% select(-experiment_id)

grouped_df <- grouped_df %>% 
  filter(cell_line != "Fresh Media")
#for(e_id in unique(grouped_df$experiment_id)){



  
  print(paste("Running for", "and"))
  
  pdf(paste("Cira_metabolites_time_", e_id, "_", ".pdf"), 6, 4)
  
  #for(x in unique(grouped_df$cell_line)){
    s_df <- grouped_df %>% filter(metabolite != "2-Isopropylmalic acid")
    f_df <- fresh_media_df %>% 
      filter(cell_line == x)
    
    
    for(m in unique(s_df$metabolite)){
      s_df %>% 
        filter(metabolite == m) %>% 
        ggplot(aes(x=day, y=finalised_normalised_peak_area)) + 
        geom_line(aes(colour=cell_line, linetype=cell_line, group=interaction(cell_line))) + 
        facet_grid(.~differenciation_process, scales = "free")+
        geom_hline(data=f_df %>% 
                     filter(metabolite == m),
                   aes(colour=cell_line, 
                       linetype =cell_line,
                       yintercept=finalised_normalised_peak_area)) + 
        scale_x_continuous("Day") + 
        scale_y_continuous("Normalised peak area") + 
        scale_colour_brewer("Cell lines", type = "qual", palette=2) + 
        scale_linetype_discrete("Cell lines")+
        theme_classic() + ggtitle(m) -> p
      print(p)
    }
    dev.off()
    
















