### Plots all the metabolites as individual graphs in a single (large) pdf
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
if (!dir.exists(figure_dir)) {
  dir.create(figure_dir)
}

source("02_lcms_analysis/metabolite_base.R")

excluded_lcds <-
  c(
    "X5 ECTO R3 QH01 D7_Worklist Cira Run1_04042022_014.lcd",
    "X5 MESO R3 L01 D4_Worklist Cira Run1_04042022_027.lcd",
    "X5 MESO R5 RCiB10 D1_Worklist Cira Run1_04042022_008.lcd",
    "X5 ECTO R4 QH01 D7_Worklist CiRA Run 2_06042022_080.lcd"  # Possible missing 2-isoprop?
  )
#Import sample df from metabolite_base and filter
sample_df <-
  filter_failing_metabolites(
    sample_df,
    threshold_ret_time = 120,
    threshold_ret_time_variance = 10,
    signal_threshold = 0.5
  ) %>%
  ungroup() %>%
  mutate(cell_line = str_trim(cell_line)) %>%
  filter(!(data_file %in% excluded_lcds))

#Group sample df
grouped_df <- sample_df %>%
  filter(differentiation_process != "Pluri") %>%
  group_by(metabolite,
           experiment_id,
           day,
           differentiation_process,
           cell_line) %>%
  summarise(finalised_normalised_peak_area = mean(finalised_normalised_peak_area)) %>%
  mutate(cell_line = factor(
    cell_line,
    levels = c("RCiB10", "L01", "CL01", "QH01", "Fresh Media")
  )) %>%
  ungroup()



#Filter grouped df and create final df for plotting
s_df <- grouped_df %>%
  filter(metabolite != "2-Isopropylmalic acid") %>%
  filter(cell_line != "Fresh Media")


#Create fresh media dataframe
f_df <-
  grouped_df %>% filter(metabolite != "2-Isopropylmalic acid") %>%
  filter(cell_line == "Fresh Media", differentiation_process != "Pluri")

#Create plost for all metabolites

pdf(file.path(figure_dir, "CiRA_metabolites_day_individual.pdf"),
    6,
    4)

for (m in unique(s_df$metabolite)) {
  p <-
    plot_metabolite(
      m,
      grouped_df = s_df,
      sample_df = sample_df ,
      fresh_media_df = f_df
    )
  print(p)
}
dev.off()

#Filter metabolites which passed the QC checks

qc_passed_metabolites <-
  read.csv(file.path("data", "detected_metabolites.csv"))

qc_s_df <-
  s_df %>% filter(metabolite %in% qc_passed_metabolites$metabolite)

#Create plots for all metabolites which passed the QC check
pdf(file.path(figure_dir, "CiRA_metabolites_day_individual_pass_only.pdf"),
    6,
    4)

for (m in unique(qc_s_df$metabolite)) {
  p <-
    plot_metabolite(
      m,
      grouped_df = qc_s_df,
      sample_df = sample_df ,
      fresh_media_df = f_df
    )
  print(p)
}
dev.off()
