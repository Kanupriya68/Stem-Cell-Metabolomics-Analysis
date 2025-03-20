### Plots all the metabolites as individual graphs in a single (large) pdf
library(tidyverse)
library(readxl)
library(dbplyr)
library(RPostgres)
library(keyring)
library(ggforce)
library(here)
library(viridis)
library(pheatmap)
library(RColorBrewer)
library(umap)
library(limma)

source("/02_lcms_analysis/metabolite_base.R")

excluded_lcds <-
  c(
    "X5 ECTO R3 QH01 D7_Worklist Cira Run1_04042022_014.lcd",
    "X5 MESO R3 L01 D4_Worklist Cira Run1_04042022_027.lcd",
    "X5 MESO R5 RCiB10 D1_Worklist Cira Run1_04042022_008.lcd",
    "X5 ECTO R4 QH01 D7_Worklist CiRA Run 2_06042022_080.lcd",
    "X5 MESO R3 QH01 D3_Worklist CiRA Run 7_13042022_079.lcd"# Possible missing 2-isoprop?
  )
#Import sample df from metabolite_base and filter
sample_df <-
  sample_df %>% 
  filter(!(data_file %in% excluded_lcds)) %>% 
  filter_failing_metabolites(
    threshold_ret_time = 120,
    threshold_ret_time_variance = 10,
    signal_threshold = 0.5
  ) %>%
  ungroup() %>%
  mutate(cell_line = str_trim(cell_line))


# Step 1: Compute grouped data
grouped_df <- sample_df %>%
  filter(differentiation_process != "Pluri") %>%
  group_by(metabolite, experiment_id, day, differentiation_process, cell_line) %>%
  summarise(finalised_normalised_peak_area = mean(finalised_normalised_peak_area), .groups = "drop") %>%
  mutate(cell_line = factor(
    cell_line,
    levels = c("RCiB10", "L01", "CL01", "QH01", "Fresh Media")
  ))

# Step 2: Scale only Day 1 data within each lineage (differentiation process & cell_line)
day1_scaled <- grouped_df %>%
  filter(day == 1) %>%
  group_by(metabolite, differentiation_process, cell_line) %>%  # Scale within lineage
  mutate(scaled_peak_area = scale(finalised_normalised_peak_area)) %>%
  ungroup()

# Step 3: Merge scaled Day 1 data back into the full dataset
grouped_df <- grouped_df %>%
  left_join(day1_scaled %>% select(metabolite, experiment_id, differentiation_process, cell_line, scaled_peak_area),
            by = c("metabolite", "experiment_id", "differentiation_process", "cell_line")) %>%
  mutate(finalised_normalised_peak_area = ifelse(day == 1, scaled_peak_area, finalised_normalised_peak_area)) %>%
  select(-scaled_peak_area)  # Remove temporary column





#Filter grouped df and create final df for plotting
s_df <- grouped_df %>%
  filter(!metabolite == "2-Isopropylmalic acid") %>%
  filter(!cell_line == "Fresh Media")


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

#Create matrix for Heatmap

clustering_mat <- sample_df %>%
  select(
    sample_name,
    metabolite,
    finalised_normalised_peak_area,
    differentiation_process,
    cell_line
  ) %>%
  distinct() %>%
  group_by(metabolite) %>%
  mutate(finalised_normalised_peak_area = replace_na(scale(finalised_normalised_peak_area), 0)) %>%
  pivot_wider(
    id_cols = sample_name,
    names_from = metabolite,
    values_from = finalised_normalised_peak_area,
    values_fn = mean,
    values_fill = 0
  ) %>%
  column_to_rownames(var = "sample_name") %>%
  as.matrix() %>% t()


#Create annotation dataframe
ann_df <-
  sample_df %>% distinct(sample_name, cell_line, differentiation_process, day) %>%
  mutate(
    differentiation_process = str_replace(differentiation_process, "Fresh Media", "FRESH"),
    cell_line = str_replace(cell_line, "Fresh Media", "FRESH"),
    day = replace_na(day, 0)
  ) %>%
  rename(`Differentiation Process` = differentiation_process, `Cell line` =
           cell_line) %>%
  column_to_rownames("sample_name")



#Create QC filtered heatmap

QC_clustering_mat <- qc_s_df %>%
  select(metabolite,
         differentiation_process,
         cell_line,
         finalised_normalised_peak_area) %>%
  mutate(sample_name = paste(differentiation_process, cell_line, sep = "-")) %>%
  distinct() %>%
  group_by(metabolite) %>%
  mutate(finalised_normalised_peak_area = replace_na(scale(finalised_normalised_peak_area), 0)) %>%
  pivot_wider(
    id_cols = sample_name,
    names_from = metabolite,
    values_from = finalised_normalised_peak_area,
    values_fn = mean,
    values_fill = 0
  ) %>%
  column_to_rownames(var = "sample_name") %>%
  as.matrix() %>% t()


set.seed(123)



anno_colors <- list("Differentiation Process"=c("Ecto"="#0FA7A9","Endo"="#7570B3","Meso"="#D95F02"),
                    "Cell line"=c("CL01"="#000000","L01"="#db0b85","QH01"="#0FA916","RCiB10"="#ffcd37"))
pdf(file.path(figure_dir, "CiRA_metabolites_heatmap.pdf"),
    15,
    8)

pheatmap(
  clustering_mat,
  main = "Hierarchical clustering of metabolites across all samples",
  ylab = "Metabolite",
  trace = "none",
  tracecol = "black",
  annotation_col = ann_df,
  annotation_colors = ann_colors,
  annotation_names_col = FALSE,
  border_color = "grey60",
  cluster_cols = TRUE,
  cellwidth = 6,
  cellheight = 9,
  fontsize_row = 8,
  fontsize_number = 1,
  show_colnames = FALSE
)




pheatmap(
  replace_na(QC_clustering_mat, 0),
  main = "Hierarchical clustering of metabolites across QC passed samples",
  ylab = "Metabolite",
  trace = "none",
  tracecol = "black",
  annotation_col = ann_df,
  annotation_colors = ann_colors,
  annotation_names_col = FALSE,
  border_color = "grey60",
  cluster_cols = TRUE,
  cellwidth = 6,
  cellheight = 9,
  fontsize_row = 8,
  fontsize_number = 1,
  show_colnames = FALSE
)

dev.off()

#UMAP by differentiation process
matrix_df <- sample_df %>%
  select(
    sample_name,
    finalised_normalised_peak_area,
    metabolite,
    differentiation_process,
    cell_line,
    day
  ) %>%
  group_by(metabolite) %>%
  mutate(finalised_normalised_peak_area = replace_na(scale(finalised_normalised_peak_area), 0)) %>%
  pivot_wider(
    id_cols = sample_name,
    names_from = metabolite,
    values_from = finalised_normalised_peak_area,
    values_fn = mean,
    values_fill = 0
  ) %>%
  ungroup() %>%
  column_to_rownames(var = "sample_name") %>%
  as.matrix()



u <- umap(matrix_df)

u_layout <-
  u$layout %>% data.frame() %>% rownames_to_column("sample_name")
names(u_layout) <- c("sample_name", "UMAP1", "UMAP2")

pdf(file.path(figure_dir, "CiRA_metabolites_UMAP.pdf"), 8, 8)
u_layout %>% left_join(sample_df) %>%
  mutate(day = ifelse(is.na(day), 0, day)) %>%
  ggplot(aes(
    x = UMAP1,
    y = UMAP2,
    colour = day,
    shape = cell_line
  ))  +
  geom_point() +
  theme_classic() +
  #scale_colour_brewer("day", type="", palette=2)+
  scale_color_viridis_c("day") +
  scale_shape("Cell line") +
  labs(x = "UMAP1",
       y = "UMAP2",
       subtitle = "UMAP plot") +
  facet_wrap( ~ differentiation_process, ncol = 2) +
  theme(panel.border = element_rect(colour = "black", fill = NA),
        aspect.ratio = 1.0)

dev.off()


#UMAP by day (finalised normalised geometric mean)
pdf(file.path(figure_dir, "CiRA_metabolites_UMAP_cell_line.pdf"),
    8,
    8)
u_layout %>% left_join(sample_df) %>%
  mutate(day = ifelse(is.na(day), 0, day)) %>%
  ggplot(aes(
    x = UMAP1,
    y = UMAP2,
    colour = day,
    shape = cell_line
  ))  +
  geom_point() +
  theme_classic() +
  #scale_colour_brewer("Cell line", type="qual", palette=2)+
  scale_shape("Cell line") +
  scale_color_viridis_c("day") +
  facet_grid(cell_line ~ differentiation_process) +
  labs(x = "UMAP1",
       y = "UMAP2") +
  theme(panel.border = element_rect(colour = "black", fill = NA),
        aspect.ratio = 1.0)
dev.off()


#Correlation matrix
lcms_cor <- sample_df %>%
  mutate(across(where(is.character), ~ as.factor(.x))) %>%
  select(
    peak_area,
    normalised_peak_area ,
    finalised_normalised_peak_area,
    peak_height,
    peak_area
  ) %>%
  drop_na() %>%
  slice_sample(prop = .1) %>%
  cor(use = "pairwise.complete.obs", method = "kendall")

ggcorrplot::ggcorrplot(
  lcms_cor,
  ggtheme = "theme_classic2",
  hc.order = TRUE,
  lab = TRUE,
  type = "lower",
  show.diag = TRUE
)
