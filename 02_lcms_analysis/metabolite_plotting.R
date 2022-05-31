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
if(!dir.exists(figure_dir)){
  dir.create(figure_dir)
}

#source("01_metabolite_analysis/metabolite_base.R")


#Import sample df from metabolite_base and filter 
sample_df <- filter_failing_metabolites(sample_df, threshold_ret_time = 30,
                                        threshold_ret_time_variance = 10000, 
                                        signal_threshold=0.5)

#Group sample df
grouped_df <- sample_df %>%
  group_by(metabolite, experiment_id, day, differenciation_process, cell_line)%>% 
  summarise(finalised_normalised_peak_area = mean(finalised_normalised_peak_area)) 


grouped_df <- grouped_df %>% summarise(finalised_normalised_peak_area = mean(finalised_normalised_peak_area))



#Filter grouped df and create final df for plotting
s_df <- grouped_df %>% filter(metabolite != "2-Isopropylmalic acid")%>%
  filter(cell_line != "Fresh Media")%>%
  mutate(cell_line = fct_reorder(cell_line, finalised_normalised_peak_area))


#Create fresh media dataframe
f_df <- grouped_df %>% filter(metabolite != "2-Isopropylmalic acid")%>%
  filter(cell_line == "Fresh Media")%>%
  mutate(cell_line = fct_reorder(cell_line, finalised_normalised_peak_area))

f_df <- subset(f_df, select = -c(differenciation_process))


#Create plost for all metabolites

pdf(paste("Cira_metabolites_time_", ".pdf"), 6, 4)



for(m in unique(s_df$metabolite)){
  s_df %>% 
    filter(metabolite == m) %>% 
    ggplot(aes(x=day, y=finalised_normalised_peak_area)) + 
    geom_line(aes(colour=cell_line, linetype=cell_line, group=interaction(cell_line))) + 
    facet_grid(.~differenciation_process)+
    geom_point(aes(x=day,y=finalised_normalised_peak_area, colour=cell_line))+
    geom_hline(data=f_df %>% 
                 filter(metabolite == m),
               aes(colour=cell_line, 
                   linetype =cell_line,
                   yintercept=finalised_normalised_peak_area)) + 
    scale_x_continuous("Day") + 
    scale_y_continuous("Normalised peak area") + 
    scale_colour_brewer("Cell lines", type = "qual", palette=2) + 
    scale_linetype_discrete("Cell lines")+
    scale_fill_discrete(breaks=c('CL01', 'L01', 'QH01','RCiB10','Fresh Media'))+
    theme_classic() + ggtitle(m) -> p
  print(p)
}
dev.off()

#Filter metabolites which passed the QC checks

QC_passed_metabolites <- read.csv("C:/Users/kpandey/OneDrive - Cell and Gene Therapy Catapult/Documents/LCMS/output_files/detected_metabolites.csv")

QC_s_df <- s_df %>% filter(metabolite %in% QC_passed_metabolites$metabolite)

#Create plots for all metabolites which passed the QC check
pdf(paste("Cira_metabolites_QCfiltered_time_", ".pdf"), 6, 4)

for(m in unique(QC_s_df$metabolite)){
  QC_s_df %>% 
    filter(metabolite == m) %>% 
    ggplot(aes(x=day, y=finalised_normalised_peak_area)) + 
    geom_line(aes(colour=cell_line, linetype=cell_line, group=interaction(cell_line))) + 
    facet_grid(.~differenciation_process)+
    geom_point(aes(x=day,y=finalised_normalised_peak_area, colour=cell_line))+
    geom_hline(data=f_df %>% 
                 filter(metabolite == m),
               aes(colour=cell_line, 
                   linetype =cell_line,
                   yintercept=finalised_normalised_peak_area)) + 
    scale_x_continuous("Day") + 
    scale_y_continuous("Normalised peak area") + 
    scale_colour_brewer("Cell lines", type = "qual", palette=2) + 
    scale_linetype_discrete("Cell lines")+
    scale_fill_discrete(breaks=c('CL01', 'L01', 'QH01','RCiB10','Fresh Media'))+
    theme_classic() + ggtitle(m) -> p
  print(p)
}
dev.off()

#Plot metabolites for QC passed metabolites

pdf(paste("Cira_metabolites_QCfiltered_time_", ".pdf"), 6, 4)

for(m in unique(QC_s_df$metabolite)){
  QC_s_df %>% 
    filter(metabolite == m) %>% 
    ggplot(aes(x=day, y=finalised_normalised_peak_area)) + 
    geom_line(aes(colour=cell_line, linetype=cell_line, group=interaction(cell_line))) + 
    facet_grid(.~differenciation_process)+
    geom_point(aes(x=day,y=finalised_normalised_peak_area, colour=cell_line))+
    geom_hline(data=f_df %>% 
                 filter(metabolite == m),
               aes(colour=cell_line, 
                   linetype =cell_line,
                   yintercept=finalised_normalised_peak_area)) + 
    scale_x_continuous("Day") + 
    scale_y_continuous("Normalised peak area") + 
    scale_colour_brewer("Cell lines", type = "qual", palette=2) + 
    scale_linetype_discrete("Cell lines")+
    scale_fill_discrete(breaks=c('CL01', 'L01', 'QH01','RCiB10','Fresh Media'))+
    theme_classic() + ggtitle(m) -> p
  print(p)
}
dev.off()

#Create matrix for Heatmap

clustering_mat <- sample_df %>%
  select(sample_name, metabolite, finalised_normalised_peak_area, differenciation_process,cell_line) %>% 
  distinct() %>% 
  group_by(metabolite)%>%
  mutate(finalised_normalised_peak_area = replace_na(scale(finalised_normalised_peak_area),0))%>%
  pivot_wider(id_cols=sample_name, names_from = metabolite, values_from = finalised_normalised_peak_area, values_fn = mean, values_fill = 0) %>% 
  column_to_rownames(var="sample_name") %>% 
  as.matrix() %>% t()


#Create annotation dataframe
ann_df <- sample_df %>% distinct(sample_name, cell_line, differenciation_process,day) %>%
  mutate(differenciation_process=str_replace(differenciation_process, "Fresh Media", "FRESH"),
         cell_line=str_replace(cell_line, "Fresh Media", "FRESH"),
         day = replace_na(day,0))%>%
  rename(`Differentiation Process`=differenciation_process, `Cell line`=cell_line) %>% 
  column_to_rownames("sample_name")
  


#Create QC filtered heatmap

QC_clustering_mat <- QC_s_df %>%
  select(sample_name, metabolite,differenciation_process,cell_line,finalised_normalised_peak_area) %>% 
  distinct() %>% 
  group_by(metabolite)%>%
  mutate(finalised_normalised_peak_area = replace_na(scale(finalised_normalised_peak_area),0))%>%
  pivot_wider(id_cols=sample_name, names_from = metabolite, values_from = finalised_normalised_peak_area, values_fn = mean, values_fill = 0) %>% 
  column_to_rownames(var="sample_name") %>% 
  as.matrix() %>% t()


set.seed(123)
pdf(paste("Cira_metabolites_Heatmap", ".pdf"), 15, 8)

pheatmap(clustering_mat,main = "Hierarchical clustering of metabolites across all samples",
         ylab="Metabolite", trace="none", tracecol="black", annotation_col = ann_df,
         annotation_colors = ann_colors,
         annotation_names_col = FALSE,
         border_color = "grey60",
         cluster_cols = TRUE,
         cellwidth = 6,
         cellheight = 9,
         fontsize_row = 8,fontsize_number = 1, 
         show_colnames = FALSE)




pheatmap(replace_na(QC_clustering_mat, 0),main = "Hierarchical clustering of metabolites across QC passed samples",
         ylab="Metabolite", trace="none", tracecol="black", 
         annotation_col = ann_df,
         annotation_colors = ann_colors,
         annotation_names_col = FALSE,
         border_color = "grey60",
         cluster_cols = TRUE,
         cellwidth = 6,
         cellheight = 9,
         fontsize_row = 8,fontsize_number = 1, 
         show_colnames = FALSE)

dev.off()

#UMAP by differenciation process
matrix_df <- sample_df %>%
  select(sample_name, finalised_normalised_peak_area, metabolite, differenciation_process, cell_line, day) %>%
  group_by(metabolite)%>%
  mutate(finalised_normalised_peak_area = replace_na(scale(finalised_normalised_peak_area),0))%>%
  pivot_wider(id_cols=sample_name,
              names_from = metabolite, 
              values_from = finalised_normalised_peak_area,
              values_fn = mean, 
              values_fill = 0) %>%
  ungroup()%>%
  column_to_rownames(var="sample_name") %>% 
  as.matrix()



u <- umap(matrix_df)

u_layout <- u$layout %>% data.frame() %>% rownames_to_column("sample_name")
names(u_layout) <- c("sample_name", "UMAP1", "UMAP2")

set.seed(1)
pdf(paste("cira_metabolites_UMAP", ".pdf"), 8, 8)

u_layout %>% left_join(sample_df)%>% 
  mutate(day = ifelse(is.na(day),0,day)) %>%
  ggplot(aes(x=UMAP1, y=UMAP2, colour=day, shape=cell_line))  +
  geom_point() +
  theme_classic() +
  #scale_colour_brewer("day", type="", palette=2)+
  scale_color_viridis_c("day")+
  scale_shape("Cell line") +
  labs(x = "UMAP1",
       y = "UMAP2",
       subtitle="UMAP plot") +
  facet_wrap(~differenciation_process,ncol = 2)+
  theme(panel.border = element_rect(colour = "black", fill = NA),
        aspect.ratio=1.0)

dev.off()


#UMAP by day (finalised normalised geometric mean)
set.seed(123)
pdf(paste("cira_metabolites_UMAP_", ".pdf"), 8, 8)

u_layout %>% left_join(sample_df) %>%
  mutate(day = ifelse(is.na(day),0,day)) %>%
  ggplot(aes(x=UMAP1, y=UMAP2, colour=day, shape=cell_line))  +
  geom_point() +
  theme_classic() +
  #scale_colour_brewer("Cell line", type="qual", palette=2)+
  scale_shape("Cell line") +
  scale_color_viridis_c("day")+
  facet_grid(cell_line~differenciation_process) +
  labs(x = "UMAP1",
       y = "UMAP2",
       subtitle="UMAP plot (Each cell line and differentiation process wise)") +
  theme(panel.border = element_rect(colour = "black", fill = NA),
        aspect.ratio=1.0)

dev.off()


#Correlation matrix
lcms_cor <- sample_df %>% 
  mutate(across(where(is.character), ~ as.factor(.x))) %>%
  select(peak_area,normalised_peak_area ,finalised_normalised_peak_area,peak_height,peak_area) %>%
  drop_na() %>%
  slice_sample(prop = .1) %>%
  cor(use = "pairwise.complete.obs", method = "kendall")

ggcorrplot::ggcorrplot(lcms_cor, ggtheme = "theme_classic2", hc.order = TRUE, lab = TRUE, type = "lower", show.diag = TRUE)
















=======
>>>>>>> a45ddf030db70bec1182b14e971b701c1850ef1b
