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















