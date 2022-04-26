---
title: "CiRA Optimisation Run Metabolite Analysis"
output: bookdown::html_document2
---

```{r setup, include=FALSE, echo=F}
knitr::opts_chunk$set(echo = F, warning = F, message = F)
library(tidyverse)
library(readxl)
library(viridis)
library(pheatmap)
library(dbplyr)
library(RPostgres)
library(RColorBrewer)
library(keyring)
library(ggrepel)
library(kableExtra)
con <- DBI::dbConnect(RPostgres::Postgres(),
                      host = (key_get("aws", "database_address") %>% str_split(":"))[[1]][1],
                      user = key_get("aws", "database_user"),
                      port=(key_get("aws", "database_address") %>% str_split(":|/"))[[1]][2],
                      dbname=(key_get("aws", "database_address") %>% str_split(":|/"))[[1]][3],
                      password = key_get("aws", key_get("aws", "database_user")))
```


```{r}
data_dir <- file.path("../data")
peaks_df <- tbl(con, "lcms_experiment_results") %>%
  left_join(tbl(con, "lcms_experiment_setup")) %>%
  filter(lcms_experiment_id == "CiRA-Optimisation-Run1") %>%
  collect() %>%
  distinct() %>%
    separate(data_file, into=c("sample_name"), remove=F, sep="_", extra = "drop") %>%
  mutate(sample_name=str_trim(sample_name),
         is_blank = str_detect(tolower(sample_name), "blank"),
         day=as.numeric(str_replace(str_extract(sample_name, regex("D[0-9]")), "D", "")),
         cell_line=str_trim(str_extract(sample_name, regex("\\s(\\w+)$"))),
         dilution = str_trim(str_extract(sample_name, regex("^(\\w+)\\s"))),
         diff_process = str_trim(replace_na(str_extract(sample_name, " En | Ec | M "), "Pluri")),
         diff_process=str_replace(diff_process,"Fresh", "Fresh media")) %>%
  distinct()
sample_df <- peaks_df %>%
  filter(!is_blank)
blanks_df <- peaks_df %>%
  filter(is_blank)
pluri_df <- sample_df %>% filter(diff_process=="Pluri")
sample_df <- sample_df %>% filter(diff_process != "Pluri") %>%
  bind_rows(pluri_df %>% mutate(diff_process = "En")) %>%
  bind_rows(pluri_df %>% mutate(diff_process = "Ec")) %>%
  bind_rows(pluri_df %>% mutate(diff_process = "M"))
compound_df <- tbl(con, "lcms_compound_library") %>%
  filter(compound_library=="CiRA Optimisation 1")
```
# Water blank quality control checks

The normalised peak areas of each metabolite across the blanks is plotted below.

```{r fig.height=22, fig.cap="Normalised peak areas in all the blank samples."}
blanks_df %>%
  # filter(metabolite %in% (sample_df %>% distinct(metabolite) %>% head(3) %>% pull())) %>%
  ggplot(aes(x=sample_name, y=normalised_peak_area)) +
  geom_bar(stat="identity", position = position_dodge(preserve="single")) +
  scale_x_discrete("Sample", guide = guide_axis(angle=75)) +
  scale_y_continuous("Normalised peak area") +
  facet_wrap(~metabolite, ncol=4, scales="free_y") +
  theme_classic()
```
We can also visualise the QC checks as a heatmap for each metabolite and sample.

```{r blankheatmap, fig.cap="Peak area of the blank controls. Warmer colours indicate higher values, which should not be present in the sample.", fig.height=15}
blanks_df %>%
  ggplot() +
  geom_raster(aes(x=sample_name, y=metabolite, fill=peak_area)) +
  theme_classic() +
  scale_y_discrete("Metabolite", limits=rev)+
  scale_x_discrete("Sample", guide=guide_axis(angle=75))+
  scale_fill_viridis("Peak\narea", trans="log10", option="inferno")

```
# Sample results

Below is each metabolite plotted by day, coloured by cell line and with the
type of the line marking the differentiation process.

```{r, fig.height=30, fig.cap="Normalised peak area for metabolites across time, split by each differentiation process and cell line. Here, just X10 samples are visualised."}
fresh_media_df <- sample_df %>% filter(cell_line == "Fresh")
sample_df %>%
  filter(dilution=="X10", cell_line != "Fresh") %>%
  ggplot(aes(x=day, y=normalised_peak_area)) +
  geom_line(aes(colour=cell_line, linetype=diff_process)) +
  # geom_hline(data=fresh_media_df, aes(yintercept=normalised_peak_area)) +
  scale_x_continuous("Day") +
  scale_y_continuous("Normalised peak area") +
  facet_wrap(~metabolite, scales="free_y", ncol=3) +
  scale_colour_brewer("Cell line", type = "qual", palette=2) +
  scale_linetype_discrete("Diff\nprocess")+
  theme_classic()
```

## Hierarchical clustering of metabolites

Below is hierarchical clustering of the samples using k-means clustering.

```{r pressure, echo=FALSE, fig.height=12, fig.cap="Hierarchical clustering of metabolites across all X10 samples. Warmer/colder colours indicate higher/lower relative values for a given metabolite in those samples."}
clustering_df <- sample_df %>%
  filter(metabolite != "2-Isopropylmalic acid", dilution=="X10") %>%
  select(sample_name, metabolite, normalised_peak_area) %>%
  distinct() %>%
  mutate(normalised_peak_area=replace_na(normalised_peak_area, 0)) %>%
  pivot_wider(id_cols=sample_name, names_from = metabolite, values_from = normalised_peak_area, values_fn = mean, values_fill = 0) %>%
  column_to_rownames(var="sample_name") %>%
  as.matrix() %>% t() %>% scale()
pheatmap(clustering_df, scale="row")#, col=viridis(100, option="inferno"),
          # ylab="Metaboli#te", trace="none", tracecol="white")
```
## Heatmap of the metabolites


```{r, fig.height=12, fig.cap="Heatmap of normalised peak areas of metabolites across all samples"}
sample_df %>%
  mutate(sample_name = fct_reorder2(sample_name, cell_line, diff_process, .desc = F)) %>%
  ggplot() +
  geom_raster(aes(x=sample_name, y=metabolite, fill=normalised_peak_area)) +
  theme_classic() +
  scale_fill_viridis("Normalised\npeak\narea", option="magma", trans="log10") +
  scale_x_discrete("Sample name", guide=guide_axis(angle=45)) +
  scale_y_discrete("Metabolite", limits=rev) +
  theme(axis.text.x = element_text(size=3.5))
```

```{r, fig.height=12, fig.cap="Heatmap of retention time deviations for metabolite peaks across all samples. The colours represent the deviation time (in seconds) from the expected retention time."}
sample_df %>%
  left_join(compound_df %>% select(metabolite, ret_time) %>% rename(exp_ret_time=ret_time) %>% distinct() %>% collect()) %>%
  mutate(sample_name = fct_reorder2(sample_name, cell_line, diff_process, .desc = F),
         retention_time_deviation = mean_retention_time-exp_ret_time) %>%
  ggplot() +
  geom_raster(aes(x=sample_name, y=metabolite, fill=retention_time_deviation)) +
  theme_classic() +
  scale_fill_viridis("Retention\ntime\ndeviation (s)", option="magma") +
  scale_x_discrete("Sample name", guide=guide_axis(angle=45)) +
  scale_y_discrete("Metabolite", limits=rev) +
  theme(axis.text.x = element_text(size=3.5))
```

```{r}
clustering_df <- sample_df %>%
  filter(metabolite != "2-Isopropylmalic acid") %>%
  select(sample_name, metabolite, normalised_peak_area, dilution) %>%
  distinct() %>%
  mutate(normalised_peak_area=replace_na(normalised_peak_area, 0)) %>%
  pivot_wider(
    id_cols = c(sample_name, dilution),
    names_from = metabolite,
    values_from = normalised_peak_area,
    values_fn = mean,
    values_fill = 0
  ) %>%
  column_to_rownames(var="sample_name") %>%
  filter(dilution == "X10") %>%
  select(-dilution) %>%
  select_if(colSums(.) != 0) %>%
  as.matrix()
```

## Dimensionality reduction



```{r fig.cap="Dimensionality reduction of metabolites using singular value decomposition. Points represent samples in the two top principal components. Labelled samples are outliers."}
pc <- prcomp(clustering_df,
             center = TRUE,
            scale. = TRUE)
reference_df <- data.frame(pc$x) %>%
  rownames_to_column("sample_name") %>%
  left_join(sample_df %>%
              distinct(sample_name,
                       day,
                       experiment_id,
                       cell_line,
                       dilution,
                       diff_process))
s <- summary(pc)
outlier_df <- reference_df %>% filter(PC2 > 9 | PC2 < -10)
loadings_df <- (pc$rotation/pc$sdev) %>% data.frame() %>% rownames_to_column("metabolite") %>%
  mutate(normalised_contribution = sqrt(PC1 ^ 2 + PC2 ^2)) %>%
  arrange(desc(normalised_contribution)) %>% head(10)
pca_scaling <- 4e-14
reference_df %>% ggplot(aes(x=PC1, y=PC2)) +
  geom_point(aes(colour=day, shape=cell_line))+
  scale_colour_viridis("Day", option="plasma") +
  scale_x_continuous(paste0("PC1 (", formatC(s$importance[2, 1]*100, digits = 1, format = "f"), "%)"))+
  scale_y_continuous(paste0("PC2 (", formatC(s$importance[2, 2]*100, digits = 1, format = "f"), "%)"))+
  geom_label_repel(data=outlier_df,
             aes(label=sample_name), size=3, min.segment.length = 0)+
  theme_classic() +
  geom_segment(data=loadings_df, aes(x=0, y=0, xend=PC1*pca_scaling, yend=PC2*pca_scaling),
            arrow = arrow(length = unit(0.03, "npc"))) +
  geom_label_repel(data=loadings_df,
             aes(label=metabolite, x=PC1*pca_scaling,
                 y=PC2*pca_scaling),
             size=3, min.segment.length = 0, max.overlaps=Inf)
```


```{r fig.cap="Dimensionality reduction of metabolites using singular value decomposition, separated by differentiation process. Points represent samples in the two top principal components. Labelled samples are outliers."}
reference_df %>% ggplot(aes(x=PC1, y=PC2)) +
  geom_point(aes(colour=day, shape=cell_line))+
  scale_colour_viridis("Day", option="plasma") +
  scale_x_continuous(paste0("PC1 (", formatC(s$importance[2, 1]*100, digits = 1, format = "f"), "%)"))+
  scale_y_continuous(paste0("PC2 (", formatC(s$importance[2, 2]*100, digits = 1, format = "f"), "%)"))+
  geom_label_repel(data=outlier_df,
             aes(label=sample_name), size=3, min.segment.length = 0)+
  theme_classic() +
  facet_grid(.~diff_process) +
  theme(aspect.ratio = 1.0)
```


## Retention time deviations

Figure \@ref(fig:samplerettimedeviation) highlights certain metabolites and
samples which have significant deviations in expected retention times.
Investigating the retention time deviation distributions highlights several
(e.g. uridine, malic acid and adenosine monophosphate) which have a significant
deviation from the expected retention time. There are also several metabolites
(e.g. hexose, isocitric acid and putrescine) which have a dual distribution,
suggesting that for these metabolites the automated algorithm is picking the
wrong peak a significant proportion of the time. It is possible that by
restricting the kernel used for searching around the expected retention time,
the automated algorithm can be adjusted to better correct for these metabolites.

```{r samplerettimedeviation, fig.height=12, fig.cap="Heatmap of retention time deviations for metabolite peaks across all samples with 1 to 5 dilution. The colours represent the deviation time (in seconds) from the expected retention time."}
retention_time_df <- sample_df %>%
  left_join(compound_df %>% select(metabolite, ret_time) %>% rename(exp_ret_time=ret_time) %>% distinct() %>% collect()) %>%
  mutate(retention_time_deviation = mean_retention_time-exp_ret_time)
retention_time_df %>%
  filter(dilution == "X10") %>%
  ggplot() +
  geom_raster(aes(x=sample_name,
                  y=metabolite,
                  fill=retention_time_deviation)) +
  theme_classic() +
  scale_fill_viridis("Retention\ntime\ndeviation (s)", option="magma") +
  scale_x_discrete("Sample name", guide=guide_axis(angle=45)) +
  scale_y_discrete("Metabolite", limits=rev) +
  theme(axis.text.x = element_text(size=3.5))
```

```{r retentiontimedeviationdistribution, fig.height=18, fig.cap="Distribution in deviation of retention times for metabolites."}
retention_time_df %>%
  # filter(dilution == "") %>%
  ggplot() +
  geom_density(aes(x=retention_time_deviation))+
  theme_classic() +
  geom_vline(aes(xintercept=0), linetype="dotted")+
  scale_x_continuous("Retention time deviation") +
  scale_colour_viridis(discrete =T) +
  scale_y_continuous("Density") +
  facet_wrap(~metabolite, scales="free_y", ncol=5)
```

## Passing and failing metabolites

```{r}
sample_df %>% group_by(metabolite) %>%
  summarise(total_below_blanks = sum(below_blanks_threshold_flag),
            total_low_detactability = sum(low_detectability_flag),
            total_high_noise = sum(high_noise_flag),
            total_retention_time_outlier = sum(retention_time_outlier_flag),
            total_measurements = n()) -> metabolite_pass_fail_df
failing_metabolites <- metabolite_pass_fail_df %>%
  filter((total_high_noise > 9) |
           (total_below_blanks > 9) |
           (total_low_detactability > 9),
         ) %>%
  arrange(desc(total_high_noise))
passing_metabolites <- metabolite_pass_fail_df %>%
  filter(!(metabolite %in% failing_metabolites$metabolite)) %>%
  left_join(sample_df %>% group_by(metabolite) %>%
              summarise(mean_peak_area = mean(peak_area, na.rm=T),
                        std_peak_area = sd(peak_area, na.rm=T),
                        mean_peak_height = mean(peak_height, na.rm=T),
                        std_peak_height = sd(peak_height, na.rm=T))) %>%
  select(!contains("total"))
```
A total of `r length(passing_metabolites$metabolite)` metabolites passed all QC
checks in more than 90% of samples (Table \@ref(tab:passingmetabolites)), with
the exception of retention timedeviations which can be ignored during the
optimation process. `r length(failing_metabolites$metabolite)` metabolites
failed QC checks in more than 10% of samples
(Table \@ref(tab:failingmetabolites)).

```{r passingmetabolites}
passing_metabolites %>%
  rename_all(function(x) str_replace_all(x, "_", " ") %>% tools::toTitleCase()) %>%
  kable(caption = "Metabolites passing all QC checks in > 90% of samples.") %>%
  kable_styling()
```

```{r failingmetabolites}
failing_metabolites %>%
  rename_all(function(x) str_replace_all(x, "_", " ") %>% tools::toTitleCase()) %>%
  kable(caption = "Metabolites failing QC checks in more than 10% of the samples.
        Retention time outliers are not considered failing samples during the
        optimisation process.") %>%
  kable_styling()
```

# Dilution analysis

Proline is shown for one example. TODO finish this?

```{r}
dilution_df <- sample_df %>%
  filter(metabolite == "Proline") %>%
  mutate(dilution= extract_numeric(dilution))
# dilution_df <-
#   dilution_df %>% filter(dilution == 5) %>%
#   select(metabolite,
#          day,
#          cell_line,
#          diff_process,
#          peak_area) %>%
#   rename(peak_area_5 = peak_area) %>%
#   right_join(dilution_df)
dilution_df %>%
  ggplot(aes(x=day, y=normalised_peak_area, colour=dilution)) +
  geom_point() +
  geom_line(aes(group=interaction(dilution, diff_process, cell_line))) +
  theme_classic() +
  facet_grid(cell_line~diff_process)
```

# Comparison with manually-picked data

## Detected metabolites

```{r}
vera_deleted_metabolites <- read_excel(file.path(data_dir, "CiRA LCMS method optimisation - Vera ref.xlsx"), sheet="Deleted list") %>%
  mutate(`Deleted from Method` = ifelse(str_detect(`Deleted from Method`,
                                                   "Xanthine"),
                                        ifelse(str_detect(`Deleted from Method`, "is in it 2x"), "Xanthine (-)",
                                               "Xanthine (+)"), `Deleted from Method`))
deleted_in_both <- vera_deleted_metabolites %>%
  filter(`Deleted from Method` %in% failing_metabolites$metabolite) %>%
  select(`Deleted from Method`)
deleted_in_manual <- vera_deleted_metabolites %>%
  filter(!(`Deleted from Method` %in% failing_metabolites$metabolite)) %>%
  select(`Deleted from Method`)
deleted_in_auto <- failing_metabolites %>%
  filter(!(metabolite %in% vera_deleted_metabolites$`Deleted from Method`)) %>%
  select(metabolite)
```

The following table describes the metabolites which developed a different
outcome between the automated and manual pipelines. All other metabolites had
the same outcome in both pipelines.

```{r}
sample_df %>% distinct(metabolite) %>%
  mutate(failed_in_manual=metabolite %in% vera_deleted_metabolites$`Deleted from Method`,
         failed_in_auto = metabolite %in% failing_metabolites,
         pipelines_agree = failed_in_manual == failed_in_auto) %>%
  filter(!pipelines_agree) %>%
  select(-pipelines_agree) %>%
  rename_all(function(x) str_replace_all(x, "_", " ") %>% tools::toTitleCase()) %>%
  kable(caption = "Metabolites with different outcomes in the two pipelines.") %>%
  kable_styling()
```

# Peak area and peak height comparisons

Figures \@ref(fig:peakareacomparison) and \@ref(fig:peakheightcomparison)
indicates the high linearity between
the automated and manual pipelines in peak area
and peak height, respectively.
This is particularly true for higher peak areas and is
demonstrated by high r squared values for a significant proportion of the
metabolites in Table \@ref(tab:peakcomparisontab).

```{r peakareacomparison, fig.cap="Linearity between peak areas for integration under the different pipelines. Colours represent different metabolites."}
test_df <- read_excel(file.path(data_dir, "Opt_Run1_Group_CiRA_LCMS_graphed.xlsx"), skip=0)
names(test_df) <- c("id", "data_file", "sample_name", "area", "normalised_peak_area", "peak_height", "NA", "area_ratio", "ISTD_area", "ISTD_height", "sample_id", "date_acquired", "rf_sd", "rf_rsd")
test_df <- test_df %>% mutate(metabolite = ifelse(id=="Name", data_file, NA)) %>%
  fill(metabolite) %>%
  filter(str_detect(data_file, ".lcd")) %>%
  mutate(manual_area = as.numeric(area),
         manual_peak_height = as.numeric(peak_height)) %>%
  select(data_file, metabolite, manual_area, manual_peak_height) %>%
  full_join(peaks_df)

colourCount = length(unique(test_df$metabolite))
getPalette = colorRampPalette(brewer.pal(9, "Set2"))
test_df %>%
  filter(!metabolite %in% c(deleted_in_manual, deleted_in_both)) %>%
  ggplot(aes(x=peak_area, y=manual_area, colour=metabolite)) +
  geom_point(alpha=0.3)  +
  geom_smooth(method="lm", se=F) +
  theme_classic() +
  scale_x_log10("Automated peak area") +
  scale_y_log10("Manual peak area") +
  scale_colour_manual(values=getPalette(colourCount))+
  theme(legend.position="none")
```

```{r peakcomparisonheight, fig.cap="Linearity between the peak heights for integration under the different pipelines. Colours represent different metabolites."}
test_df %>%
  filter(!metabolite %in% c(deleted_in_manual, deleted_in_both)) %>%
  ggplot(aes(x=peak_height, y=manual_peak_height, colour=metabolite)) +
  geom_point(alpha=0.3)  +
  geom_smooth(method="lm", se=F) +
  theme_classic() +
  scale_x_log10("Automated peak height") +
  scale_y_log10("Manual peak height") +
  scale_colour_manual(values=getPalette(colourCount))+
  theme(legend.position="none")
```

```{r peakcomparisonstab}
summarised_lms <- test_df %>%
  filter(!is.na(manual_area), !is.na(peak_area), manual_area > 10000 | peak_area > 10000) %>%
  group_by(metabolite) %>%
  # filter(sum(!is.na(manual_area) > 0),
  #        sum(!is.na(peak_area) > 0)) %>%
  summarise(slope_peak_area = summary(lm(manual_area ~ peak_area, na.action = na.omit))$coefficients[2, 1],
            r.squared_peak_area = summary(lm(manual_area ~ peak_area, na.action = na.omit))$adj.r.squared,
            slope_peak_height = summary(lm(manual_peak_height~peak_height, na.action = na.omit))$coefficients[2, 1],
            r.squared_height = summary(lm(manual_peak_height ~ peak_height, na.action = na.omit))$adj.r.squared,) %>%
  arrange(desc(r.squared_peak_area)) %>%
  rename_all(function(x) str_replace_all(x, "_", " ") %>% tools::toTitleCase())
summarised_lms %>% kable(digits=2, caption="Summary of correlation between the automated and manual pipelines, calculated by fitting a linear model between the automated and manual values.") %>%
  kable_styling()
```

# Metabolites split by diff process

```{r metabolitesplitdiff, fig.height=90, fig.cap="Normalised peak areas of metabolites, split by differentiation process."}
sample_df %>%
  filter(dilution=="X5", cell_line != "Fresh") %>%
  ggplot(aes(x=day, y=normalised_peak_area, colour=cell_line, linetype=cell_line)) +
  geom_line() +
  theme_classic() +
  scale_colour_brewer("Cell line", type="qual", palette=2) +
  scale_linetype("Cell line")+
  xlab("Day") +
  ylab("Normalised peak area") +
  facet_grid(metabolite~diff_process, scales = "free_y") +
  theme(panel.border = element_rect(colour = "black", fill = NA))
```

```{r}
sessionInfo()
```