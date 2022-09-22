### Base functions for performing the metabolite analysis

library(tidyverse)
library(readxl)
library(dbplyr)
library(RPostgres)
library(keyring)


con <- DBI::dbConnect(
  RPostgres::Postgres(),
  host = (key_get("aws", "database_address") %>% str_split(":"))[[1]][1],
  user = key_get("aws", "database_user"),
  port = (key_get("aws", "database_address") %>% str_split(":|/"))[[1]][2],
  dbname = (key_get("aws", "database_address") %>% str_split(":|/"))[[1]][3],
  password = key_get("aws", key_get("aws", "database_user"))
)

figure_dir <- file.path(here::here(), "figures")
if(!file.exists(figure_dir)){
  dir.create(figure_dir)
}

peaks_df <- tbl(con, "lcms_experiment_results") %>%
  left_join(tbl(con, "lcms_experiment_setup")) %>%
  filter(str_detect(lcms_experiment_id, "CiRA")) %>%
  collect() %>%
  mutate(day = as.numeric(str_replace(str_extract(
    sample_name, regex("D[0-9]")
  ), "D", ""))) %>%
  distinct()

peaks_df <- dplyr::filter(peaks_df, !grepl("Optimisation",lcms_experiment_id))


sample_df <- peaks_df %>%
  filter(str_detect(sample_type, "sample"))%>%
  mutate(
    vessel = ifelse(
      str_detect(sample_name, regex("FRESH")),"Fresh Media",
      str_extract(sample_name, regex("X[0-9]"))
    ),
    differentiation_process = str_to_title(case_when(
      str_detect(sample_name, "ENDO") ~ "ENDO",
      str_detect(sample_name, "MESO") ~ "MESO",
      str_detect(sample_name, "ECTO") ~ "ECTO",
      str_detect(sample_name, "IPSC") ~ "PLURI",
    )),
    cell_line = ifelse(str_detect(sample_name, regex("FRESH")),
                       "Fresh Media",
                       str_extract(
                         sample_name,
                         regex(
                           "[A-Z][A-Z][0-9][0-9] |[A-Z][A-Z][a-z][A-Z][0-9][0] |[A-Z][0-9][0-9]"
                         )
                       )
    ) %>% str_trim(),
    rep = str_extract(sample_name, regex("R[0-9]")),
    dilution = str_extract(sample_name, regex("X[0-9]")),
    experiment_id = str_extract(experiment_id, regex("IND-EXP-[0-9]*")),
    #experiment_id = replace_na(experiment_id, replace = "IND-EXP-854")
  )
blanks_df <- peaks_df %>%
  filter(str_detect(sample_type, regex("[A-Z]B")))
qc_df <- peaks_df %>%
  filter(str_detect(sample_type, "QC"))
compound_df <- tbl(con, "lcms_compound_library") %>%
  filter(compound_library == "CiRA Main" |compound_library == "CiRA Main 10X" ) %>% 
  collect()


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



# Function for plotting individual metabolites nicely
plot_metabolite <- function(m, sample_df, grouped_df, fresh_media_df){
  grouped_df %>%
    filter(metabolite == m) %>%
    ggplot(aes(x = day, y = finalised_normalised_peak_area)) +
    geom_line(aes(colour = cell_line, linetype = cell_line)) +
    facet_grid(. ~ differentiation_process, scales="free_x") +
    geom_point(
      data = sample_df %>% filter(metabolite == m, differentiation_process != "Pluri"),
      aes(x = day, y = finalised_normalised_peak_area, colour =
            cell_line)
    ) +
    geom_hline(
      data = fresh_media_df %>%
        filter(metabolite == m),
      aes(
        colour = cell_line,
        linetype = cell_line,
        yintercept = finalised_normalised_peak_area
      )
    ) +
    scale_x_continuous("Day") +
    scale_y_continuous("Normalised peak area") +
    scale_colour_brewer(
      NULL,
      type = "qual",
      palette = 2,
      breaks = c('CL01', 'L01', 'QH01', 'RCiB10', 'Fresh Media')
    ) +
    scale_linetype_discrete(NULL, breaks = c('CL01', 'L01', 'QH01', 'RCiB10', 'Fresh Media')) +
    theme_classic() + ggtitle(m) -> p
}