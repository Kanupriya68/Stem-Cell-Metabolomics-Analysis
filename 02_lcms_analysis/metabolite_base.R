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
    differentiation_process = ifelse(str_detect(sample_name, regex("FRESH")),"Fresh Media",
                                     str_extract(sample_name,regex("[E-M][A-Z][A-Z][A-Z]"))
    ),
    cell_line = ifelse(str_detect(sample_name, regex("FRESH")),"Fresh Media",
                       str_extract(sample_name,regex("[A-Z][A-Z][0-9][0-9] |[A-Z][A-Z][a-z][A-Z][0-9][0] |[A-Z][0-9][0-9]"))
    ),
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
