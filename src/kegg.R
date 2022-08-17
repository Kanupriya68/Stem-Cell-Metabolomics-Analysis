
get_kegg_ids <- function(con){
  metabolites_df <- tbl(con, "metabolites") %>%
    collect()
  return(metabolites_df)
}
