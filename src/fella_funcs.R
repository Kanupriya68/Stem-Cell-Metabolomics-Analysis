library(FELLA)


load_fella_database <- function(database_path, default_compounds) {
  # Run this once
  if (!dir.exists(database_path)) {
    g <- buildGraphFromKEGGREST(filter.path = default_compounds)
    buildDataFromGraph(g, internalDir = F, databaseDir = database_path)
  }
  
  # Load the KEGG data (requires completion of above)
  kegg_data <- loadKEGGdata(
    databaseDir = database_path,
    internalDir = F,
    loadMatrix = c("diffusion", "pagerank")
  )
  return(kegg_data)
}

#' Determines the enriched pathways and returns a FELLA object
determine_enriched_pathways <- function(test_df,
                                        default_compounds,
                                        kegg_data,
                                        method = "diffusion",
                                        approx = "simulation") {
  test_compounds <- test_df %>% distinct(kegg_id) %>% pull()
  fella_analysis <- enrich(
    compounds = test_compounds,
    compoundsBackground = default_compounds,
    method = method,
    approx = approx,
    data = kegg_data
  )
  return(fella_analysis)
}

get_analysis_igraph <-
  function(fella_analysis,
           kegg_data,
           method = "diffusion",
           threshold = 0.1) {
    return(
      generateResultsGraph(
        method = method,
        threshold = threshold,
        object = fella_analysis,
        data = kegg_data
      )
    )
  }