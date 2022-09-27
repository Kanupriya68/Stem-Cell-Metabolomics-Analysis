library(tidyverse)
library(readxl)
library(dbplyr)
library(RPostgres)
library(keyring)
library(ggforce)
library(ggrepel)
library(ggpubr)
# library(ggfortify) # TODO remove
library(viridis)
library(pheatmap)
library(RColorBrewer)
library(umap)
library(lme4)
library(kableExtra)
library(factoextra)
library(FactoMineR)
library(KEGGREST)
library(igraph)
library(magrittr)


source("../02_lcms_analysis/metabolite_base.R")
source("../src/kegg.R")

qc_passed_metabolites <-
  read.csv(file.path("../data", "detected_metabolites.csv"))


# These are samples which failed the QC checks
excluded_lcds <-
  c(
    "X5 ECTO R3 QH01 D7_Worklist Cira Run1_04042022_014.lcd",
    "X5 MESO R3 L01 D4_Worklist Cira Run1_04042022_027.lcd",
    "X5 MESO R5 RCiB10 D1_Worklist Cira Run1_04042022_008.lcd",
    "X5 ECTO R4 QH01 D7_Worklist CiRA Run 2_06042022_080.lcd",
    "X5 MESO R3 QH01 D3_Worklist CiRA Run 7_13042022_079.lcd"# Possible missing 2-isoprop?
  )

sample_df <- sample_df %>%
  filter_failing_metabolites(threshold_ret_time = 120,
                             signal_threshold = 0.5) %>% 
  group_by(metabolite) %>%
  mutate(scaled_peak_area = scale(finalised_normalised_peak_area))%>%
  filter(metabolite %in% qc_passed_metabolites$metabolite) %>% 
  mutate(run=rep) %>% 
  select(-rep) %>% 
  filter(!(data_file %in% excluded_lcds))


library(tidyverse)
library(readxl)
library(dbplyr)
library(RPostgres)
library(keyring)
library(ggforce)
library(ggrepel)
library(ggpubr)
# library(ggfortify) # TODO remove
library(viridis)
library(pheatmap)
library(RColorBrewer)
library(umap)
library(lme4)
library(kableExtra)
library(factoextra)
library(FactoMineR)
library(KEGGREST)
library(igraph)
library(magrittr)
library(RaMP)
library(DT) # for prettier tables in vignette
library(magrittr)
pkg.globals <- setConnectionToRaMP(
  dbname = "ramp", username = "root", conpass = "harpies^88nvq",
  host = "localhost")


source("../02_lcms_analysis/metabolite_base.R")
source("../src/kegg.R")

qc_passed_metabolites <-
  read.csv(file.path("../data", "detected_metabolites.csv"))


# These are samples which failed the QC checks
excluded_lcds <-
  c(
    "X5 ECTO R3 QH01 D7_Worklist Cira Run1_04042022_014.lcd",
    "X5 MESO R3 L01 D4_Worklist Cira Run1_04042022_027.lcd",
    "X5 MESO R5 RCiB10 D1_Worklist Cira Run1_04042022_008.lcd",
    "X5 ECTO R4 QH01 D7_Worklist CiRA Run 2_06042022_080.lcd",
    "X5 MESO R3 QH01 D3_Worklist CiRA Run 7_13042022_079.lcd"# Possible missing 2-isoprop?
  )

sample_df <- sample_df %>%
  filter_failing_metabolites(threshold_ret_time = 120,
                             signal_threshold = 0.5) %>% 
  group_by(metabolite) %>%
  mutate(scaled_peak_area = scale(finalised_normalised_peak_area))%>%
  filter(metabolite %in% qc_passed_metabolites$metabolite) %>% 
  mutate(run=rep) %>% 
  select(-rep) %>% 
  filter(!(data_file %in% excluded_lcds))

test_df %>% mutate(ramp_id = paste0("KEGG:", kegg_id)) %>% pull(ramp_id) %>% unique




ramp_results <-
  runCombinedFisherTest(analytes = test_df %>% mutate(ramp_id = paste0("KEGG:", kegg_id)) %>% pull(ramp_id) %>% unique,
                        total_genes=96)
##
# background_type="list",
# background=metabolite_df %>% mutate(ramp_id=paste0("KEGG:", KEGG)) %>% pull(ramp_id) %>% unique
filtered_ramp_results <-
  FilterFishersResults(ramp_results, pval_type = 'holm', pval_cutoff = 0.05)



ramp_clusters <-
  clusters <- RaMP::findCluster(
    filtered_ramp_results,
    perc_analyte_overlap = 0.2,
    min_pathway_tocluster = 2,
    perc_pathway_overlap = 0.2
  )
pathwayResultsPlot(
  filtered_ramp_results,
  text_size = 8,
  perc_analyte_overlap = 0.2,
  min_pathway_tocluster = 2,
  perc_pathway_overlap = 0.2,
  interactive = FALSE
)



ramp_clusters$fishresults %>% ggplot(aes(ymax=-log10(Pval_FDR), y=-log10(Pval_FDR), ymin=0, x=pathwayName)) + 
  geom_linerange() + 
  geom_point(aes(colour=pathwaySource, size=Num_In_Path)) + 
  theme_bw() + 
  facet_grid(cluster_assignment~., scales="free_y", space="free_y") + 
  xlab("") + 
  ylab("-log10(FDR p-val)") + 
  scale_colour_brewer("Source", type="qual", palette=2) + 
  scale_size_continuous("Number of\nmetabolites") + 
  coord_flip()
library(pathview)

data(geneList, package="DOSE")
filename=system.file("extdata/gse16873.demo", package = "pathview")
 gse16873=read.delim(filename, row.names=1)
# pv.out <-
#   pathview(
#     gene.data = gse16873.d[, 1],
#     pathway.id = demo.paths$sel.paths[i],
#     +species = "hsa",
#     out.suffix = "gse16873.2layer",
#     kegg.native = T,+same.layer = F
#   )
pv_test <-
  plot_df %>% filter(cell_line == "QH01") %>%
  select(kegg_id, estimate) %>% column_to_rownames("kegg_id")

pv_kegg_dir <- file.path("data", "kegg")
if(!dir.exists(pv_kegg_dir)){
  dir.create(pv_kegg_dir, recursive=T)
}

require(pathview)
require(grid)
require(png)
library(cowplot)
library(magick)
get_pathview_plot <- function(..., save_image = FALSE)
{
  msg <- capture.output(pathview::pathview(...), type = "message")
  msg <- grep("image file", msg, value = T)
  filename <- sapply(strsplit(msg, " "), function(x) x[length(x)])
  img <- png::readPNG(filename)
  grid::grid.raster(img)
  if(!save_image) invisible(file.remove(filename))
}

kegg_plot_df <- sample_df %>% 
  filter(cell_line == "QH01", (day == 1) | (day == 7 & 
         differentiation_process == "Ecto")) %>% ungroup()

kegg_plot_df <- kegg_plot_df %>% left_join(get_kegg_ids(con)) %>% 
  group_by(metabolite, kegg_id, day) %>% 
  summarise(mean_scaled_pa = mean(scaled_peak_area, rm.na=T)) #%>% 
img_arrays <- kegg_plot_df %>% 
  group_by(day) %>%
  group_map(~plot_pathway(cpd.data = .x %>% select(kegg_id, mean_scaled_pa) %>% as.matrix,
                           pathway.id = c("hsa00010"),
                           same_layer = F,
                           kegg.dir = pv_kegg_dir))

plot_pathway <- function(...){
  msg <- capture.output(pathview::pathview(...), type = "message")
  msg <- grep("image file", msg, value = T)
  filename <- sapply(strsplit(msg, " "), function(x) x[length(x)])
  img <- png::readPNG(filename)
  invisible(file.remove(filename))
  return(img)
}

test_plot <- plot_pathway(
  cpd.data = kegg_plot_df %>%
    ungroup() %>%
    filter(day == 7) %>%
    column_to_rownames("kegg_id") %>%
    select(mean_scaled_pa) %>%
    as.matrix,
  pathway.id = c("hsa00020"),
  same_layer = F,
  kegg.dir = pv_kegg_dir
)
ggdraw() +
  draw_image(magick::image_read(test_plot))

pv_plot <- see_pathview(
  cpd.data = pv_test %>% as.matrix,
  pathway.id = c("map00020"),
  same_layer = F,
  kegg.dir = pv_kegg_dir
)



                    