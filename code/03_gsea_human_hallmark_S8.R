# Stage 03: human Hallmark GSEA on mouse-to-human orthologs (Supplementary Figure S8).
#
# Mouse genes are mapped with a bundled ortholog table (exported from l2psupp 0.0-14);
# when several mouse genes map to one human gene, the one with the largest |t| is kept.
# fgsea (nperm = 10000), minSize 5, maxSize 500, seed 20260930.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(fgsea)
})
source(file.path("R", "common.R"))

deg <- readr::read_csv(deg_file, show_col_types = FALSE)
gene_map <- readr::read_csv(input_orthologs, show_col_types = FALSE,
                            col_types = readr::cols(.default = "c"))

human_hallmark <- read_msigdb() %>%
  filter(species == "Human", collection == "H: hallmark gene sets") %>%
  group_by(gene_set_name) %>%
  summarise(gene_symbol = list(unique(gene_symbol)), .groups = "drop")
pathways <- human_hallmark$gene_symbol
names(pathways) <- human_hallmark$gene_set_name
message("human Hallmark sets: ", length(pathways))

run_one <- function(contrast_name) {
  rank_col <- paste0(contrast_name, "_tstat")
  ranked <- deg %>%
    select(Gene, all_of(rank_col)) %>%
    filter(!is.na(.data[[rank_col]])) %>%
    rename(mouse_gene = Gene, mouse_stat = all_of(rank_col)) %>%
    left_join(gene_map, by = "mouse_gene") %>%
    filter(!is.na(human_gene), human_gene != "") %>%
    group_by(human_gene) %>%
    slice_max(order_by = abs(mouse_stat), n = 1, with_ties = FALSE) %>%
    ungroup()
  stats <- ranked$mouse_stat
  names(stats) <- ranked$human_gene
  stats <- sort(stats, decreasing = TRUE)

  set.seed(SEED)
  fgsea::fgsea(pathways = pathways, stats = stats, minSize = 5, maxSize = 500, nperm = 10000) %>%
    as_tibble() %>%
    transmute(contrast = contrast_name, collection = "H: hallmark gene sets", pathway, pval, padj, NES)
}

res <- bind_rows(lapply(CONTRASTS, run_one))
readr::write_csv(res, gsea_human_file)
message("rows: ", nrow(res), " | padj < 0.05: ", sum(res$padj < 0.05, na.rm = TRUE))
