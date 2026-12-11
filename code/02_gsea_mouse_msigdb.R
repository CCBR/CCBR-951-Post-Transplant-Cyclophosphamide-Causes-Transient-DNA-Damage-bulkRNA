# Stage 02: preranked GSEA on mouse MSigDB 2023.2 (Figure 4C, 4E/4F statistics, S8B, S9).
#
# Ranking: limma moderated t-statistic. fgseaMultilevel, minSize 15, maxSize 500,
# seed 20260930. Benjamini-Hochberg FDR recomputed within each collection.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(fgsea)
})
source(file.path("R", "common.R"))

deg <- readr::read_csv(deg_file, show_col_types = FALSE)
msig <- read_msigdb()

mouse <- msig %>%
  filter(species == "Mouse", collection %in% c(MH, GO_COLS)) %>%
  select(collection, gene_set_name, gene_symbol) %>%
  distinct()
db_label <- unique(msig$pathways_database[msig$species == "Mouse"])
stopifnot(length(db_label) == 1L)

pathway_meta <- mouse %>% distinct(gene_set_name, collection)
pathways <- split(mouse$gene_symbol, mouse$gene_set_name)
message("pathway database: ", db_label, " | gene sets: ", length(pathways))

run_one <- function(contrast_short) {
  ranks <- make_ranks(deg, contrast_short)
  set.seed(SEED)
  fgsea::fgseaMultilevel(pathways = pathways, stats = ranks, minSize = 15, maxSize = 500) %>%
    as_tibble() %>%
    left_join(pathway_meta, by = c("pathway" = "gene_set_name")) %>%
    group_by(collection) %>%
    mutate(padj = p.adjust(pval, method = "BH")) %>%
    ungroup() %>%
    mutate(
      contrast = contrast_short,
      geneScore = "_tstat",
      fdr_correction_mode = "within each collection",
      pathways_database = db_label,
      leadingEdge = vapply(leadingEdge, function(x) paste(x, collapse = ","), character(1)),
      size_leadingEdge = if_else(leadingEdge == "", 0L, stringr::str_count(leadingEdge, ",") + 1L),
      fraction_leadingEdge = size_leadingEdge / size,
      species = "Mus musculus",
      gsea_seed = SEED
    ) %>%
    select(contrast, geneScore, fdr_correction_mode, pathways_database, collection, pathway,
           pval, padj, ES, NES, size, leadingEdge, size_leadingEdge, fraction_leadingEdge,
           species, gsea_seed)
}

res <- bind_rows(lapply(CONTRASTS, run_one))
readr::write_csv(res, gsea_mouse_file)
message("rows: ", nrow(res), " | padj < 0.05: ", sum(res$padj < 0.05, na.rm = TRUE))
