# Shared paths and constants. Sourced by every stage.
# Layout (Code Ocean): /code (this folder), /data (inputs), /results (outputs).
# Locally the same layout is used relative to the repository root, so
# `cd code && ./run` writes to ../results. Override with CCBR951_DATA / CCBR951_RESULTS.

code_dir <- normalizePath(Sys.getenv("CCBR951_CODE", unset = getwd()), mustWork = TRUE)
data_dir <- normalizePath(Sys.getenv("CCBR951_DATA", unset = file.path(code_dir, "..", "data")),
                          mustWork = TRUE)
results_dir <- Sys.getenv("CCBR951_RESULTS", unset = file.path(code_dir, "..", "results"))
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
results_dir <- normalizePath(results_dir, mustWork = TRUE)

tables_dir <- file.path(results_dir, "tables")
figures_dir <- file.path(results_dir, "figures")
for (d in c(tables_dir, figures_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

input_counts <- file.path(data_dir, "ccbr951_bulk_raw_counts_52samples.csv")
input_metadata <- file.path(data_dir, "ccbr951_bulk_sample_metadata.csv")
input_msigdb <- file.path(data_dir, "msigdb_v2023_2_hallmark_go_subset.tsv.gz")
input_orthologs <- file.path(data_dir, "mouse_to_human_orthologs_l2psupp_0.0-14.csv")

deg_file <- file.path(tables_dir, "DEG_limma_voom_Group_plus_Batch.csv")
gsea_mouse_file <- file.path(tables_dir, "GSEA_mouse_MSigDB_2023.2_Hallmark_GO.csv")
gsea_human_file <- file.path(tables_dir, "GSEA_human_Hallmark_orthologs_FigS8.csv")

SEED <- 20260930L
CONTRASTS <- c("LT7-LC7", "LT21-LC21")
DAY <- c("LT7-LC7" = "Day 7", "LT21-LC21" = "Day 21")
MH <- "MH: orthology-mapped hallmark gene sets"
GO_COLS <- c(
  "M5:GO:BP: GO biological process",
  "M5:GO:CC: GO cellular component",
  "M5:GO:MF: GO molecular function"
)

# Rank genes by the limma moderated t-statistic for one contrast.
make_ranks <- function(deg, contrast) {
  col <- paste0(contrast, "_tstat")
  x <- deg[!is.na(deg$Gene) & !is.na(deg[[col]]), c("Gene", col)]
  x <- x[!duplicated(x$Gene), ]
  r <- x[[col]]
  names(r) <- x$Gene
  sort(r, decreasing = TRUE)
}

read_msigdb <- function() {
  readr::read_tsv(input_msigdb, show_col_types = FALSE)
}
