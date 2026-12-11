# Stage 01: differential expression (Figure 4B and Supplementary Figure S7 statistics).
#
# Raw counts -> MOSuite clean -> filter -> limma-voom with ~ 0 + Group + Batch,
# contrasts LT7-LC7 (Day 7) and LT21-LC21 (Day 21). Quantile voom normalization.

suppressPackageStartupMessages({
  library(MOSuite)
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
})
source(file.path("R", "common.R"))
options(moo_print_plots = FALSE, moo_save_plots = FALSE)

md <- readr::read_csv(input_metadata, show_col_types = FALSE)
cts <- readr::read_csv(input_counts, show_col_types = FALSE)

md_pass <- md %>%
  filter(cust1 == "pass") %>%
  mutate(Sample = as.character(Sample), Group = as.character(Group), Batch = as.character(Batch))
sample_cols <- intersect(md_pass$Sample, names(cts))
stopifnot(length(sample_cols) == 52L)

cts_use <- cts %>% select(GeneName, all_of(sample_cols)) %>% as.data.frame()
md_use <- md_pass %>%
  filter(Sample %in% sample_cols) %>%
  arrange(match(Sample, sample_cols)) %>%
  as.data.frame()
message("samples: ", nrow(md_use), " | genes in input: ", nrow(cts_use))

moo <- MOSuite::create_multiOmicDataSet_from_dataframes(
  sample_metadata = md_use,
  counts_dat = cts_use,
  sample_id_colname = "Sample",
  feature_id_colname = "GeneName",
  count_type = "raw"
)
moo <- MOSuite::clean_raw_counts(
  moo,
  count_type = "raw",
  sample_id_colname = "Sample",
  feature_id_colname = "GeneName",
  split_gene_name = FALSE,
  print_plots = FALSE,
  save_plots = FALSE
)
moo <- MOSuite::filter_counts(
  moo,
  count_type = "clean",
  sample_id_colname = "Sample",
  feature_id_colname = "GeneName",
  group_colname = "Group",
  label_colname = "Label",
  use_group_based_filtering = FALSE,
  print_plots = FALSE,
  save_plots = FALSE
)
message("genes after filtering: ", nrow(moo@counts[["filt"]]))

moo <- MOSuite::diff_counts(
  moo,
  count_type = "filt",
  sample_id_colname = "Sample",
  feature_id_colname = "GeneName",
  covariates_colnames = c("Group", "Batch"),
  contrast_colname = "Group",
  contrasts = c("Liver_Treatment_7-Liver_Ctrl_7", "Liver_Treatment_21-Liver_Ctrl_21"),
  input_in_log_counts = FALSE,
  return_mean_and_sd = TRUE,
  voom_normalization_method = "quantile",
  print_plots = FALSE,
  save_plots = FALSE
)

group_short <- c(
  "Liver_Ctrl_3" = "LC3", "Liver_Ctrl_7" = "LC7", "Liver_Ctrl_21" = "LC21",
  "Liver_Treatment_7" = "LT7", "Liver_Treatment_21" = "LT21", "Spleen_Ctrl_0" = "SC0"
)
shorten <- function(x) {
  for (k in names(group_short)) x <- stringr::str_replace_all(x, stringr::fixed(k), group_short[[k]])
  x
}

diff_list <- moo@analyses$diff
deg <- Reduce(
  function(x, y) full_join(x, y, by = "Gene"),
  lapply(names(diff_list), function(cn) {
    df <- as_tibble(diff_list[[cn]]) %>% rename(Gene = GeneName)
    names(df)[names(df) != "Gene"] <- paste0(cn, "_", names(df)[names(df) != "Gene"])
    df
  })
)
names(deg) <- vapply(names(deg), shorten, character(1))

readr::write_csv(deg, deg_file)
readr::write_csv(as_tibble(moo@counts[["filt"]]), file.path(tables_dir, "counts_filtered.csv"))

# Long-format per-contrast table (same layout as the supplementary DEG workbook).
deg_long <- bind_rows(lapply(CONTRASTS, function(cs) {
  tibble(
    Gene = deg$Gene, Contrast = cs,
    FC = deg[[paste0(cs, "_FC")]], logFC = deg[[paste0(cs, "_logFC")]],
    tstat = deg[[paste0(cs, "_tstat")]], pval = deg[[paste0(cs, "_pval")]],
    adjpval = deg[[paste0(cs, "_adjpval")]]
  ) %>%
    filter(!is.na(pval), !is.na(logFC)) %>%
    arrange(adjpval, desc(abs(logFC)))
}))
readr::write_csv(deg_long, file.path(tables_dir, "DEG_LT7-LC7_LT21-LC21_long.csv"))

for (cs in CONTRASTS) {
  message(cs, ": adj.p < 0.05 = ", sum(deg[[paste0(cs, "_adjpval")]] < 0.05, na.rm = TRUE))
}
message("wrote ", deg_file)
