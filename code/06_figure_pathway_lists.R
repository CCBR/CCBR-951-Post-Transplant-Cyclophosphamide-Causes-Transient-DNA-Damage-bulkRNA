# Stage 06: pathway lists plotted in Figure 4C and Supplementary Figures S8 and S9.
#
# Figure 4C : all mouse Hallmark pathways with padj < 0.05, per timepoint, split into
#             activated (NES > 0) and deactivated (NES < 0), ordered by |NES|.
# Fig S8    : human Hallmark (ortholog-mapped) pathways with padj < 0.05.
# Fig S9    : GO BP/CC/MF, padj < 0.05, top 10 activated and top 10 deactivated per
#             subcollection per timepoint, ranked by NES (fewer if fewer are significant).

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})
source(file.path("R", "common.R"))

gsea <- readr::read_csv(gsea_mouse_file, show_col_types = FALSE)
human <- readr::read_csv(gsea_human_file, show_col_types = FALSE)
out_dir <- file.path(tables_dir, "figure_pathway_lists")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sig_by_direction <- function(df) {
  df %>%
    filter(!is.na(padj), padj < 0.05) %>%
    mutate(timepoint = DAY[contrast], panel = if_else(NES > 0, "activated", "deactivated")) %>%
    group_by(timepoint, panel) %>%
    arrange(desc(abs(NES)), .by_group = TRUE) %>%
    mutate(plot_order = row_number()) %>%
    ungroup()
}

fig4c <- gsea %>%
  filter(collection == MH) %>%
  sig_by_direction() %>%
  select(timepoint, contrast, panel, plot_order, pathway, NES, padj)

s9 <- {
  g <- gsea %>% filter(collection %in% GO_COLS, !is.na(padj), padj < 0.05)
  bind_rows(
    g %>% filter(NES > 0) %>% group_by(contrast, collection) %>% arrange(desc(NES), .by_group = TRUE) %>%
      slice_head(n = 10) %>% mutate(panel = "activated") %>% ungroup(),
    g %>% filter(NES < 0) %>% group_by(contrast, collection) %>% arrange(NES, .by_group = TRUE) %>%
      slice_head(n = 10) %>% mutate(panel = "deactivated") %>% ungroup()
  ) %>%
    mutate(timepoint = DAY[contrast]) %>%
    group_by(timepoint, collection, panel) %>%
    mutate(plot_order = row_number()) %>%
    ungroup() %>%
    select(timepoint, contrast, collection, panel, plot_order, pathway, NES, padj)
}

s8 <- human %>%
  sig_by_direction() %>%
  select(timepoint, contrast, collection, panel, plot_order, pathway, NES, padj)

readr::write_csv(fig4c, file.path(out_dir, "Figure4C_mouse_Hallmark.csv"))
readr::write_csv(s8, file.path(out_dir, "FigureS8_human_Hallmark.csv"))
readr::write_csv(s9, file.path(out_dir, "FigureS9_GO_top10.csv"))
message("4C rows: ", nrow(fig4c), " | S8 rows: ", nrow(s8), " | S9 rows: ", nrow(s9))
