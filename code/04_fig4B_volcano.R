# Stage 04: Figure 4B volcano plots (EnhancedVolcano).
#
# Points: raw p-value vs log2 fold change; cutoffs p < 0.05 and |log2FC| >= 1.
# Labels: the genes discussed in the manuscript, plus the 5 genes with the smallest raw
# p-value among those passing both cutoffs and not already labelled.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(EnhancedVolcano)
  library(grid)
})
source(file.path("R", "common.R"))

out_dir <- file.path(figures_dir, "Fig4B_volcano")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
additional_top_p <- 5L

requested_symbols <- list(
  "LT7-LC7" = c("Icos", "Ctla4", "Rorc", "Foxp3", "CD4", "IL1r1",
                "Klra3", "Klra7", "Gzma", "Gzmc", "Phlda3", "Cdkn1a"),
  "LT21-LC21" = c("Icos", "ctla4", "cd4", "Il2ra", "Il4ra", "il21",
                  "Klra2", "Klra3", "Klra7", "Klra9", "Gzma", "Gzmb",
                  "Gzmc", "Gzmk", "cdk14")
)
# x-axis limits are set from these genes' log2FC +/- 0.25.
axis_genes <- list(
  "LT7-LC7" = c(left = "Ighg2c", right = "Car3"),
  "LT21-LC21" = c(left = "Ighg2c", right = "Mrgpra9")
)

df.all <- readr::read_csv(file.path(tables_dir, "DEG_LT7-LC7_LT21-LC21_long.csv"), show_col_types = FALSE)

resolve_symbols <- function(requested, observed) {
  unname(vapply(requested, function(symbol) {
    matches <- unique(observed[tolower(observed) == tolower(symbol)])
    if (length(matches) != 1L) stop("Expected one match for gene ", symbol, "; found ", length(matches))
    matches
  }, character(1)))
}

for (contrast in names(axis_genes)) {
  pCutoff <- 0.05
  FCcutoff <- 1

  df <- df.all %>%
    filter(Contrast == contrast) %>%
    select(Gene, logFC, pval) %>%
    mutate(logFC = tidyr::replace_na(logFC, 0), pval = tidyr::replace_na(pval, 1)) %>%
    as.data.frame()

  requested_genes <- resolve_symbols(requested_symbols[[contrast]], df$Gene)
  target_fc <- vapply(axis_genes[[contrast]], function(g) df$logFC[df$Gene == g], numeric(1))
  stopifnot(target_fc[["left"]] < target_fc[["right"]])
  xlim <- c(target_fc[["left"]] - 0.25, target_fc[["right"]] + 0.25)

  additional_genes <- df %>%
    filter(pval <= pCutoff, abs(logFC) >= FCcutoff, !Gene %in% requested_genes) %>%
    arrange(pval) %>%
    slice_head(n = additional_top_p) %>%
    pull(Gene)
  genes_to_label <- c(requested_genes, additional_genes)
  label_data <- df %>%
    filter(Gene %in% genes_to_label) %>%
    mutate(label_priority = match(Gene, genes_to_label)) %>%
    arrange(label_priority)

  maxy <- ceiling(max(-log10(df$pval), na.rm = TRUE))

  p <- EnhancedVolcano(
    df, x = "logFC", y = "pval",
    lab = rep("", nrow(df)), selectLab = NULL, title = "",
    xlab = bquote(~Log[2]~"fold change"), ylab = bquote(~-Log[10]~"p-value"),
    xlim = xlim, ylim = c(0, maxy + 0.2),
    pCutoff = pCutoff, FCcutoff = FCcutoff,
    axisLabSize = 24, labSize = 4.5, pointSize = 2
  ) +
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5, size = 14),
          axis.title.x = element_blank(), axis.title.y = element_blank()) +
    labs(caption = NULL, subtitle = NULL) +
    geom_text_repel(
      data = label_data,
      aes(x = logFC, y = -log10(pval), label = Gene),
      size = 6, fontface = "bold", color = "black", box.padding = 0.8,
      point.padding = 0.5, force = 2, force_pull = 2, max.overlaps = Inf,
      min.segment.length = 0, segment.color = "black", segment.size = 0.4,
      arrow = arrow(length = unit(0.008, "npc"), type = "open"),
      seed = SEED
    )

  stem <- paste0("Figure4B_volcano_", contrast)
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = 7.5, height = 7, dpi = 600)
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), p, width = 7.5, height = 7)
  readr::write_csv(
    tibble::tibble(
      contrast = contrast, Gene = label_data$Gene,
      selection = ifelse(label_data$Gene %in% requested_genes, "discussed in text",
                         "additional top raw p-value")
    ),
    file.path(out_dir, paste0(stem, "_labels.csv"))
  )
  message("wrote ", stem, " (", nrow(label_data), " labels)")
}
