# Stage 05: Figure 4E/4F enrichment plots (Hallmark oxidative phosphorylation and glycolysis).
# Curves are drawn from the same ranking and gene sets that produced the Stage 02 NES/FDR.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(fgsea)
  library(ggplot2)
})
source(file.path("R", "common.R"))

out_dir <- file.path(figures_dir, "Fig4EF_enrichment")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

deg <- readr::read_csv(deg_file, show_col_types = FALSE)
gsea <- readr::read_csv(gsea_mouse_file, show_col_types = FALSE)
mh_sets <- read_msigdb() %>%
  filter(species == "Mouse", collection == MH) %>%
  distinct(gene_set_name, gene_symbol)
pathways <- split(mh_sets$gene_symbol, mh_sets$gene_set_name)

target_pathways <- c("HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_GLYCOLYSIS")
ranks <- lapply(setNames(CONTRASTS, CONTRASTS), function(cn) make_ranks(deg, cn))
stats <- gsea %>%
  filter(collection == MH, pathway %in% target_pathways) %>%
  select(contrast, pathway, padj, ES, NES)

# Guard: the plotted curve must reproduce the reported enrichment score.
es_check <- bind_rows(lapply(CONTRASTS, function(cn) {
  fgsea::fgsea(pathways = pathways[target_pathways], stats = ranks[[cn]], minSize = 15, maxSize = 500) %>%
    as_tibble() %>%
    transmute(contrast = cn, pathway, ES_recomputed = ES)
})) %>%
  inner_join(stats, by = c("contrast", "pathway"))
stopifnot(nrow(es_check) == 4L, all(abs(es_check$ES - es_check$ES_recomputed) < 1e-6))

build_plot <- function(pathway_name, contrast) {
  st <- ranks[[contrast]]
  row <- stats %>% filter(contrast == !!contrast, pathway == pathway_name)
  pd <- fgsea::plotEnrichmentData(pathway = pathways[[pathway_name]], stats = st)
  curve <- pd$curve
  ticks <- pd$ticks

  fdr_lab <- if (row$padj < 0.001) "FDR < 0.001" else sprintf("FDR = %.3f", row$padj)
  pretty <- tools::toTitleCase(tolower(gsub("_", " ", sub("^HALLMARK_", "", pathway_name))))
  line_color <- if (row$NES > 0) "#c0392b" else "#1f4e9c"

  y_rng <- range(curve$ES)
  span <- diff(y_rng)
  n_bins <- 200
  edges <- round(seq(0, length(st), length.out = n_bins + 1))
  bar_df <- data.frame(
    xmin = head(edges, -1), xmax = tail(edges, -1),
    stat = vapply(seq_len(n_bins), function(i) mean(as.numeric(st[(edges[i] + 1):edges[i + 1]])), numeric(1))
  )

  ggplot() +
    geom_hline(yintercept = 0, color = "grey55", linewidth = 0.4) +
    geom_line(data = curve, aes(x = rank, y = ES), color = line_color, linewidth = 1.1) +
    geom_segment(data = ticks, aes(x = rank, xend = rank,
                                   y = y_rng[1] - 0.13 * span, yend = y_rng[1] - 0.04 * span),
                 color = "grey25", linewidth = 0.25) +
    geom_rect(data = bar_df, aes(xmin = xmin, xmax = xmax, fill = stat,
                                 ymin = y_rng[1] - 0.25 * span, ymax = y_rng[1] - 0.16 * span),
              color = NA) +
    scale_fill_gradient2(low = "#1f4e9c", mid = "#f7f7f7", high = "#c0392b", midpoint = 0, guide = "none") +
    labs(title = paste0(pretty, " - ", DAY[[contrast]]),
         subtitle = paste0(sprintf("NES = %.2f", row$NES), "   |   ", fdr_lab),
         x = "Rank in ordered gene list", y = "Enrichment score (ES)") +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(size = 11, color = "grey25"),
          axis.title = element_text(size = 12), axis.text = element_text(size = 10))
}

panels <- list(
  list(p = "HALLMARK_OXIDATIVE_PHOSPHORYLATION", c = "LT7-LC7", f = "Figure4E_left_OxPhos_Day7"),
  list(p = "HALLMARK_OXIDATIVE_PHOSPHORYLATION", c = "LT21-LC21", f = "Figure4E_right_OxPhos_Day21"),
  list(p = "HALLMARK_GLYCOLYSIS", c = "LT7-LC7", f = "Figure4F_left_Glycolysis_Day7"),
  list(p = "HALLMARK_GLYCOLYSIS", c = "LT21-LC21", f = "Figure4F_right_Glycolysis_Day21")
)
for (item in panels) {
  g <- build_plot(item$p, item$c)
  ggsave(file.path(out_dir, paste0(item$f, ".png")), g, width = 6, height = 14 / 3, dpi = 300)
  ggsave(file.path(out_dir, paste0(item$f, ".pdf")), g, width = 7.2, height = 5.6)
  message("wrote ", item$f)
}
readr::write_csv(es_check, file.path(out_dir, "Figure4EF_panel_statistics.csv"))
