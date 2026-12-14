# Compare this run with the reference outputs of the published analysis (R 4.4.3,
# Bioconductor 3.20; data/reference_R4.4.3/). The capsule environment uses newer
# package versions, so small numerical differences (mainly fgsea p-values/NES) are
# possible. Writes tables/concordance_with_R4.4.3_reference.csv. Informational only:
# this stage never fails the run.

source(file.path("R", "common.R"))
suppressPackageStartupMessages(library(readr))

ref_dir <- file.path(data_dir, "reference_R4.4.3")
rd <- function(path) as.data.frame(readr::read_csv(path, show_col_types = FALSE))
new <- function(rel) rd(file.path(results_dir, rel))
ref <- function(name) rd(file.path(ref_dir, name))

rows <- list()
add <- function(check, status, detail) {
  rows[[length(rows) + 1L]] <<- data.frame(check = check, status = status, detail = detail)
}

# Rows keyed by `keys`; numeric columns compared after matching keys.
compare_table <- function(label, a, b, keys, tol, sig_col = NULL, sig_cut = 0.05) {
  ka <- do.call(paste, c(a[keys], sep = "|"))
  kb <- do.call(paste, c(b[keys], sep = "|"))
  if (!setequal(ka, kb) || anyDuplicated(ka) || anyDuplicated(kb)) {
    add(paste(label, "rows"), "DIFFERENT",
        sprintf("%d vs %d rows; %d keys differ", length(ka), length(kb),
                length(union(setdiff(ka, kb), setdiff(kb, ka)))))
    return(invisible())
  }
  add(paste(label, "rows"), "identical", paste(length(ka), "rows"))
  b <- b[match(ka, kb), , drop = FALSE]
  for (col in names(tol)) {
    d <- max(abs(a[[col]] - b[[col]]), na.rm = TRUE)
    status <- if (d <= 1e-8) "identical" else if (d <= tol[[col]]) "within tolerance" else "DIFFERENT"
    add(paste(label, col), status, sprintf("max |diff| = %.3g (tolerance %g)", d, tol[[col]]))
  }
  if (!is.null(sig_col)) {
    sa <- a[[sig_col]] < sig_cut
    sb <- b[[sig_col]] < sig_cut
    n <- sum(sa != sb, na.rm = TRUE)
    add(paste(label, sig_col, "<", sig_cut, "calls"), if (n == 0) "identical" else "DIFFERENT",
        sprintf("%d significant here, %d in reference, %d calls differ", sum(sa, na.rm = TRUE),
                sum(sb, na.rm = TRUE), n))
  }
}

compare_keys <- function(label, a, b, keys) {
  ka <- sort(do.call(paste, c(a[keys], sep = "|")))
  kb <- sort(do.call(paste, c(b[keys], sep = "|")))
  add(label, if (identical(ka, kb)) "identical" else "DIFFERENT",
      sprintf("%d here, %d in reference", length(ka), length(kb)))
}

deg_new <- new("tables/DEG_LT7-LC7_LT21-LC21_long.csv")
deg_ref <- ref("DEG_LT7-LC7_LT21-LC21_long.csv")
compare_table("DEG", deg_new, deg_ref, c("Gene", "Contrast"),
              tol = c(logFC = 1e-6, tstat = 1e-6, pval = 1e-6, adjpval = 1e-6), sig_col = "adjpval")
vol <- function(x) x$pval < 0.05 & abs(x$logFC) >= 1
deg_ref_m <- deg_ref[match(paste(deg_new$Gene, deg_new$Contrast), paste(deg_ref$Gene, deg_ref$Contrast)), ]
n_vol <- sum(vol(deg_new) != vol(deg_ref_m), na.rm = TRUE)
add("DEG volcano calls (p < 0.05, |log2FC| >= 1)", if (n_vol == 0) "identical" else "DIFFERENT",
    sprintf("%d genes here, %d calls differ", sum(vol(deg_new), na.rm = TRUE), n_vol))

g_new <- new(file.path("tables", basename(gsea_mouse_file)))
g_ref <- ref(basename(gsea_mouse_file))
compare_table("Mouse GSEA", g_new, g_ref, c("contrast", "collection", "pathway"),
              tol = c(ES = 1e-6, NES = 0.05, pval = 0.05, padj = 0.05), sig_col = "padj")
le_same <- identical(g_new$leadingEdge,
                     g_ref$leadingEdge[match(paste(g_new$contrast, g_new$collection, g_new$pathway),
                                             paste(g_ref$contrast, g_ref$collection, g_ref$pathway))])
add("Mouse GSEA leading edges", if (le_same) "identical" else "DIFFERENT", "")

compare_table("Human Hallmark GSEA (S8)", new(file.path("tables", basename(gsea_human_file))),
              ref(basename(gsea_human_file)), c("contrast", "collection", "pathway"),
              tol = c(NES = 0.05, pval = 0.05, padj = 0.05), sig_col = "padj")

pl <- "tables/figure_pathway_lists"
compare_keys("Figure 4C pathway list", new(file.path(pl, "Figure4C_mouse_Hallmark.csv")),
             ref("Figure4C_mouse_Hallmark.csv"), c("timepoint", "panel", "plot_order", "pathway"))
compare_keys("Figure S8 pathway list", new(file.path(pl, "FigureS8_human_Hallmark.csv")),
             ref("FigureS8_human_Hallmark.csv"), c("timepoint", "panel", "plot_order", "pathway"))
compare_keys("Figure S9 pathway list", new(file.path(pl, "FigureS9_GO_top10.csv")),
             ref("FigureS9_GO_top10.csv"), c("timepoint", "collection", "panel", "plot_order", "pathway"))

for (cs in CONTRASTS) {
  f <- paste0("Figure4B_volcano_", cs, "_labels.csv")
  compare_keys(paste("Figure 4B labels", cs), new(file.path("figures/Fig4B_volcano", f)), ref(f),
               c("Gene", "selection"))
}

compare_table("Figure 4E/4F statistics", new("figures/Fig4EF_enrichment/Figure4EF_panel_statistics.csv"),
              ref("Figure4EF_panel_statistics.csv"), c("contrast", "pathway"),
              tol = c(ES = 1e-6, NES = 0.05, padj = 0.05), sig_col = "padj")

report <- do.call(rbind, rows)
out <- file.path(tables_dir, "concordance_with_R4.4.3_reference.csv")
readr::write_csv(report, out)
print(report, right = FALSE, row.names = FALSE)
n_diff <- sum(report$status == "DIFFERENT")
message(sum(report$status == "identical"), " identical, ",
        sum(report$status == "within tolerance"), " within tolerance, ",
        n_diff, " different (", out, ")")
