#!/usr/bin/env Rscript
# Runs every stage in order, each in a fresh R session, from the /code directory.
# Stops at the first failure. Writes per-stage logs and sessionInfo to results/logs/.

stages <- c(
  "01_deg_limma_voom.R",
  "02_gsea_mouse_msigdb.R",
  "03_gsea_human_hallmark_S8.R",
  "04_fig4B_volcano.R",
  "05_fig4EF_enrichment.R",
  "06_figure_pathway_lists.R",
  "07_compare_to_reference.R"
)

source(file.path("R", "common.R"))
log_dir <- file.path(results_dir, "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
rscript <- file.path(R.home("bin"), "Rscript")

summary_rows <- list()
for (s in stages) {
  log_file <- file.path(log_dir, sub("\\.R$", ".log", s))
  message("== ", s, " ==")
  t0 <- Sys.time()
  status <- system2(rscript, c("--vanilla", s), stdout = log_file, stderr = log_file)
  secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  summary_rows[[s]] <- data.frame(stage = s, exit_status = status, seconds = secs)
  if (status != 0) {
    cat(tail(readLines(log_file), 40), sep = "\n")
    write.table(do.call(rbind, summary_rows), file.path(log_dir, "run_summary.tsv"),
                sep = "\t", row.names = FALSE, quote = FALSE)
    stop("Stage failed: ", s, " (see ", log_file, ")")
  }
  message("   ok (", secs, " s)")
}

write.table(do.call(rbind, summary_rows), file.path(log_dir, "run_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

pkgs <- c("MOSuite", "limma", "edgeR", "fgsea", "EnhancedVolcano", "ggplot2", "ggrepel",
          "dplyr", "readr", "tidyr", "stringr", "tibble")
for (p in pkgs) suppressPackageStartupMessages(requireNamespace(p, quietly = TRUE))
writeLines(c(
  paste0("R: ", R.version.string),
  vapply(pkgs, function(p) paste0(p, ": ", as.character(utils::packageVersion(p))), character(1)),
  "",
  capture.output(sessionInfo())
), file.path(log_dir, "session_info.txt"))
message("All stages complete. Results in ", results_dir)
