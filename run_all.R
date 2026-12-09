## ============================================================
## Run the full analysis pipeline
##   Usage:  Rscript run_all.R            (from the repository root)
##           SEPSIS_PROJ_ROOT=/path Rscript run_all.R
## ============================================================
PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
options(warn = 1)
cat("Project root:", PROJ_ROOT, "\n\n")

for (d in c("data", "results", "figures")) {
  dir.create(file.path(PROJ_ROOT, d), showWarnings = FALSE, recursive = TRUE)
}

need_files <- file.path(PROJ_ROOT, "data", c(
  "GSE65682_series_matrix.txt.gz",
  "GSE95233_series_matrix.txt.gz",
  "GSE57065_series_matrix.txt.gz"))
if (!all(file.exists(need_files))) {
  stop("Missing input files in data/: see data/README.md", call. = FALSE)
}

steps <- c(
  "01_prepare.R",
  "02_cluster_validate.R",
  "03_immune.R",
  "04_enrich.R",
  "05_signature.R",
  "06_final_panel.R",
  "08_finalize_glm.R",
  "09_parse_gse95233.R",
  "10_external_validation.R",
  "11_gse57065_validation.R",
  "12_recalibration.R",
  "13_combined_model.R",
  "14_expand_lodo.R",
  "15_subtype_panel_expand.R",
  "16_make_tables.R",
  "32_fig5.R",
  "33_fig2.R",
  "36_english_figures.R",
  "44_fix_f3b.R",
  "45_supp_tables.R"
)

for (s in steps) {
  f <- file.path(PROJ_ROOT, "scripts", "R", s)
  if (!file.exists(f)) { warning("skip missing script: ", s); next }
  cat("\n================ ", s, " ================\n", sep = "")
  t0 <- Sys.time()
  ok <- tryCatch({ source(f, local = new.env()); TRUE },
                 error = function(e) { message("ERROR in ", s, ": ", conditionMessage(e)); FALSE })
  cat(sprintf("  %s in %.1f s\n", if (ok) "OK" else "FAILED",
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  if (!ok) stop("Pipeline stopped at ", s, call. = FALSE)
}

cat("\nDone. Outputs in results/ and figures/.\n")
cat("Python figure steps (optional):\n")
cat("  python scripts/python/31_fig1_workflow.py\n")
cat("  python scripts/python/34_compose_figs.py\n")
