## ============================================================
## Install R dependencies for this project
##   Requires R >= 4.6 and, for source-only annotation packages, Rtools45
##   (set RTOOLS45_HOME and put C:\rtools45\usr\bin on PATH)
## ============================================================
options(Ncpus = max(1, parallel::detectCores() - 2), timeout = 1800)
options(repos = c(CRAN = Sys.getenv("CRAN_MIRROR", "https://cloud.r-project.org")))
options(BioC_mirror = Sys.getenv("BIOC_MIRROR", "https://bioconductor.org"))

lib <- .libPaths()[1]
cat("Library:", lib, "\nR:", R.version.string, "\n\n")

cran <- c(
  "data.table", "tidyverse", "readxl", "openxlsx", "reshape2",
  "pheatmap", "ggpubr", "patchwork", "RColorBrewer", "ggrepel",
  "factoextra", "corrplot", "NbClust",
  "survival", "survminer", "timeROC", "pROC", "rms",
  "glmnet", "randomForest", "e1071", "caret", "logistf", "pamr",
  "WGCNA", "msigdbr", "pROC", "remotes"
)

bioc <- c(
  "GEOquery", "limma", "affy", "hgu219.db", "hgu133plus2.db",
  "AnnotationDbi", "GO.db", "org.Hs.eg.db", "preprocessCore", "impute",
  "GSVA", "GSEABase",
  "clusterProfiler", "DOSE", "enrichplot", "fgsea",
  "ConsensusClusterPlus", "ComplexHeatmap"
)

need <- function(p) p[!p %in% rownames(installed.packages())]

if (length(need(cran))) {
  cat("Installing CRAN:", paste(need(cran), collapse = ", "), "\n")
  install.packages(need(cran), lib = lib, dependencies = TRUE)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = lib)
if (length(need(bioc))) {
  cat("Installing Bioconductor:", paste(need(bioc), collapse = ", "), "\n")
  BiocManager::install(need(bioc), lib = lib, update = FALSE, ask = FALSE)
}

## IOBR (immune deconvolution; not on CRAN)
if (!requireNamespace("IOBR", quietly = TRUE)) {
  cat("Installing IOBR from GitHub\n")
  try(remotes::install_github("IOBR/IOBR", lib = lib, upgrade = "never"))
}

chk <- c(cran, bioc, "IOBR")
ok <- sapply(chk, function(p) requireNamespace(p, quietly = TRUE))
cat("\nMissing:", paste(names(ok)[!ok], collapse = ", "), "\n")
