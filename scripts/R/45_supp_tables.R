## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# 45 Supplementary tables S1-S3
res_dir <- file.path(PROJ_ROOT, 'results')
out <- file.path(PROJ_ROOT, '06_submission/Supplementary')

## ---- S1: subtype composition, mortality, Cox ----
sv <- read.csv(file.path(res_dir, 'gse65682_survival_data.csv'), stringsAsFactors = FALSE)
s1 <- do.call(rbind, lapply(sort(unique(sv$cluster)), function(k) {
  d <- sv[sv$cluster == k, ]
  data.frame(Subtype = k, n = nrow(d), deaths = sum(d$death28),
             mortality_pct = round(100 * mean(d$death28), 1),
             mean_age = round(mean(d$age, na.rm = TRUE), 1),
             row.names = NULL)
}))
s1$Cox_HR_vs_C1 <- c('Reference', '1.84 (1.07-3.17)', '2.83 (1.51-5.32)', '1.14 (0.63-2.08)')
s1$P_value <- c('-', '0.027', '0.0012', '0.66')
write.csv(s1, file.path(out, 'TableS1_subtype_prognosis.csv'), row.names = FALSE)
print(s1, row.names = FALSE)

## ---- S2: Mars cross-tab (from existing) ----
tab <- read.csv(file.path(res_dir, 'gse65682_mars_vs_cluster.csv'), check.names = FALSE)
write.csv(tab, file.path(out, 'TableS2_mars_crosstab.csv'), row.names = FALSE)

## ---- S3: Mars verification ----
P1 <- readRDS(file.path(PROJ_ROOT, 'data/pheno.rds'))
E  <- readRDS(file.path(PROJ_ROOT, 'data/expr_raw.rds'))
d  <- P1[!is.na(P1$mars) & !is.na(P1$death28), ]
genes <- c('TYROBP', 'PTPRC', 'SELL', 'HLA-DRA', 'CD74')
s3 <- data.frame(Endotype = sort(unique(d$mars)))
s3$n <- as.integer(table(d$mars)[s3$Endotype])
s3$deaths <- as.integer(tapply(d$death28, d$mars, sum)[s3$Endotype])
s3$mortality_pct <- round(100 * s3$deaths / s3$n, 1)
for (g in genes) {
  s3[[paste0(g, '_mean')]] <- round(
    tapply(E[g, d$gsm], d$mars, mean)[s3$Endotype], 2)
}
write.csv(s3, file.path(out, 'TableS3_mars_verification.csv'), row.names = FALSE)
print(s3, row.names = FALSE)
cat('\n已写入', out, '\n')
