## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# 生成 Table 1（三队列基线）与 Table 3（四种实验 AUC 汇总）
res_dir <- file.path(PROJ_ROOT, 'results')
out_dir <- file.path(PROJ_ROOT, '05_writing')

## ---------- Table 1 ----------
P1 <- readRDS(file.path(PROJ_ROOT, 'data/pheno.rds'))
P2 <- readRDS(file.path(PROJ_ROOT, 'data/gse95233_pheno.rds'))
P3 <- readRDS(file.path(PROJ_ROOT, 'data/gse57065_pheno.rds'))

P1a <- P1[!is.na(P1$cohort), ]
P2$group <- ifelse(is.na(P2$survival), 'Control', 'Septic')
P3$group <- ifelse(grepl('^Temoin', P3$source, ignore.case = TRUE), 'Control', 'Septic')
P3$age_num <- as.numeric(gsub('[^0-9]', '', P3$age))

mk <- function(label, age, sex_f, n, deaths, note) {
  data.frame(cohort = label,
             n_analyzed = n,
             age_mean = ifelse(all(is.na(age)), NA, round(mean(age, na.rm = TRUE), 1)),
             pct_female = round(100 * sex_f, 1),
             deaths = deaths,
             note = note, stringsAsFactors = FALSE)
}
t1 <- rbind(
  mk('GSE65682 (MARS)', P1a$age, mean(P1a$sex == 'female', na.rm = TRUE),
     nrow(P1a), sum(P1a$death28 == 1, na.rm = TRUE), '28-day mortality; 802 samples total'),
  mk('GSE95233', as.numeric(P2$age[P2$group == 'Septic']),
     mean(P2$gender[P2$group == 'Septic'] != 'F', na.rm = TRUE),
     sum(P2$group == 'Septic'), sum(P2$survival == 'Non Survivor', na.rm = TRUE),
     'in-hospital mortality; 22 healthy controls excluded'),
  mk('GSE57065', P3$age_num[P3$group == 'Septic'],
     mean(grepl('FEMALE', P3$gender[P3$group == 'Septic']), na.rm = TRUE),
     sum(P3$group == 'Septic'), NA,
     'no outcome; 82 samples from 28 patients; 25 healthy controls excluded')
)
print(t1, row.names = FALSE)
write.csv(t1, file.path(out_dir, 'Table1_baseline.csv'), row.names = FALSE)

## ---------- Table 3 ----------
t3 <- data.frame(
  Analysis = c(
    'Internal validation (locked model, GSE65682)',
    'External 1: GSE95233, all samples',
    'External 1: GSE95233, baseline (D01) only',
    'External 2: GSE57065, all samples',
    'External 2: GSE57065, baseline (H0) only',
    'External subgroup: GSE95233 lethal cluster E4',
    'External subgroup: GSE57065 severe cluster G1',
    'External subgroup: GSE57065 severe cluster G1 (H0 only)',
    'Recalibrated, GSE95233 all',
    'Re-estimated weights, same 11 genes (5-fold CV, GSE95233)',
    'Score + age + sex, GSE95233 (CV)',
    'LODO mortality signature, 65682 -> 95233 (best)',
    'LODO mortality signature, 95233 -> 65682 (best)',
    'Subtype panel expanded to 25 genes, external',
    'Subtype panel expanded to 60 genes, external'
  ),
  AUC = c(0.991, 0.693, 0.690, 0.652, 0.638, 0.776, 0.873, 0.823,
          0.684, 0.710, 0.712, 0.636, 0.573, 0.636, 0.628),
  Note = c(
    'circular: labels derived from same matrix',
    '95% CI 0.592-0.794',
    'n=51, 17 deaths',
    'SAPS II High vs Low',
    'n=28, 14 SAPS-High',
    'E4: 15/16 deaths',
    'G1: 80% SAPS-High',
    '',
    'AUC unchanged by recalibration; Brier 0.360 -> 0.207',
    'SD 0.082',
    'SD 0.113; age+sex alone 0.599',
    'range across 10-50 genes: 0.527-0.636',
    'range across 10-50 genes: 0.540-0.573',
    'decreasing with panel size',
    'decreasing with panel size'
  ), stringsAsFactors = FALSE
)
print(t3, row.names = FALSE)
write.csv(t3, file.path(out_dir, 'Table3_AUC_summary.csv'), row.names = FALSE)
cat('\n已保存到', out_dir, '\n')
