## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# ============================================================
# 01 数据准备：解析 GSE65682 series matrix -> 表达矩阵 + 表型表
# ============================================================
suppressMessages({
  library(data.table); library(hgu219.db); library(AnnotationDbi)
})

args <- commandArgs(trailingOnly = TRUE)
infile   <- if (length(args) >= 1) args[1] else file.path(PROJ_ROOT, 'data/GSE65682_series_matrix.txt.gz')
out_expr <- if (length(args) >= 2) args[2] else file.path(PROJ_ROOT, 'data/expr_raw.rds')
out_pheno<- if (length(args) >= 3) args[3] else file.path(PROJ_ROOT, 'data/pheno.rds')

stopifnot(file.exists(infile))
log_msg <- function(...) cat(format(Sys.time(), '[%H:%M:%S] '), ..., '\n', sep = '')

## ---------- 1. 解析表型头 ----------
hdr <- readLines(gzfile(infile), n = 400, warn = FALSE)
tb  <- grep('^!series_matrix_table_begin', hdr)
if (!length(tb)) stop('未找到 table_begin')
tb  <- tb[1]
log_msg('表型头行数 = ', tb - 1)

grab <- function(key) {
  i <- grep(paste0('^', key), hdr, fixed = FALSE)
  if (!length(i)) return(NULL)
  v <- strsplit(hdr[i[1]], '\t')[[1]][-1]
  gsub('^"|"$', '', v)
}

gsm   <- grab('!Sample_geo_accession')
title <- grab('!Sample_title')
n_s   <- length(gsm)
log_msg('样本数 = ', n_s)

## 所有 characteristics 行，形如 "key: value"
char_idx <- grep('^!Sample_characteristics_ch1', hdr)
char_mat <- lapply(char_idx, function(i) {
  v <- strsplit(hdr[i], '\t')[[1]][-1]
  gsub('^"|"$', '', v)
})
keys <- unique(sub(':.*$', '', char_mat[[1]]))
pheno <- data.frame(gsm = gsm, title = title, stringsAsFactors = FALSE)

for (cm in char_mat) {
  k <- sub(':.*$', '', cm[1])
  val <- sub('^[^:]*:\\s*', '', cm)
  val[val == 'NA' | val == ''] <- NA
  pheno[[k]] <- val
}

## 规范化列名
nm <- names(pheno)
nm[nm == 'gender']                     <- 'sex'
nm[nm == 'pneumonia diagnoses']        <- 'pneumonia'
nm[nm == 'mortality_event_28days']     <- 'death28'
nm[nm == 'time_to_event_28days']       <- 'time28'
nm[nm == 'endotype_cohort']            <- 'cohort'
nm[nm == 'endotype_class']             <- 'mars'
nm[nm == 'icu_acquired_infection']     <- 'icua'
nm[nm == 'diabetes_mellitus']          <- 'dm'
nm[nm == 'abdominal_sepsis_and_controls'] <- 'abdo'
nm[nm == 'thrombocytopenia']           <- 'plt_group'
names(pheno) <- nm

pheno$age    <- as.numeric(pheno$age)
pheno$death28<- as.numeric(pheno$death28)
pheno$time28 <- as.numeric(pheno$time28)
pheno$sex    <- factor(pheno$sex, levels = c('male', 'female'))

log_msg('表型列: ', paste(names(pheno), collapse = ', '))
cat('\n--- 队列分布 ---\n'); print(table(pheno$cohort, useNA = 'ifany'))
cat('\n--- 28天死亡 ---\n'); print(table(pheno$death28, useNA = 'ifany'))
cat('\n--- 已发表 endotype ---\n'); print(table(pheno$mars, useNA = 'ifany'))

## ---------- 2. 读表达矩阵 ----------
log_msg('读取表达矩阵（约 1-2 分钟）...')
mat <- fread(infile, skip = tb, sep = '\t', header = TRUE,
             data.table = FALSE, check.names = FALSE, quote = '"')
log_msg('原始维度: ', nrow(mat), ' x ', ncol(mat))

probe <- mat[[1]]
mat   <- as.matrix(mat[, -1, drop = FALSE])
rownames(mat) <- probe
colnames(mat) <- gsub('^"|"$', '', colnames(mat))

cat('\n表达值范围: ', round(range(mat, na.rm = TRUE), 2), '\n')
if (max(mat, na.rm = TRUE) > 50) {
  log_msg('最大值较大，判定为线性值 -> 取 log2')
  mat[mat < 0] <- 0
  mat <- log2(mat + 1)
}

stopifnot(all(pheno$gsm %in% colnames(mat)))
mat <- mat[, pheno$gsm, drop = FALSE]

## ---------- 3. 探针 -> 基因 ----------
log_msg('探针注释...')
anno <- suppressMessages(
  AnnotationDbi::select(hgu219.db, keys = rownames(mat), keytype = 'PROBEID',
                        columns = c('SYMBOL', 'ENTREZID')))
anno <- anno[!is.na(anno$SYMBOL) & !duplicated(anno$PROBEID), ]
mat  <- mat[anno$PROBEID, , drop = FALSE]

## 同一基因多探针：保留平均表达最高者
ord  <- order(rowMeans(mat), decreasing = TRUE)
mat  <- mat[ord, ]; anno <- anno[ord, ]
keep <- !duplicated(anno$SYMBOL)
mat  <- mat[keep, , drop = FALSE]
rownames(mat) <- anno$SYMBOL[keep]
log_msg('注释后基因数: ', nrow(mat))

## 去除低表达（保留表达量中位数排前 60% 的基因）
q <- quantile(rowMeans(mat), 0.4)
mat <- mat[rowMeans(mat) > q, , drop = FALSE]
log_msg('过滤低表达后: ', nrow(mat))

rownames(pheno) <- pheno$gsm
saveRDS(mat,   out_expr)
saveRDS(pheno, out_pheno)
log_msg('已保存: ', out_expr, ' / ', out_pheno)
log_msg('完成。矩阵 ', nrow(mat), ' 基因 x ', ncol(mat), ' 样本')
