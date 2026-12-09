## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# ============================================================
# 09 解析 GSE95233（GPL570 / HG-U133 Plus 2.0）用于外部验证
# ============================================================
suppressMessages({
  library(data.table); library(hgu133plus2.db); library(AnnotationDbi)
})
infile <- file.path(PROJ_ROOT, 'data/GSE95233_series_matrix.txt.gz')
log_msg <- function(...) cat(format(Sys.time(), '[%H:%M:%S] '), ..., '\n', sep = '')

hdr <- readLines(gzfile(infile), n = 400, warn = FALSE)
tb  <- grep('^!series_matrix_table_begin', hdr)[1]
log_msg('表型头行数 = ', tb - 1)

grab <- function(key) {
  i <- grep(paste0('^', key), hdr)
  if (!length(i)) return(NULL)
  gsub('^"|"$', '', strsplit(hdr[i[1]], '\t')[[1]][-1])
}
gsm <- grab('!Sample_geo_accession'); n <- length(gsm)
pheno <- data.frame(gsm = gsm, title = grab('!Sample_title'),
                    source = grab('!Sample_source_name_ch1'), stringsAsFactors = FALSE)

char_idx <- grep('^!Sample_characteristics_ch1', hdr)
for (i in char_idx) {
  v <- gsub('^"|"$', '', strsplit(hdr[i], '\t')[[1]][-1])
  k <- sub(':.*$', '', v[1])
  val <- sub('^[^:]*:\\s*', '', v)
  val[val %in% c('NA', '')] <- NA
  pheno[[k]] <- val
}
names(pheno)[names(pheno) == 'time point'] <- 'timepoint'
names(pheno)[names(pheno) == 'sex'] <- 'sex'

log_msg('样本数 = ', nrow(pheno))
cat('\n--- source 示例 ---\n'); print(head(sort(unique(pheno$source)), 10))
cat('\n--- timepoint ---\n'); print(table(pheno$timepoint, useNA = 'ifany'))
cat('\n--- survival ---\n'); print(table(pheno$survival, useNA = 'ifany'))
cat('\n--- survival x timepoint ---\n'); print(table(pheno$survival, pheno$timepoint, useNA = 'ifany'))

## 表达矩阵
log_msg('读取表达矩阵...')
mat <- fread(infile, skip = tb, sep = '\t', header = TRUE, data.table = FALSE,
             check.names = FALSE, quote = '"')
probe <- mat[[1]]; mat <- as.matrix(mat[, -1, drop = FALSE])
rownames(mat) <- probe
colnames(mat) <- gsub('^"|"$', '', colnames(mat))
log_msg('原始: ', nrow(mat), ' 探针 x ', ncol(mat), ' 样本; 范围 ',
        paste(round(range(mat, na.rm = TRUE), 2), collapse = ' ~ '))

if (max(mat, na.rm = TRUE) > 50) { mat[mat < 0] <- 0; mat <- log2(mat + 1) }

## 注释
log_msg('探针注释 (hgu133plus2.db)...')
anno <- suppressMessages(
  AnnotationDbi::select(hgu133plus2.db, keys = rownames(mat), keytype = 'PROBEID',
                        columns = c('SYMBOL', 'ALIAS')))
# 一个探针可能对应多行，取第一行
anno1 <- anno[!is.na(anno$SYMBOL) & !duplicated(anno$PROBEID), ]
mat <- mat[anno1$PROBEID, , drop = FALSE]
ord <- order(rowMeans(mat), decreasing = TRUE)
mat <- mat[ord, ]; anno1 <- anno1[ord, ]
keep <- !duplicated(anno1$SYMBOL)
mat <- mat[keep, , drop = FALSE]
rownames(mat) <- anno1$SYMBOL[keep]
log_msg('注释后基因数: ', nrow(mat))

q40 <- quantile(rowMeans(mat), 0.40)
mat <- mat[rowMeans(mat) > q40, , drop = FALSE]
log_msg('过滤后: ', nrow(mat), ' x ', ncol(mat))

stopifnot(all(pheno$gsm %in% colnames(mat)))
mat <- mat[, pheno$gsm, drop = FALSE]
rownames(pheno) <- pheno$gsm

saveRDS(mat, file.path(PROJ_ROOT, 'data/gse95233_expr.rds'))
saveRDS(pheno, file.path(PROJ_ROOT, 'data/gse95233_pheno.rds'))
log_msg('已保存')

## 检查 11 个目标基因是否都在
panel <- c('TYROBP','H3-3B','ITM2B','XPO7','AREL1','MCL1','UROD','SELL','MAU2','PTPRC','BICRAL')
cat('\n=== 目标基因可用性 ===\n')
for (g in panel) cat(sprintf('%-8s %s\n', g, ifelse(g %in% rownames(mat), 'OK', '缺失')))
