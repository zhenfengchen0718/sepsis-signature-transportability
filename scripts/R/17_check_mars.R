## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

## 1) Mars 分型各组的实际死亡率（用数据核对，而非凭记忆）
P1 <- readRDS(file.path(PROJ_ROOT, 'data/pheno.rds'))
d <- P1[!is.na(P1$mars) & !is.na(P1$death28), ]
cat('=== Mars 分型 vs 28天死亡（GSE65682）===\n')
tb <- table(d$mars, d$death28)
print(tb)
cat('\n各型死亡率:\n')
print(round(100 * prop.table(tb, 1)[, '1'], 1))
cat('\n各型 n:\n'); print(table(d$mars))

## 并看免疫相关（若 Mars1 最低，则符合"免疫麻痹"）
E <- readRDS(file.path(PROJ_ROOT, 'data/expr_raw.rds'))
ig <- intersect(c('TYROBP','PTPRC','SELL','HLA-DRA','CD74'), rownames(E))
cat('\n=== 免疫基因在各 Mars 型的平均表达 ===\n')
m <- sapply(split(d$gsm, d$mars), function(g) round(rowMeans(E[ig, g]), 2))
print(m)

## 2) 我们的 C3 与 Mars 各型的死亡率对照
clu <- readRDS(file.path(PROJ_ROOT, 'results/gse65682_cluster_res.rds'))
P1$cluster <- c(clu$clust_d, clu$clust_v)[P1$gsm]
dd <- P1[!is.na(P1$cluster) & !is.na(P1$death28), ]
cat('\n=== 我们的分型 vs 28天死亡 ===\n')
tb2 <- table(dd$cluster, dd$death28)
print(tb2)
print(round(100 * prop.table(tb2, 1)[, '1'], 1))
