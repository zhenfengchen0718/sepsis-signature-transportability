## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# ============================================================
# 11 第二外部队列 GSE57065（GPL570，82 例脓毒症休克 + 25 对照）
#   注意：无生存结局，只能验证与严重程度(SAPS II)及聚类结构的关系
# ============================================================
suppressMessages({
  library(data.table); library(hgu133plus2.db); library(AnnotationDbi)
  library(pROC); library(ggplot2); library(ConsensusClusterPlus)
})
set.seed(2026)
res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')
infile <- file.path(PROJ_ROOT, 'data/GSE57065_series_matrix.txt.gz')

## ---------- 1. 解析 ----------
hdr <- readLines(gzfile(infile), n = 400, warn = FALSE)
tb <- grep('^!series_matrix_table_begin', hdr)[1]
getv <- function(key) {
  i <- grep(key, hdr)
  if (!length(i)) return(NULL)
  gsub('^"|"$', '', strsplit(hdr[i[1]], '\t')[[1]][-1])
}
gsm <- getv('^!Sample_geo_accession')
P <- data.frame(gsm = gsm, title = getv('^!Sample_title'),
                source = getv('^!Sample_source_name_ch1'), stringsAsFactors = FALSE)
for (i in grep('^!Sample_characteristics_ch1', hdr)) {
  v <- gsub('^"|"$', '', strsplit(hdr[i], '\t')[[1]][-1])
  k <- sub(':.*$', '', v[1]); val <- sub('^[^:]*:\\s*', '', v)
  val[val %in% c('NA', '', 'sapsii: NA', 'collection time: ')] <- NA
  P[[k]] <- val
}
names(P)[names(P) == 'collection time'] <- 'timepoint'
P$group <- ifelse(grepl('^Temoin', P$source, ignore.case = TRUE), 'Control', 'Septic')
P$timepoint <- gsub('^collection time: ', '', P$timepoint)
P$saps <- ifelse(grepl('High', P$sapsii), 'High', ifelse(grepl('Low', P$sapsii), 'Low', NA))
cat('样本:', nrow(P), ' 组别:\n'); print(table(P$group))
cat('时间点:\n'); print(table(P$timepoint, P$group, useNA = 'ifany'))
cat('SAPSII:\n'); print(table(P$saps, P$group, useNA = 'ifany'))

mat <- fread(infile, skip = tb, sep = '\t', header = TRUE, data.table = FALSE,
             check.names = FALSE, quote = '"')
probe <- mat[[1]]; mat <- as.matrix(mat[, -1, drop = FALSE])
rownames(mat) <- probe; colnames(mat) <- gsub('^"|"$', '', colnames(mat))
cat('\n原始:', nrow(mat), 'x', ncol(mat), ' 范围', paste(round(range(mat, na.rm = TRUE), 2), collapse = ' ~ '), '\n')
if (max(mat, na.rm = TRUE) > 50) { mat[mat < 0] <- 0; mat <- log2(mat + 1) }

anno <- suppressMessages(AnnotationDbi::select(hgu133plus2.db, keys = rownames(mat),
            keytype = 'PROBEID', columns = c('SYMBOL', 'ALIAS')))
anno <- anno[!is.na(anno$SYMBOL) & !duplicated(anno$PROBEID), ]
mat <- mat[anno$PROBEID, , drop = FALSE]
od <- order(rowMeans(mat), decreasing = TRUE); mat <- mat[od, ]; anno <- anno[od, ]
kp <- !duplicated(anno$SYMBOL)
mat <- mat[kp, , drop = FALSE]; rownames(mat) <- anno$SYMBOL[kp]
mat <- mat[, P$gsm, drop = FALSE]
cat('注释后基因:', nrow(mat), '\n')
saveRDS(mat, file.path(PROJ_ROOT, 'data/gse57065_expr.rds'))
saveRDS(P, file.path(PROJ_ROOT, 'data/gse57065_pheno.rds'))

## ---------- 2. 打分 ----------
panel <- c('TYROBP','H3-3B','ITM2B','XPO7','AREL1','MCL1','UROD','SELL','MAU2','PTPRC','BICRAL')
coefs <- c(TYROBP=-6.23314, `H3-3B`=-3.27316, ITM2B=-1.82050, XPO7=1.65687,
           AREL1=1.61023, MCL1=-1.49650, UROD=1.07172, SELL=1.05350,
           MAU2=-1.04686, PTPRC=-0.68524, BICRAL=-0.31430)[panel]
b0 <- 123.65939
P$prob <- as.numeric(1/(1+exp(-(b0 + colSums(coefs * mat[panel, , drop = FALSE])))))
Ez <- t(scale(t(mat[panel, , drop = FALSE])))
P$score_z <- as.numeric(colSums(coefs * Ez))

cat('\n=== 得分（z）按组 ===\n')
print(round(do.call(rbind, lapply(split(P$score_z, P$group),
      function(x) quantile(x, c(0,.25,.5,.75,1)))), 2))

## ---------- 3. 与 SAPS II 严重程度 ----------
s <- P[P$group == 'Septic' & !is.na(P$saps), ]
cat('\n脓毒症且有 SAPSII 的样本:', nrow(s), '\n')
ro_s <- roc(as.integer(s$saps == 'High'), s$score_z, quiet = TRUE, direction = '<')
cat(sprintf('得分区分 SAPSII-High vs Low 的 AUC = %.3f\n', as.numeric(auc(ro_s))))

## 只用 H0（每患者一例，避免重复测量）
s0 <- s[s$timepoint == '0 hr', ]
if (nrow(s0) >= 20) {
  ro0 <- roc(as.integer(s0$saps == 'High'), s0$score_z, quiet = TRUE, direction = '<')
  cat(sprintf('仅 H0 基线 (n=%d) AUC = %.3f\n', nrow(s0), as.numeric(auc(ro0))))
}
cat('\n=== 得分（z）按时间点（脓毒症）===\n')
print(round(tapply(P$score_z[P$group=='Septic'], P$timepoint[P$group=='Septic'], median, na.rm=TRUE), 2))

## ---------- 4. 外部队列内聚类 ----------
idx <- which(P$group == 'Septic')
X <- mat[, idx]
v <- apply(X, 1, sd)
Xh <- X[order(v, decreasing = TRUE)[1:2000], ]
cc <- ConsensusClusterPlus(Xh, maxK = 5, reps = 200, pItem = 0.8, pFeature = 1,
                           clusterAlg = 'km', distance = 'euclidean',
                           title = file.path(fig_dir, 'gse57065_consensus'),
                           plot = 'png', verbose = FALSE, seed = 123)
cl <- paste0('G', as.integer(cc[[4]]$consensusClass)); names(cl) <- colnames(X)
P$ext_cluster <- NA
P$ext_cluster[idx] <- cl[P$gsm[idx]]

d <- P[!is.na(P$ext_cluster), ]
cat('\n=== 聚类 x 时间点（关键质控：排除时间点混杂）===\n')
print(table(d$ext_cluster, d$timepoint, useNA = 'ifany'))
cat('\n=== 聚类 x 患者数 ===\n')
d$patient <- trimws(sub(',.*$', '', d$source))
print(table(d$ext_cluster, d$patient))
cat('\n=== 各聚类 (n / SAPSII-High 比例 / 得分中位数) ===\n')
for (g in sort(unique(d$ext_cluster))) {
  dd <- d[d$ext_cluster == g, ]
  hi <- mean(dd$saps == 'High', na.rm = TRUE)
  cat(sprintf('%s  n=%2d  SAPSII-High=%.0f%%  得分中位数=%.2f\n',
              g, nrow(dd), 100*hi, median(dd$score_z)))
}
kw <- kruskal.test(d$score_z ~ factor(d$ext_cluster))
cat(sprintf('聚类间得分差异 Kruskal-Wallis p = %.4f\n', kw$p.value))

## 最"重"的聚类（SAPSII-High 比例最高）
agg <- do.call(rbind, lapply(sort(unique(d$ext_cluster)), function(g) {
  dd <- d[d$ext_cluster == g, ]
  data.frame(cluster = g, n = nrow(dd), hi = mean(dd$saps == 'High', na.rm = TRUE))
}))
worst <- agg$cluster[which.max(agg$hi)]
ro_c <- roc(as.integer(d$ext_cluster == worst), d$score_z, quiet = TRUE, direction = '<')
cat(sprintf('识别最重聚类 %s 的 AUC = %.3f\n', worst, as.numeric(auc(ro_c))))

## 干净分析：只用 H0（每位患者一例，排除时间点混杂）
d0 <- d[d$timepoint == '0 hr', ]
cat(sprintf('\n--- 仅 H0 基线 (n=%d) ---\n', nrow(d0)))
cat('各聚类分布:\n'); print(table(d0$ext_cluster))
if (length(unique(d0$ext_cluster)) >= 2) {
  ro_c0 <- roc(as.integer(d0$ext_cluster == worst), d0$score_z, quiet = TRUE, direction = '<')
  cat(sprintf('H0 内识别 %s 的 AUC = %.3f\n', worst, as.numeric(auc(ro_c0))))
} else ro_c0 <- NULL
if (sum(!is.na(d0$saps)) >= 10) {
  ro_s0 <- roc(as.integer(d0$saps == 'High'), d0$score_z, quiet = TRUE, direction = '<')
  cat(sprintf('H0 内区分 SAPSII-High 的 AUC = %.3f\n', as.numeric(auc(ro_s0))))
}

## ---------- 5. 图 ----------
p1 <- ggplot(P, aes(x = group, y = score_z, fill = group)) +
  geom_boxplot(alpha = .8, outlier.size = .6) +
  scale_fill_manual(values = c(Control = 'grey60', Septic = '#E64B35')) +
  labs(x = NULL, y = '11 基因风险得分 (z)', title = 'GSE57065：对照 vs 脓毒症休克') +
  theme_bw(base_size = 12) + theme(legend.position = 'none')
ggsave(file.path(fig_dir, 'gse57065_score_by_group.png'), p1, width = 5, height = 4.4, dpi = 200)

p2 <- ggplot(P[P$group == 'Septic' & !is.na(P$saps), ],
             aes(x = saps, y = score_z, fill = saps)) +
  geom_boxplot(alpha = .8, outlier.size = .6) +
  geom_jitter(width = .1, size = .8, alpha = .5) +
  scale_fill_manual(values = c(Low = '#4DBBD5', High = '#E64B35')) +
  labs(x = 'SAPS II 分层', y = '11 基因风险得分 (z)',
       title = sprintf('GSE57065：与严重程度（AUC %.2f）', as.numeric(auc(ro_s)))) +
  theme_bw(base_size = 12) + theme(legend.position = 'none')
ggsave(file.path(fig_dir, 'gse57065_score_by_sapsii.png'), p2, width = 5, height = 4.4, dpi = 200)

## ---------- 6. 汇总 ----------
lines <- c(
  '外部验证 GSE57065（GPL570, 82 例脓毒症休克 + 25 对照）',
  '模型来自 GSE65682（HG-U219），未重新训练',
  '注意：该队列无生存结局，只能验证与严重程度的关系',
  '=====================================================',
  sprintf('对照 n=%d, 脓毒症 n=%d（28 患者 x H0/H24/H48）',
          sum(P$group=='Control'), sum(P$group=='Septic')),
  '',
  '得分(z) 中位数：',
  sprintf('  对照 %.2f, 脓毒症 %.2f', median(P$score_z[P$group=='Control']),
          median(P$score_z[P$group=='Septic'])),
  sprintf('  对照 vs 脓毒症 Wilcoxon p = %.3g',
          wilcox.test(P$score_z[P$group=='Control'], P$score_z[P$group=='Septic'])$p.value),
  '',
  sprintf('区分 SAPSII-High vs Low: AUC = %.3f (n=%d)', as.numeric(auc(ro_s)), nrow(s)),
  sprintf('外部聚类: %s', paste(sprintf('%s(n=%d, High=%.0f%%)', agg$cluster, agg$n, 100*agg$hi), collapse = '  ')),
  sprintf('聚类间得分 Kruskal-Wallis p = %.4f', kw$p.value),
  sprintf('识别最重聚类 %s 的 AUC = %.3f', worst, as.numeric(auc(ro_c)))
)
writeLines(lines, file.path(PROJ_ROOT, 'results/gse57065_external_validation.txt'))
saveRDS(P, file.path(PROJ_ROOT, 'results/gse57065_scores.rds'))
cat('\n'); cat(paste(lines, collapse = '\n'), '\n')
cat('\n[完成] GSE57065 验证\n')
