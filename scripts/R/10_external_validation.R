## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# ============================================================
# 10 外部验证：把 GSE65682 训练的 11 基因模型原样套用到 GSE95233
#   注意：跨平台(HG-U219 -> HG-U133Plus2)，模型系数不重新训练
# ============================================================
suppressMessages({
  library(pROC); library(survival); library(survminer); library(ggplot2)
  library(ConsensusClusterPlus); library(IOBR)
})
set.seed(2026)
res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')

E <- readRDS(file.path(PROJ_ROOT, 'data/gse95233_expr.rds'))
P <- readRDS(file.path(PROJ_ROOT, 'data/gse95233_pheno.rds'))
panel <- c('TYROBP','H3-3B','ITM2B','XPO7','AREL1','MCL1','UROD','SELL','MAU2','PTPRC','BICRAL')
stopifnot(all(panel %in% rownames(E)))

coefs <- c(TYROBP = -6.23314, `H3-3B` = -3.27316, ITM2B = -1.82050, XPO7 = 1.65687,
           AREL1 = 1.61023, MCL1 = -1.49650, UROD = 1.07172, SELL = 1.05350,
           MAU2 = -1.04686, PTPRC = -0.68524, BICRAL = -0.31430)
b0 <- 123.65939
coefs <- coefs[panel]

## ---------- 0. 跨平台可比性检查 ----------
tr <- readRDS(file.path(PROJ_ROOT, 'data/expr_raw.rds'))
cmp <- data.frame(gene = panel,
                  GSE65682 = round(rowMeans(tr[panel, ]), 2),
                  GSE95233 = round(rowMeans(E[panel, ]), 2))
cat('=== 两平台表达量对比（log2）===\n'); print(cmp, row.names = FALSE)

## ---------- 1. 打分 ----------
## (a) 原样套用（不做任何调整）
logit <- as.numeric(b0 + colSums(coefs * E[panel, , drop = FALSE]))
prob  <- 1 / (1 + exp(-logit))

## (b) 队列内基因 z 标准化（消除跨平台偏移，签名迁移的标准做法）
Ez <- t(scale(t(E[panel, , drop = FALSE])))
score_z <- as.numeric(colSums(coefs * Ez))     # 相对风险得分（无截距，用于判别力评价）

P$logit <- logit; P$prob <- prob; P$score_z <- score_z
P$group <- ifelse(is.na(P$survival), 'Control',
                  ifelse(P$survival == 'Non Survivor', 'NonSurvivor', 'Survivor'))

cat('\n=== 各组 P(C3) 分布（原样套用）===\n')
print(do.call(rbind, lapply(split(P$prob, P$group), function(x) round(quantile(x, c(0, .25, .5, .75, 1)), 3))))
cat('\n=== 各组 z 得分分布 ===\n')
print(do.call(rbind, lapply(split(P$score_z, P$group), function(x) round(quantile(x, c(0, .25, .5, .75, 1)), 3))))

## 采用训练集切点 0.232
P$predC3 <- ifelse(P$prob > 0.232, 'C3', 'other')

## ---------- 2. 生存（二分类结局）关联 ----------
eval_set <- function(idx, label) {
  d <- P[idx, ]
  d <- d[!is.na(d$survival), ]
  if (nrow(d) < 20) return(NULL)
  y <- as.integer(d$survival == 'Non Survivor')

  ro  <- roc(y, d$prob,    quiet = TRUE, direction = '<')
  roz <- roc(y, d$score_z, quiet = TRUE, direction = '<')
  acc <- as.numeric(auc(ro)); accz <- as.numeric(auc(roz))

  m  <- glm(y ~ prob,    data = d, family = binomial)
  mz <- glm(y ~ score_z, data = d, family = binomial)

  tb <- table(d$predC3, y)
  ft <- tryCatch(fisher.test(tb), error = function(e) NULL)

  cat(sprintf('\n--- %s (n=%d, 死亡 %d) ---\n', label, nrow(d), sum(y)))
  cat(sprintf('原样套用  AUC = %.3f (95%%CI %.3f-%.3f)\n', acc,
              as.numeric(ci.auc(ro))[1], as.numeric(ci.auc(ro))[3]))
  cat(sprintf('z 标准化  AUC = %.3f (95%%CI %.3f-%.3f)\n', accz,
              as.numeric(ci.auc(roz))[1], as.numeric(ci.auc(roz))[3]))
  cat(sprintf('每升高 1 个 z 单位 OR = %.3f (p=%.3g)\n',
              exp(coef(mz)[2]), summary(mz)$coefficients[2, 4]))
  cat('预测分型(用训练集切点) x 死亡:\n'); print(tb)
  mort_c3 <- tb['C3', '1'] / sum(tb['C3', ])
  mort_ot <- tb['other', '1'] / sum(tb['other', ])
  cat(sprintf('死亡率: 预测C3 = %.1f%% (n=%d), 其余 = %.1f%% (n=%d)',
              100 * mort_c3, sum(tb['C3', ]), 100 * mort_ot, sum(tb['other', ])))
  if (!is.null(ft)) cat(sprintf(', Fisher p = %.4f\n', ft$p.value)) else cat('\n')
  list(auc = acc, aucz = accz, roc = ro, roz = roz, n = nrow(d), tb = tb)
}

r_all <- eval_set(which(P$group != 'Control'), '全部脓毒症样本(含各时间点)')
r_d01 <- eval_set(which(P$group != 'Control' & P$timepoint == 'D01'), 'D01 基线样本')

## ---------- 3. 与对照比较 ----------
cat('\n=== 得分：对照 vs 脓毒症（中位数）===\n')
print(round(tapply(P$score_z, P$group, median), 3))
wt <- suppressWarnings(wilcox.test(P$score_z[P$group == 'Control'], P$score_z[P$group != 'Control']))
cat(sprintf('Wilcoxon p = %.4g\n', wt$p.value))

## ---------- 4. 外部队列内重新聚类，检验 score 能否找出最差亚型 ----------
cat('\n=== 外部队列内无监督聚类 (k=4) ===\n')
septic_idx <- which(P$group != 'Control')
X <- E[, septic_idx]
v <- apply(X, 1, sd)
Xh <- X[order(v, decreasing = TRUE)[1:2000], ]
## ConsensusClusterPlus 要求：行=基因，列=样本
cc <- ConsensusClusterPlus(Xh, maxK = 5, reps = 200, pItem = 0.8, pFeature = 1,
                           clusterAlg = 'km', distance = 'euclidean',
                           title = file.path(fig_dir, 'gse95233_consensus'),
                           plot = 'png', verbose = FALSE, seed = 123)
k <- 4
cl <- cc[[k]]$consensusClass
cl <- paste0('E', as.integer(cl))
names(cl) <- colnames(Xh)
P$ext_cluster <- NA
P$ext_cluster[septic_idx] <- cl[P$gsm[septic_idx]]
stopifnot(sum(!is.na(P$ext_cluster)) == length(septic_idx))
cat('聚类样本数:', length(cl), ' 已标注:', sum(!is.na(P$ext_cluster)), '\n')

d <- P[septic_idx, ]
d <- d[!is.na(d$survival), ]
d$dead <- as.integer(d$survival == 'Non Survivor')
agg <- aggregate(cbind(n = rep(1, nrow(d)), dead = d$dead), by = list(cluster = d$ext_cluster), sum)
agg$mort <- round(100 * agg$dead / agg$n, 1)
agg <- agg[order(-agg$mort), ]
cat('\n各聚类死亡率:\n'); print(agg, row.names = FALSE)

worst <- agg$cluster[1]
y_worst <- as.integer(!is.na(d$ext_cluster) & d$ext_cluster == worst)
ro2  <- roc(y_worst, d$score_z, quiet = TRUE, direction = '<')
ro2r <- roc(y_worst, d$prob, quiet = TRUE, direction = '<')
cat(sprintf('\n11 基因得分识别"最差聚类 %s" 的 AUC: z 标准化 %.3f, 原样 %.3f\n',
            worst, as.numeric(auc(ro2)), as.numeric(auc(ro2r))))

## 各聚类间得分是否有整体差异
kw <- kruskal.test(d$score_z ~ factor(d$ext_cluster))
cat(sprintf('四个聚类间得分差异 Kruskal-Wallis p = %.4f\n', kw$p.value))
cat('\n各聚类得分中位数:\n'); print(round(tapply(d$score_z, d$ext_cluster, median), 2))

## 逐基因方向一致性：非存活者 vs 存活者
cat('\n=== 各基因在非存活者中的方向（应与训练集一致）===\n')
for (g in panel) {
  a <- E[g, P$gsm[P$group == 'NonSurvivor' & !is.na(P$group)]]
  b <- E[g, P$gsm[P$group == 'Survivor' & !is.na(P$group)]]
  a <- E[g, P$survival %in% 'Non Survivor']; b <- E[g, P$survival %in% 'Survivor']
  dd <- mean(a, na.rm = TRUE) - mean(b, na.rm = TRUE)
  cat(sprintf('%-8s 系数 %+6.2f  非存活-存活 = %+5.2f  %s\n', g, coefs[g], dd,
              ifelse(sign(dd) == sign(coefs[g]), '一致', '相反')))
}

## ---------- 5. 图 ----------
p1 <- ggplot(P[P$group != 'Control', ], aes(x = group, y = score_z, fill = group)) +
  geom_boxplot(alpha = .8, outlier.size = .6) +
  geom_jitter(width = .12, size = .5, alpha = .4) +
  scale_fill_manual(values = c('Survivor' = '#4DBBD5', 'NonSurvivor' = '#E64B35')) +
  labs(x = NULL, y = '11 基因风险得分 (z)', title = 'GSE95233 外部验证：得分与结局') +
  theme_bw(base_size = 12) + theme(legend.position = 'none')
ggsave(file.path(fig_dir, 'gse95233_score_by_outcome.png'), p1, width = 5, height = 4.5, dpi = 200)

roc_df <- data.frame(fpr = 1 - r_d01$roz$specificities, tpr = r_d01$roz$sensitivities)
p2 <- ggplot(roc_df, aes(fpr, tpr)) + geom_line(color = '#00A087', linewidth = 1) +
  geom_abline(linetype = 'dashed', color = 'grey60') +
  annotate('text', x = .55, y = .15, size = 5,
           label = sprintf('AUC = %.3f', r_d01$aucz)) +
  labs(x = '1 - 特异度', y = '敏感度', title = '外部验证（D01 基线）：预测死亡') +
  theme_bw(base_size = 12)
ggsave(file.path(fig_dir, 'gse95233_ROC.png'), p2, width = 5, height = 4.5, dpi = 200)

## ---------- 6. 汇总 ----------
sink(file.path(res_dir, 'gse95233_external_validation.txt'))
cat('===== 外部验证 GSE95233 =====\n')
cat('平台: GPL570 (HG-U133 Plus 2.0)，模型来自 GPL13667 (HG-U219)，未重新训练\n\n')
cat('样本: 对照 22, 脓毒症 102 (存活 68 / 死亡 34)\n\n')
cat('两平台表达量:\n'); print(cmp, row.names = FALSE)
cat('\n各组 z 得分分布:\n')
print(do.call(rbind, lapply(split(P$score_z, P$group), function(x) round(quantile(x, c(0, .25, .5, .75, 1)), 3))))
cat(sprintf('\nD01 基线: 原样 AUC=%.3f, z 标准化 AUC=%.3f, n=%d\n', r_d01$auc, r_d01$aucz, r_d01$n))
cat(sprintf('全部脓毒症: 原样 AUC=%.3f, z 标准化 AUC=%.3f, n=%d\n', r_all$auc, r_all$aucz, r_all$n))
cat('\nD01 预测分型 x 死亡:\n'); print(r_d01$tb)
cat('\n外部聚类:\n'); print(agg, row.names = FALSE)
cat(sprintf('\n识别最差聚类 %s 的 AUC: z=%.3f, raw=%.3f\n', worst,
            as.numeric(auc(ro2)), as.numeric(auc(ro2r))))
sink()

saveRDS(P, file.path(res_dir, 'gse95233_scores.rds'))
cat('\n[完成] 外部验证\n')
