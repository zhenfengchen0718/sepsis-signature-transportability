## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# ============================================================
# 12 重校准与模型更新
#   A. 只调截距/斜率（recalibration）-> 改善校准，AUC 理论上不变
#   B. 同 11 基因重估权重（model updating，5折CV）-> 看这 11 个基因的上限
#   C. 用两组外部队列合并重估 -> 看能否接近 0.75
# ============================================================
suppressMessages({
  library(pROC); library(ggplot2); library(glmnet); library(logistf)
})
set.seed(2026)
res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')

panel <- c('TYROBP','H3-3B','ITM2B','XPO7','AREL1','MCL1','UROD','SELL','MAU2','PTPRC','BICRAL')

## ---------- 工具函数 ----------
brier <- function(y, p) mean((y - p)^2)
report <- function(tag, y, lp, label) {
  ro <- roc(y, lp, quiet = TRUE, direction = '<')
  a0 <- as.numeric(auc(ro))
  # 重校准：ln(p/(1-p)) = a + b * lp
  m <- suppressWarnings(glm(y ~ lp, family = binomial))
  a <- coef(m)[1]; b <- coef(m)[2]
  p_raw  <- 1/(1+exp(-lp))
  p_cal  <- 1/(1+exp(-(a + b * lp)))
  ro2 <- roc(y, p_cal, quiet = TRUE, direction = '<')
  a1 <- as.numeric(auc(ro2))
  # 仅调截距
  m_off <- suppressWarnings(glm(y ~ offset(lp), family = binomial))
  p_off <- 1/(1+exp(-(coef(m_off)[1] + lp)))
  cat(sprintf('\n=== %s (%s, n=%d, 事件=%d) ===\n', label, tag, length(y), sum(y)))
  cat(sprintf('  原始      AUC=%.4f  Brier=%.4f\n', a0, brier(y, p_raw)))
  cat(sprintf('  重校准    AUC=%.4f  Brier=%.4f  (斜率 b=%.3f, 截距 a=%+.3f)\n', a1, brier(y, p_cal), b, a))
  cat(sprintf('  仅调截距  Brier=%.4f  (偏移 %+.3f)\n', brier(y, p_off), coef(m_off)[1]))
  roi <- roc(y, p_raw, quiet = TRUE, direction = '<')
  invisible(list(auc0 = a0, auc1 = a1, b = b, a = a, roc = roi,
                 brier0 = brier(y, p_raw), brier1 = brier(y, p_cal)))
}

## ============================================================
## A. GSE95233（结局：院内死亡）
## ============================================================
P <- readRDS(file.path(res_dir, 'gse95233_scores.rds'))
P$y <- as.integer(P$survival == 'Non Survivor')
d  <- P[!is.na(P$y), ]
d01 <- d[d$timepoint == 'D01', ]

rA <- report('全部', d$y, d$score_z, 'GSE95233 死亡')
rA0 <- report('D01', d01$y, d01$score_z, 'GSE95233 死亡')

## 校准曲线（十分位）
cal_plot <- function(y, lp, title, file) {
  m <- glm(y ~ lp, family = binomial)
  p <- 1/(1+exp(-(coef(m)[1] + coef(m)[2]*lp)))
  q <- cut(p, breaks = unique(quantile(p, probs = seq(0,1,0.2))), include.lowest = TRUE)
  agg <- data.frame(q = q, p = p, y = y) |>
    (\(x) aggregate(cbind(obs = y, pred = p) ~ q, data = x, FUN = mean))()
  g <- ggplot(agg, aes(pred, obs)) +
    geom_point(size = 3, color = '#E64B35') + geom_line(color = '#E64B35') +
    geom_abline(linetype = 'dashed', color = 'grey50') +
    coord_cartesian(0:1, 0:1) +
    labs(x = '预测死亡概率', y = '实际死亡率', title = title) +
    theme_bw(base_size = 12)
  ggsave(file, g, width = 4.8, height = 4.4, dpi = 200)
}
cal_plot(d$y, d$score_z, 'GSE95233 重校准后校准曲线', file.path(fig_dir, 'gse95233_calibration.png'))

## ============================================================
## B. 用同样 11 个基因重估权重（5 折 CV），看这组基因的上限
## ============================================================
E <- readRDS(file.path(PROJ_ROOT, 'data/gse95233_expr.rds'))
set.seed(1)
X <- t(E[panel, d$gsm])          # 自己标准化，避免平台尺度问题
X <- scale(X)
y <- d$y
fold <- integer(nrow(X))
for (k in 0:1) { i <- which(y == k); fold[i] <- sample(rep(1:5, length.out = length(i))) }

cv_auc <- numeric(5)
for (f in 1:5) {
  tr <- fold != f; te <- fold == f
  m <- cv.glmnet(X[tr, ], y[tr], family = 'binomial', alpha = 0,
                 lambda = exp(seq(-4, 0, length.out = 30)))
  pr <- as.numeric(predict(m, newx = X[te, ], s = 'lambda.min', type = 'response'))
  cv_auc[f] <- as.numeric(auc(roc(y[te], pr, quiet = TRUE, direction = '<')))
}
cat(sprintf('\n[B] 同 11 基因重估权重：5 折 CV AUC = %.4f ± %.4f\n',
            mean(cv_auc), sd(cv_auc)))

## 全数据重估（仅用于看权重变化方向，不用于报告性能）
m_full <- cv.glmnet(X, y, family = 'binomial', alpha = 0, lambda = exp(seq(-4, 0, length.out = 30)))
w_new <- as.matrix(coef(m_full, s = 'lambda.min'))[-1, 1]
names(w_new) <- panel
cat('重估权重（外部数据）：\n'); print(round(w_new, 3))

## ============================================================
## C. GSE57065（结局：SAPS II High）
## ============================================================
P2 <- readRDS(file.path(res_dir, 'gse57065_scores.rds'))
P2$y <- as.integer(P2$saps == 'High')
d2 <- P2[!is.na(P2$y), ]
rC <- report('全部', d2$y, d2$score_z, 'GSE57065 SAPS-High')
d2h0 <- d2[d2$timepoint == '0 hr', ]
rC0 <- report('H0', d2h0$y, d2h0$score_z, 'GSE57065 SAPS-High')

## ============================================================
## D. 汇总
## ============================================================
lines <- c(
  '重校准与模型更新结果',
  '=====================',
  '',
  '核心结论：只调截距/斜率不会改变 AUC（单调变换不变性），',
  '它改善的是校准度（Brier、校准斜率）。',
  '',
  sprintf('GSE95233 全部 : 原始AUC=%.4f -> 重校准后AUC=%.4f, Brier %.4f -> %.4f, 校准斜率=%.3f',
          rA$auc0, rA$auc1, rA$brier0, rA$brier1, rA$b),
  sprintf('GSE95233 D01  : 原始AUC=%.4f -> 重校准后AUC=%.4f, Brier %.4f -> %.4f, 校准斜率=%.3f',
          rA0$auc0, rA0$auc1, rA0$brier0, rA0$brier1, rA0$b),
  sprintf('GSE57065 全部 : 原始AUC=%.4f -> 重校准后AUC=%.4f, 校准斜率=%.3f',
          rC$auc0, rC$auc1, rC$b),
  sprintf('GSE57065 H0   : 原始AUC=%.4f -> 重校准后AUC=%.4f, 校准斜率=%.3f',
          rC0$auc0, rC0$auc1, rC0$b),
  '',
  sprintf('同 11 基因在 GSE95233 内重估权重（5折CV）AUC = %.4f ± %.4f',
          mean(cv_auc), sd(cv_auc)),
  '=> 这 11 个基因在该队列的判别上限就大致在此，',
  '   想要 0.75+ 必须换基因或扩基因，而不是调校准。'
)
writeLines(lines, file.path(res_dir, 'recalibration_result.txt'))
cat('\n'); cat(paste(lines, collapse = '\n'), '\n')

saveRDS(list(gse95233 = rA, gse95233_d01 = rA0, gse57065 = rC,
             cv_auc = cv_auc, w_new = w_new),
        file.path(res_dir, 'recalibration_res.rds'))
cat('\n[完成] 重校准分析\n')
