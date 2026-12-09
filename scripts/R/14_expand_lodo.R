## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# ============================================================
# 14 扩基因 panel：三队列合并 + 留一队列交叉验证(LODO)
#   发现集：GSE65682(28天死亡) + GSE95233(院内死亡)
#   纯外部：GSE57065（只有 SAPS II，不参与训练）
#   关键：用 LODO 选基因数，避免单队列内部 CV 的乐观偏倚
# ============================================================
suppressMessages({
  library(glmnet); library(pROC); library(ggplot2); library(data.table)
})
set.seed(2026)
res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')

E1 <- readRDS(file.path(PROJ_ROOT, 'data/expr_raw.rds'))          # GSE65682
P1 <- readRDS(file.path(PROJ_ROOT, 'data/pheno.rds'))
E2 <- readRDS(file.path(PROJ_ROOT, 'data/gse95233_expr.rds'))     # GSE95233
P2 <- readRDS(file.path(PROJ_ROOT, 'data/gse95233_pheno.rds'))
E3 <- readRDS(file.path(PROJ_ROOT, 'data/gse57065_expr.rds'))     # GSE57065
P3 <- readRDS(file.path(PROJ_ROOT, 'data/gse57065_pheno.rds'))

cat('原始基因数: GSE65682', nrow(E1), '| GSE95233', nrow(E2), '| GSE57065', nrow(E3), '\n')
genes <- Reduce(intersect, list(rownames(E1), rownames(E2), rownames(E3)))
cat('三队列共同基因:', length(genes), '\n')

## ---------- 标签 ----------
P1$y <- as.numeric(P1$death28)
P2$y <- ifelse(P2$survival == 'Non Survivor', 1,
               ifelse(P2$survival == 'Survivor', 0, NA))
P3$y <- NA   # 无结局
P3$sev <- ifelse(grepl('High', P3$sapsii), 1, ifelse(grepl('Low', P3$sapsii), 0, NA))

## ---------- 各队列内基因 z 标准化（无监督，不用结局信息）----------
zscore_cohort <- function(E, gs) {
  E <- E[genes, gs, drop = FALSE]
  t(scale(t(E)))
}
Z1 <- zscore_cohort(E1, P1$gsm); Z2 <- zscore_cohort(E2, P2$gsm); Z3 <- zscore_cohort(E3, P3$gsm)
cat('标准化后维度:', paste(dim(Z1), collapse='x'), '|', paste(dim(Z2), collapse='x'),
    '|', paste(dim(Z3), collapse='x'), '\n')

## ---------- 组装训练数据 ----------
mk <- function(Z, P) {
  ok <- !is.na(P$y)
  list(x = t(Z[, P$gsm[ok], drop = FALSE]), y = P$y[ok],
       cohort = rep(deparse(substitute(P)), sum(ok)))
}
D1 <- list(x = t(Z1[, P1$gsm[!is.na(P1$y)]]), y = P1$y[!is.na(P1$y)])
D2 <- list(x = t(Z2[, P2$gsm[!is.na(P2$y)]]), y = P2$y[!is.na(P2$y)])
cat('GSE65682 训练样本:', nrow(D1$x), ' 事件:', sum(D1$y), '\n')
cat('GSE95233 训练样本:', nrow(D2$x), ' 事件:', sum(D2$y), '\n')

## ---------- 方差预筛（合并后）----------
allx <- rbind(D1$x, D2$x)
v <- apply(allx, 2, sd)
keep <- names(sort(v, decreasing = TRUE))[1:min(4000, length(v))]
cat('方差预筛后基因:', length(keep), '\n')

## ---------- LODO：留一队列验证 ----------
run_lodo <- function(train, test, sizes = c(10,15,20,25,30,40,50)) {
  Xtr <- train$x[, keep]; Xte <- test$x[, keep]
  res <- data.frame()
  for (K in sizes) {
    set.seed(1)
    foldid <- integer(nrow(Xtr))
    for (k in 0:1) { i <- which(train$y == k); foldid[i] <- sample(rep(1:5, length.out = length(i))) }
    cv <- cv.glmnet(Xtr, train$y, family = 'binomial', alpha = 1,
                    foldid = foldid, type.measure = 'auc')
    nz <- sapply(cv$lambda, function(l) {
      m <- as.matrix(coef(cv, s = l)); sum(m[-1, 1] != 0) })
    i <- which.min(abs(nz - K))
    pr <- as.numeric(predict(cv, newx = Xte, s = cv$lambda[i], type = 'response'))
    a <- as.numeric(auc(roc(test$y, pr, quiet = TRUE, direction = '<')))
    res <- rbind(res, data.frame(K_target = K, K_actual = nz[i], auc = a))
  }
  res
}

cat('\n=== LODO: 训练 GSE65682 -> 测试 GSE95233 ===\n')
l1 <- run_lodo(D1, D2); print(l1)
cat('\n=== LODO: 训练 GSE95233 -> 测试 GSE65682 ===\n')
l2 <- run_lodo(D2, D1); print(l2)

write.csv(rbind(cbind(direction = '65682->95233', l1),
                cbind(direction = '95233->65682', l2)),
          file.path(res_dir, 'expanded_panel_lodo.csv'), row.names = FALSE)

## 汇总图
pl <- rbind(cbind(dir = '训练65682→验证95233', l1), cbind(dir = '训练95233→验证65682', l2))
p <- ggplot(pl, aes(K_target, auc, color = dir)) +
  geom_line(linewidth = 1) + geom_point(size = 2.5) +
  scale_x_continuous(breaks = c(10,15,20,25,30,40,50)) +
  labs(x = 'panel 基因数', y = '留一队列 AUC', color = NULL,
       title = '跨队列验证：基因数 vs 判别力') +
  theme_bw(base_size = 12) + theme(legend.position = 'bottom')
ggsave(file.path(fig_dir, 'expanded_panel_lodo.png'), p, width = 6.5, height = 4.8, dpi = 200)
cat('\n[完成] LODO 扫描\n')
