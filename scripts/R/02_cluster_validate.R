## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# ============================================================
# 02 主流程：共识聚类 -> 独立队列验证 -> 预后关联 -> 免疫浸润 -> 富集
#     输入: data/expr_raw.rds, data/pheno.rds
# ============================================================
suppressMessages({
  library(ConsensusClusterPlus); library(survival); library(survminer)
  library(limma); library(IOBR); library(clusterProfiler); library(org.Hs.eg.db)
  library(ggplot2); library(pheatmap)
})

set.seed(123)
res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

args <- commandArgs(trailingOnly = TRUE)
expr_p  <- if (length(args) >= 1) args[1] else file.path(PROJ_ROOT, 'data/expr_raw.rds')
pheno_p <- if (length(args) >= 2) args[2] else file.path(PROJ_ROOT, 'data/pheno.rds')
tag     <- if (length(args) >= 3) args[3] else 'gse65682'

expr  <- readRDS(expr_p)
pheno <- readRDS(pheno_p)
cat('输入矩阵:', nrow(expr), '基因 x', ncol(expr), '样本\n')

## ---------- 1. 划分队列 ----------
disc_idx <- which(pheno$cohort == 'discovery')
vali_idx <- which(pheno$cohort == 'validation')
cat('discovery =', length(disc_idx), ' validation =', length(vali_idx), '\n')
stopifnot(length(disc_idx) >= 20, length(vali_idx) >= 20)

## ---------- 2. 高变基因 ----------
pick_hvg <- function(X, n = 2000) {
  v <- apply(X, 1, sd, na.rm = TRUE)
  X[order(v, decreasing = TRUE)[seq_len(min(n, length(v)))], , drop = FALSE]
}
X_d <- pick_hvg(expr[, disc_idx])
cat('高变基因数:', nrow(X_d), '\n')

## ---------- 3. 共识聚类（仅 discovery）----------
maxK <- 6
cc <- ConsensusClusterPlus(
  t(scale(t(X_d))),
  maxK = maxK, reps = 500, pItem = 0.8, pFeature = 1,
  clusterAlg = 'km', distance = 'euclidean',
  title = file.path(fig_dir, paste0(tag, '_consensus')),
  plot = 'png', verbose = FALSE, seed = 123
)

## PAC 曲线
pac <- sapply(2:maxK, function(k) {
  M <- cc[[k]]$consensusMatrix
  v <- M[lower.tri(M)]
  mean(v > 0.1 & v < 0.9) * 100
})
pac_df <- data.frame(k = 2:maxK, PAC = pac)
write.csv(pac_df, file.path(res_dir, paste0(tag, '_PAC.csv')), row.names = FALSE)
print(pac_df)

k_sel <- 4
if (k_sel > maxK) stop('k 超过 maxK')
clust_d <- cc[[k_sel]]$consensusClass
clust_d <- setNames(paste0('C', as.integer(clust_d)), colnames(X_d))
cat('discovery 分群结果:\n'); print(table(clust_d))

## ---------- 4. 用最近质心把 validation 队列映射过来 ----------
scale_par <- function(X, mu, sd) {
  sd[sd == 0] <- 1
  (X - mu) / sd
}
mu <- rowMeans(X_d); sdd <- apply(X_d, 1, sd)
Xd_s <- scale_par(X_d, mu, sdd)

centro <- sapply(sort(unique(clust_d)), function(k) {
  rowMeans(Xd_s[, names(clust_d)[clust_d == k], drop = FALSE])
})
centro <- matrix(centro, nrow = nrow(Xd_s),
                 dimnames = list(rownames(Xd_s), sort(unique(clust_d))))

X_v <- expr[rownames(X_d), vali_idx, drop = FALSE]
Xv_s <- scale_par(X_v, mu, sdd)

## 每个验证样本到各质心的欧氏距离
d_sub <- sapply(colnames(centro), function(k) {
  sqrt(colSums((Xv_s - centro[, k])^2))
})
if (is.null(dim(d_sub))) d_sub <- matrix(d_sub, nrow = 1)
rownames(d_sub) <- colnames(Xv_s)
clust_v <- colnames(centro)[apply(d_sub, 1, which.min)]
names(clust_v) <- colnames(X_v)
cat('validation 分群结果:\n'); print(table(clust_v))

## ---------- 5. 与已发表 Mars 分型对照 ----------
clust_all <- c(clust_d, clust_v)
pheno$cluster <- NA
pheno$cluster[match(names(clust_d), pheno$gsm)] <- clust_d
pheno$cluster[match(names(clust_v), pheno$gsm)] <- clust_v

if ('mars' %in% names(pheno)) {
  sub <- pheno[!is.na(pheno$cluster) & !is.na(pheno$mars), ]
  if (nrow(sub) > 10) {
    tab <- table(sub$mars, sub$cluster)
    cat('\n--- 与已发表 Mars 分型的一致性 ---\n'); print(tab)
    write.csv(as.data.frame.matrix(tab),
              file.path(res_dir, paste0(tag, '_mars_vs_cluster.csv')))
  }
}

## ---------- 6. 28 天死亡关联 ----------
sv <- pheno[!is.na(pheno$cluster) & !is.na(pheno$death28) & !is.na(pheno$time28), ]
sv$time28[sv$time28 <= 0] <- 0.5
cat('\n可分析生存样本:', nrow(sv), ' 死亡:', sum(sv$death28 == 1), '\n')

if (nrow(sv) > 30) {
  fit <- survfit(Surv(time28, death28) ~ cluster, data = sv)
  sd_ <- survdiff(Surv(time28, death28) ~ cluster, data = sv)
  p_lr <- 1 - pchisq(sd_$chisq, length(sd_$n) - 1)
  cat(sprintf('log-rank p = %.4g\n', p_lr))

  p_km <- ggsurvplot(fit, data = sv, pval = TRUE, risk.table = TRUE,
                     xlab = 'Days', ylab = '28-day survival', conf.int = FALSE,
                     palette = 'jco', ggtheme = theme_bw())
  png(file.path(fig_dir, paste0(tag, '_KM_cluster.png')), width = 1600, height = 1400, res = 200)
  print(p_km, newpage = FALSE); dev.off()

  cx <- coxph(Surv(time28, death28) ~ cluster + age + sex, data = sv)
  cat('\n--- Cox (校正年龄、性别) ---\n'); print(summary(cx))
  sink(file.path(res_dir, paste0(tag, '_cox.txt'))); print(summary(cx)); sink()

  write.csv(sv[, c('gsm', 'cohort', 'cluster', 'mars', 'age', 'sex', 'death28', 'time28')],
            file.path(res_dir, paste0(tag, '_survival_data.csv')), row.names = FALSE)
}

saveRDS(list(cc = cc, clust_d = clust_d, clust_v = clust_v, k = k_sel, PAC = pac_df),
        file.path(res_dir, paste0(tag, '_cluster_res.rds')))
cat('\n[完成] 聚类与预后关联\n')
