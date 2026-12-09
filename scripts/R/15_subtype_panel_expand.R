## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# ============================================================
# 15 按"亚型"而非"死亡"扩基因，再看跨队列迁移
#   发现：GSE65682 的 C3 vs 其余（亚型标签来自本队列聚类）
#   外部：GSE95233 的院内死亡（完全独立的结局）
#   扫描 10-60 个基因，看扩基因是否提升跨队列判别力
# ============================================================
suppressMessages({ library(glmnet); library(pROC); library(ggplot2) })
set.seed(2026)
res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')

E1 <- readRDS(file.path(PROJ_ROOT, 'data/expr_raw.rds'))
P1 <- readRDS(file.path(PROJ_ROOT, 'data/pheno.rds'))
E2 <- readRDS(file.path(PROJ_ROOT, 'data/gse95233_expr.rds'))
P2 <- readRDS(file.path(PROJ_ROOT, 'data/gse95233_pheno.rds'))
clu <- readRDS(file.path(res_dir, 'gse65682_cluster_res.rds'))

P1$cluster <- c(clu$clust_d, clu$clust_v)[P1$gsm]
genes <- intersect(rownames(E1), rownames(E2))
cat('共同基因:', length(genes), '\n')

disc <- which(P1$cohort == 'discovery' & !is.na(P1$cluster))
vali <- which(P1$cohort == 'validation' & !is.na(P1$cluster))

## 队列内 z 标准化
Z1 <- t(scale(t(E1[genes, P1$gsm])))
Z2 <- t(scale(t(E2[genes, P2$gsm])))

xtr <- t(Z1[, P1$gsm[disc]])
ytr <- as.integer(P1$cluster[disc] == 'C3')

xte <- t(Z2[, P2$gsm])
yte <- ifelse(P2$survival == 'Non Survivor', 1,
              ifelse(P2$survival == 'Survivor', 0, NA))
te_ok <- !is.na(yte); xte <- xte[te_ok, ]; yte <- yte[te_ok]
cat('训练:', nrow(xtr), '(C3=', sum(ytr), ')  外部:', nrow(xte), '(死亡=', sum(yte), ')\n')

## 方差预筛 + 与 C3 的关联预筛
v <- apply(xtr, 2, sd)
pre <- names(sort(v, decreasing = TRUE))[1:3000]
p <- apply(xtr[, pre], 2, function(g) {
  t.test(g ~ ytr)$p.value
})
cand <- pre[p < 0.01]
cat('候选基因:', length(cand), '\n')

foldid <- integer(nrow(xtr))
for (k in 0:1) { i <- which(ytr == k); foldid[i] <- sample(rep(1:5, length.out = length(i))) }
cv <- cv.glmnet(xtr[, cand], ytr, family = 'binomial', alpha = 1,
                foldid = foldid, type.measure = 'auc')
nz <- sapply(cv$lambda, function(l) sum(as.matrix(coef(cv, s = l))[-1, 1] != 0))

sizes <- c(10, 15, 20, 25, 30, 40, 50, 60)
res <- data.frame()
for (K in sizes) {
  i <- which.min(abs(nz - K))
  pr <- as.numeric(predict(cv, newx = xte[, cand], s = cv$lambda[i], type = 'response'))
  a <- as.numeric(auc(roc(yte, pr, quiet = TRUE, direction = '<')))
  ro_in <- as.numeric(predict(cv, newx = xtr[, cand], s = cv$lambda[i], type = 'response'))
  a_in <- as.numeric(auc(roc(ytr, ro_in, quiet = TRUE, direction = '<')))
  res <- rbind(res, data.frame(K_target = K, K_actual = nz[i],
                               auc_internal = round(a_in, 3),
                               auc_external = round(a, 3)))
}
cat('\n=== 按亚型(C3)选基因，外部用死亡结局检验 ===\n')
print(res, row.names = FALSE)
write.csv(res, file.path(res_dir, 'subtype_panel_expand.csv'), row.names = FALSE)

p <- ggplot(res, aes(K_target, auc_external)) +
  geom_line(color = '#E64B35', linewidth = 1) + geom_point(size = 2.5, color = '#E64B35') +
  geom_hline(yintercept = 0.687, linetype = 'dashed', color = 'grey40') +
  annotate('text', x = 45, y = 0.695, size = 3.5, label = '原 11 基因 = 0.687') +
  scale_x_continuous(breaks = sizes) +
  labs(x = 'panel 基因数', y = '外部（GSE95233 死亡）AUC',
       title = '按亚型扩基因：外部判别力变化') +
  theme_bw(base_size = 12)
ggsave(file.path(fig_dir, 'subtype_panel_expand.png'), p, width = 6.2, height = 4.6, dpi = 200)
cat('\n[完成]\n')
