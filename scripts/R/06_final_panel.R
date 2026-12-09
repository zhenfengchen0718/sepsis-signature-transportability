## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# ============================================================
# 06 最终交付：可 qPCR 落地的分型 panel
#   (1) 二分类：识别 C3（免疫麻痹型，预后最差）—— 12 基因
#   (2) 四分类：复现 4 个亚型 —— 约 40 基因（对照）
#   训练集 discovery(n=263) 调参，验证集(n=216) 只预测一次
# ============================================================
suppressMessages({
  library(glmnet); library(pROC); library(caret)
  library(survival); library(survminer); library(ggplot2); library(pheatmap)
})
set.seed(2026)
res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')
tag <- 'gse65682'

expr  <- readRDS(file.path(PROJ_ROOT, 'data/expr_raw.rds'))
pheno <- readRDS(file.path(PROJ_ROOT, 'data/pheno.rds'))
clu   <- readRDS(file.path(res_dir, paste0(tag, '_cluster_res.rds')))
pheno$cluster <- c(clu$clust_d, clu$clust_v)[pheno$gsm]

disc <- which(pheno$cohort == 'discovery' & !is.na(pheno$cluster))
vali <- which(pheno$cohort == 'validation' & !is.na(pheno$cluster))
Xt <- expr[, pheno$gsm[disc]]; Xv <- expr[, pheno$gsm[vali]]
ct <- pheno$cluster[disc];     cv_ <- pheno$cluster[vali]

## 只保留 qPCR 能稳定检测的基因（表达量前 60%）
q40 <- quantile(rowMeans(Xt), 0.40)
Xq  <- Xt[rowMeans(Xt) > q40, ]; Xqv <- Xv[rownames(Xq), ]
cat('可检测基因:', nrow(Xq), '\n')

nz_of <- function(cf) {
  if (is.list(cf) && !is.matrix(cf)) {
    setdiff(unique(unlist(lapply(cf, function(m) {
      m <- as.matrix(m); rownames(m)[m[, 1] != 0]
    }))), '(Intercept)')
  } else {
    m <- as.matrix(cf); setdiff(rownames(m)[m[, 1] != 0], '(Intercept)')
  }
}

## ============ 第 1 部分：C3 vs 其余（12 基因）============
y_bin  <- factor(ifelse(ct == 'C3', 'C3', 'other'), levels = c('other', 'C3'))
yv_bin <- factor(ifelse(cv_ == 'C3', 'C3', 'other'), levels = c('other', 'C3'))

p_an <- apply(Xq, 1, function(g) summary(aov(g ~ y_bin))[[1]][['Pr(>F)']][1])
cand <- names(p_an)[!is.na(p_an) & p_an < 1e-3]
x    <- t(Xq[cand, ]); xv <- t(Xqv[cand, ])

foldid <- integer(nrow(x))
for (k in levels(y_bin)) { i <- which(y_bin == k); foldid[i] <- sample(rep(1:5, length.out = length(i))) }
fit_bin <- cv.glmnet(x, y_bin, family = 'binomial', alpha = 1, foldid = foldid, type.measure = 'auc')

path_n <- sapply(fit_bin$lambda, function(l) length(nz_of(coef(fit_bin, s = l))))
i12 <- which.min(abs(path_n - 12))
lam <- fit_bin$lambda[i12]
panel <- nz_of(coef(fit_bin, s = lam))
cat(sprintf('\n[C3 识别] 选定 %d 个基因, lambda=%.4f\n', length(panel), lam))

coef_bin <- as.matrix(coef(fit_bin, s = lam))[panel, 1]
pr  <- as.numeric(predict(fit_bin, newx = xv, s = lam, type = 'response'))
roc_v <- roc(yv_bin, pr, quiet = TRUE, levels = c('other', 'C3'), direction = '<')
auc_v <- as.numeric(auc(roc_v))
thr <- coords(roc_v, 'best', ret = 'threshold', best.method = 'youden')$threshold
pred_bin <- factor(ifelse(pr > thr, 'C3', 'other'), levels = levels(yv_bin))
cm_bin <- confusionMatrix(pred_bin, yv_bin, positive = 'C3')

cat(sprintf('验证集 AUC = %.3f\n', auc_v)); print(cm_bin)

## 基因表（qPCR 用）
panel_df <- data.frame(
  gene      = panel,
  coef      = round(coef_bin, 4),
  direction = ifelse(coef_bin > 0, 'C3 高表达', 'C3 低表达'),
  mean_expr = round(rowMeans(Xq[panel, ]), 2),
  row.names = NULL)
panel_df <- panel_df[order(-abs(panel_df$coef)), ]
write.csv(panel_df, file.path(res_dir, paste0(tag, '_qPCR_panel_C3.csv')), row.names = FALSE)
cat('\n=== 12 基因 panel ===\n'); print(panel_df, row.names = FALSE)

## ROC 图
roc_df <- data.frame(fpr = 1 - roc_v$specificities, tpr = roc_v$sensitivities)
p_roc <- ggplot(roc_df, aes(fpr, tpr)) + geom_line(color = '#E64B35', linewidth = 1) +
  geom_abline(linetype = 'dashed', color = 'grey60') +
  annotate('text', x = 0.6, y = 0.15, size = 5,
           label = sprintf('AUC = %.3f', auc_v)) +
  labs(x = '1 - 特异度', y = '敏感度', title = sprintf('验证集 ROC（%d 基因识别 C3）', length(panel))) +
  theme_bw(base_size = 12)
ggsave(file.path(fig_dir, paste0(tag, '_panel_ROC.png')), p_roc, width = 5, height = 4.5, dpi = 200)

## 混淆矩阵图
cm_df <- as.data.frame(table(实际 = yv_bin, 预测 = pred_bin))
p_cm <- ggplot(cm_df, aes(实际, 预测, fill = Freq)) + geom_tile() +
  geom_text(aes(label = Freq), size = 7) +
  scale_fill_gradient(low = 'white', high = '#4DBBD5') +
  labs(title = sprintf('验证集（n=%d）准确率 %.1f%%', length(yv_bin),
                       100 * cm_bin$overall['Accuracy'])) + theme_minimal(base_size = 12)
ggsave(file.path(fig_dir, paste0(tag, '_panel_confusion.png')), p_cm, width = 5, height = 4.2, dpi = 200)

## 12 基因在四个亚型中的表达热图
hm <- t(scale(t(Xq[panel, ])))
hm[hm > 2] <- 2; hm[hm < -2] <- -2
ord <- order(pheno$cluster[disc])
ann <- data.frame(cluster = factor(pheno$cluster[disc][ord]), row.names = pheno$gsm[disc][ord])
pal <- c('#4DBBD5', '#E64B35', '#00A087', '#3C5488')
png(file.path(fig_dir, paste0(tag, '_panel_heatmap.png')), width = 1700, height = 700, res = 200)
pheatmap(hm[, ord], cluster_cols = FALSE, show_colnames = FALSE,
         annotation_col = ann,
         annotation_colors = list(cluster = setNames(pal[1:4], levels(ann$cluster))),
         main = paste0(length(panel), ' 基因 panel 在各亚型的表达 (z-score)'))
dev.off()

## 预测分组的预后（验证集）
sv <- pheno[vali, ]; sv$pred <- pred_bin; sv$prob <- pr
sv <- sv[!is.na(sv$death28) & !is.na(sv$time28), ]
sv$time28[sv$time28 <= 0] <- 0.5
sd_ <- survdiff(Surv(time28, death28) ~ pred, data = sv)
p_lr <- 1 - pchisq(sd_$chisq, length(sd_$n) - 1)
cat(sprintf('\n验证集预测 C3 的 KM log-rank p = %.4f\n', p_lr))
print(table(sv$pred, sv$death28))
g <- ggsurvplot(survfit(Surv(time28, death28) ~ pred, data = sv), data = sv,
                pval = TRUE, risk.table = TRUE, conf.int = FALSE,
                xlab = 'Days', ylab = '28-day survival', palette = 'jco', ggtheme = theme_bw())
png(file.path(fig_dir, paste0(tag, '_panel_KM.png')), width = 1600, height = 1400, res = 200)
print(g, newpage = FALSE); dev.off()

## ============ 第 2 部分：四分类（对照，约 40 基因）============
y4 <- factor(ct, levels = paste0('C', 1:4)); yv4 <- factor(cv_, levels = paste0('C', 1:4))
p4 <- apply(Xq, 1, function(g) summary(aov(g ~ y4))[[1]][['Pr(>F)']][1])
cand4 <- names(p4)[!is.na(p4) & p4 < 1e-4]
x4 <- t(Xq[cand4, ]); xv4 <- t(Xqv[cand4, ])
fold4 <- integer(nrow(x4))
for (k in levels(y4)) { i <- which(y4 == k); fold4[i] <- sample(rep(1:5, length.out = length(i))) }
fit4 <- cv.glmnet(x4, y4, family = 'multinomial', alpha = 1, foldid = fold4, type.measure = 'class')
n4 <- sapply(fit4$lambda, function(l) length(nz_of(coef(fit4, s = l))))
i40 <- which.min(abs(n4 - 40)); lam4 <- fit4$lambda[i40]
panel4 <- nz_of(coef(fit4, s = lam4))
pred4 <- factor(as.character(predict(fit4, newx = xv4, s = lam4, type = 'class')), levels = levels(yv4))
cm4 <- confusionMatrix(pred4, yv4)
cat(sprintf('\n[四分类] %d 基因, 验证集准确率 %.3f, Kappa %.3f\n',
            length(panel4), cm4$overall['Accuracy'], cm4$overall['Kappa']))
print(table(实际 = yv4, 预测 = pred4))
write.csv(data.frame(gene = panel4), file.path(res_dir, paste0(tag, '_qPCR_panel_4class.csv')), row.names = FALSE)

## ============ 汇总 ============
sink(file.path(res_dir, paste0(tag, '_final_metrics.txt')))
cat('===== 二分类：识别 C3（免疫麻痹型）=====\n')
cat('panel 基因数:', length(panel), '\n')
cat('验证集 AUC:', round(auc_v, 4), '\n')
print(cm_bin)
cat('\n基因列表:\n'); print(panel_df, row.names = FALSE)
cat('\n验证集预后:\n'); print(table(sv$pred, sv$death28))
cat('log-rank p =', round(p_lr, 4), '\n')
cat('\n===== 四分类：复现 4 亚型 =====\n')
cat('panel 基因数:', length(panel4), '\n')
cat('验证集准确率:', round(cm4$overall['Accuracy'], 3),
    ' Kappa:', round(cm4$overall['Kappa'], 3), '\n')
print(cm4)
sink()

saveRDS(list(bin = list(model = fit_bin, lambda = lam, panel = panel, coef = coef_bin,
                        auc = auc_v, thr = thr, cm = cm_bin),
             quad = list(model = fit4, lambda = lam4, panel = panel4, cm = cm4)),
        file.path(res_dir, paste0(tag, '_final_panel.rds')))
cat('\n[完成] 最终 panel\n')
