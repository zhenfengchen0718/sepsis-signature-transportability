## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# ============================================================
# 05 简约分型分类器（v2）
#   - 训练集 discovery (n=263) 选基因与调参；验证集 (n=216) 只做一次预测
#   - 稀疏约束：在 CV 误差可接受范围内，强制 panel 规模 10-25 个基因
# ============================================================
suppressMessages({
  library(glmnet); library(caret); library(survival); library(survminer); library(ggplot2)
})
set.seed(2026)

res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')
tag     <- 'gse65682'

expr  <- readRDS(file.path(PROJ_ROOT, 'data/expr_raw.rds'))
pheno <- readRDS(file.path(PROJ_ROOT, 'data/pheno.rds'))
clu   <- readRDS(file.path(res_dir, paste0(tag, '_cluster_res.rds')))

pheno$cluster <- c(clu$clust_d, clu$clust_v)[pheno$gsm]
disc <- which(pheno$cohort == 'discovery' & !is.na(pheno$cluster))
vali <- which(pheno$cohort == 'validation' & !is.na(pheno$cluster))
Xt <- expr[, pheno$gsm[disc], drop = FALSE]
Xv <- expr[, pheno$gsm[vali], drop = FALSE]
yt <- factor(pheno$cluster[disc], levels = paste0('C', 1:4))
yv <- factor(pheno$cluster[vali], levels = paste0('C', 1:4))
cat('训练 n =', ncol(Xt), ' 验证 n =', ncol(Xv), '\n')

## ---------- 1. 预筛（仅训练集）----------
q40 <- quantile(rowMeans(Xt), 0.40)
ke  <- rowMeans(Xt) > q40
p_anova <- apply(Xt[ke, ], 1, function(g) summary(aov(g ~ yt))[[1]][['Pr(>F)']][1])
cand <- names(p_anova)[!is.na(p_anova) & p_anova < 1e-4]
cat('候选基因:', length(cand), '\n')

x_tr <- t(Xt[cand, ]); x_va <- t(Xv[cand, ])
foldid <- integer(nrow(x_tr))
for (k in levels(yt)) { i <- which(yt == k); foldid[i] <- sample(rep(1:5, length.out = length(i))) }

## ---------- 2. Lasso 路径 ----------
cv_l <- cv.glmnet(x_tr, yt, family = 'multinomial', alpha = 1,
                  foldid = foldid, type.measure = 'class')
get_genes <- function(cf) setdiff(unique(unlist(lapply(cf, function(m) rownames(m)[m[, 1] != 0]))), '(Intercept)')

path <- do.call(rbind, lapply(seq_along(cv_l$lambda), function(i) {
  cf <- coef(cv_l, s = cv_l$lambda[i])
  data.frame(lambda = cv_l$lambda[i], n_gene = length(get_genes(cf)),
             cv_err = cv_l$cvm[i], cv_sd = cv_l$cvsd[i])
}))
path <- path[order(path$n_gene), ]
write.csv(path, file.path(res_dir, paste0(tag, '_signature_path.csv')), row.names = FALSE)

## 稀疏约束：10-25 个基因内选 CV 误差最小
ok <- path[path$n_gene >= 10 & path$n_gene <= 25, ]
if (nrow(ok) == 0) ok <- path[path$n_gene <= 30, ]
best <- ok[which.min(ok$cv_err), ]
cat(sprintf('\n选定: %d 基因, 训练集 CV 错误率 = %.3f\n', best$n_gene, best$cv_err))

cf  <- coef(cv_l, s = best$lambda)
panel <- get_genes(cf)

## 每个亚型的权重（正=支持该亚型）
w <- do.call(rbind, lapply(names(cf), function(k) {
  m <- as.matrix(cf[[k]])
  data.frame(gene = rownames(m), subtype = k, weight = m[, 1], row.names = NULL)
}))
w <- w[w$gene %in% panel & w$gene != '(Intercept)', ]
w <- w[order(w$subtype, -abs(w$weight)), ]

## ---------- 3. 验证集预测（只用这一次）----------
pred <- as.character(predict(cv_l, newx = x_va, s = best$lambda, type = 'class'))
pred <- factor(pred, levels = levels(yv))
cm <- confusionMatrix(pred, yv)
cat('\n=== 验证集表现 ===\n'); print(cm)
print(table(实际 = yv, 预测 = pred))

## ---------- 4. 稳定性：bootstrap ----------
B <- 200
freq <- setNames(integer(length(cand)), cand)
for (b in 1:B) {
  idx <- sample(ncol(Xt), ncol(Xt), replace = TRUE)
  if (length(unique(yt[idx])) < 4) next
  m <- try(glmnet(x_tr[idx, ], yt[idx], family = 'multinomial', alpha = 1,
                  lambda = cv_l$lambda), silent = TRUE)
  if (inherits(m, 'try-error')) next
  cf_b <- try(coef(m, s = best$lambda), silent = TRUE)
  if (inherits(cf_b, 'try-error')) next
  g <- intersect(get_genes(cf_b), cand)
  freq[g] <- freq[g] + 1L
}
freq <- freq / B

panel_df <- data.frame(gene = panel,
                       mean_expr = round(rowMeans(Xt[panel, ]), 2),
                       boot_freq = round(freq[panel], 2),
                       stringsAsFactors = FALSE)
panel_df$direction <- sapply(panel_df$gene, function(g) {
  sub <- w[w$gene == g, ]
  paste(sprintf('%s(%+.2f)', sub$subtype, sub$weight), collapse = ' ')
})
panel_df <- panel_df[order(-panel_df$boot_freq, -panel_df$mean_expr), ]
write.csv(panel_df, file.path(res_dir, paste0(tag, '_signature_panel.csv')), row.names = FALSE)
write.csv(w, file.path(res_dir, paste0(tag, '_signature_weights.csv')), row.names = FALSE)

cat('\n=== 最终 panel ===\n'); print(panel_df, row.names = FALSE)

## ---------- 5. 图 ----------
cm_df <- as.data.frame(table(实际 = yv, 预测 = pred))
p1 <- ggplot(cm_df, aes(实际, 预测, fill = Freq)) + geom_tile() +
  geom_text(aes(label = Freq), size = 6) +
  scale_fill_gradient(low = 'white', high = '#E64B35') +
  labs(title = sprintf('%d 基因 panel：验证集准确率 %.1f%% (n=%d)',
                       length(panel), 100 * cm$overall['Accuracy'], length(yv))) +
  theme_minimal(base_size = 12)
ggsave(file.path(fig_dir, paste0(tag, '_signature_confusion.png')), p1, width = 5.5, height = 4.5, dpi = 200)

p2 <- ggplot(path[path$n_gene > 0 & path$n_gene <= 120, ], aes(n_gene, cv_err)) +
  geom_line(color = '#4DBBD5') + geom_point(size = 1, color = '#4DBBD5') +
  geom_point(data = best, color = '#E64B35', size = 3) +
  labs(x = '基因数', y = '训练集 5 折 CV 错误率',
       title = '稀疏度与分类误差：红点为选定 panel') + theme_bw(base_size = 12)
ggsave(file.path(fig_dir, paste0(tag, '_signature_path.png')), p2, width = 6.5, height = 4.5, dpi = 200)

## ---------- 6. 验证集预后价值 ----------
sv <- pheno[vali, ]; sv$pred <- pred
sv <- sv[!is.na(sv$death28) & !is.na(sv$time28), ]
sv$time28[sv$time28 <= 0] <- 0.5
fit <- survfit(Surv(time28, death28) ~ pred, data = sv)
sd_ <- survdiff(Surv(time28, death28) ~ pred, data = sv)
p_lr <- 1 - pchisq(sd_$chisq, length(sd_$n) - 1)
cat(sprintf('\n验证集 预测亚型 KM log-rank p = %.4f\n', p_lr))
print(table(sv$pred, sv$death28))
if (p_lr < 0.2) {
  g <- ggsurvplot(fit, data = sv, pval = TRUE, risk.table = TRUE,
                  xlab = 'Days', ylab = '28-day survival', conf.int = FALSE,
                  palette = 'jco', ggtheme = theme_bw())
  png(file.path(fig_dir, paste0(tag, '_signature_KM.png')), width = 1600, height = 1400, res = 200)
  print(g, newpage = FALSE); dev.off()
}

sink(file.path(res_dir, paste0(tag, '_signature_metrics.txt')))
cat('panel 基因数:', length(panel), '\n')
cat('训练集 CV 错误率:', round(best$cv_err, 3), '\n\n')
print(cm)
cat('\n=== 权重 ===\n'); print(w, row.names = FALSE)
cat('\n=== 验证集预后 ===\n'); print(table(sv$pred, sv$death28))
cat('log-rank p =', round(p_lr, 4), '\n')
sink()

saveRDS(list(model = cv_l, lambda = best$lambda, panel = panel, weights = w,
             panel_df = panel_df, path = path,
             accuracy = cm$overall['Accuracy'], kappa = cm$overall['Kappa']),
        file.path(res_dir, paste0(tag, '_signature_model.rds')))
cat('\n[完成] 简约分类器\n')
