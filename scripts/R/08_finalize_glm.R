## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# ============================================================
# 08 落地版：11 基因 Firth logistic（处理完全分离，系数稳定）
# ============================================================
suppressMessages({ library(pROC); library(survival); library(survminer)
                   library(ggplot2); library(logistf) })
set.seed(2026)
res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')
tag <- 'gse65682'

expr <- readRDS(file.path(PROJ_ROOT, 'data/expr_raw.rds'))
pheno <- readRDS(file.path(PROJ_ROOT, 'data/pheno.rds'))
clu <- readRDS(file.path(res_dir, paste0(tag, '_cluster_res.rds')))
m <- readRDS(file.path(res_dir, paste0(tag, '_final_panel.rds')))
panel <- m$bin$panel

pheno$cluster <- c(clu$clust_d, clu$clust_v)[pheno$gsm]
disc <- which(pheno$cohort == 'discovery' & !is.na(pheno$cluster))
vali <- which(pheno$cohort == 'validation' & !is.na(pheno$cluster))

d_tr <- data.frame(t(expr[panel, pheno$gsm[disc]]), check.names = FALSE)
d_tr$y <- as.integer(pheno$cluster[disc] == 'C3')
d_va <- data.frame(t(expr[panel, pheno$gsm[vali]]), check.names = FALSE)
y_va <- as.integer(pheno$cluster[vali] == 'C3')

fit <- logistf(y ~ ., data = d_tr)
cat('=== Firth logistic 系数 ===\n')
print(data.frame(term = names(fit$coefficients),
                 coef = round(fit$coefficients, 4),
                 se = round(sqrt(diag(vcov(fit))), 4),
                 p = signif(fit$prob, 3), row.names = NULL))

pr <- as.numeric(predict(fit, newdata = d_va, type = 'response'))
ro <- roc(y_va, pr, quiet = TRUE)
auc_v <- as.numeric(auc(ro))
cc <- coords(ro, 'best', ret = c('threshold', 'sensitivity', 'specificity'), best.method = 'youden')
thr <- as.numeric(cc$threshold)
pred <- ifelse(pr > thr, 1, 0)
acc <- mean(pred == y_va)

cat(sprintf('\n验证集: AUC=%.4f  准确率=%.4f  敏感度=%.4f  特异度=%.4f  切点=%.4f\n',
            auc_v, acc, cc$sensitivity, cc$specificity, thr))
print(table(实际 = factor(y_va, levels = c(1, 0)), 预测 = factor(pred, levels = c(1, 0))))

## 系数表
coef_df <- data.frame(term = names(fit$coefficients),
                      estimate = round(fit$coefficients, 5),
                      se = round(sqrt(diag(vcov(fit))), 5),
                      p = signif(fit$prob, 3), row.names = NULL)
write.csv(coef_df, file.path(res_dir, paste0(tag, '_GLM_coefficients.csv')), row.names = FALSE)

## 公式
terms <- coef_df[-1, ]
formula <- paste(sprintf('%+.5f * %s', terms$estimate, gsub('`', '', terms$term)), collapse = ' ')
formula <- trimws(paste0(sprintf('%.5f', coef_df$estimate[1]), ' ', formula))
writeLines(c('logit =', formula, '',
             'P(C3) = 1 / (1 + exp(-logit))',
             'P(C3) > 0.5 判为 C3（或按本地校准后的切点）'), con = file.path(res_dir, paste0(tag, '_GLM_formula.txt')))
cat('\nlogit =', substr(formula, 1, 120), '...\n')

## 图
roc_df <- data.frame(fpr = 1 - ro$specificities, tpr = ro$sensitivities)
p <- ggplot(roc_df, aes(fpr, tpr)) + geom_line(color = '#E64B35', linewidth = 1) +
  geom_abline(linetype = 'dashed', color = 'grey60') +
  annotate('text', x = 0.55, y = 0.15, size = 5, label = sprintf('AUC = %.3f', auc_v)) +
  labs(x = '1 - 特异度', y = '敏感度', title = '11 基因 Firth logistic：验证集 ROC') +
  theme_bw(base_size = 12)
ggsave(file.path(fig_dir, paste0(tag, '_GLM_ROC.png')), p, width = 5, height = 4.5, dpi = 200)

## 预后
sv <- pheno[vali, ]
sv$pred <- factor(ifelse(pred == 1, 'C3', 'other'), levels = c('other', 'C3'))
sv <- sv[!is.na(sv$death28) & !is.na(sv$time28), ]
sv$time28[sv$time28 <= 0] <- 0.5
sd_ <- survdiff(Surv(time28, death28) ~ pred, data = sv)
p_lr <- 1 - pchisq(sd_$chisq, length(sd_$n) - 1)
cat(sprintf('KM log-rank p = %.4f\n', p_lr)); print(table(sv$pred, sv$death28))

g <- ggsurvplot(survfit(Surv(time28, death28) ~ pred, data = sv), data = sv,
                pval = TRUE, risk.table = TRUE, conf.int = FALSE,
                xlab = 'Days', ylab = '28-day survival', palette = 'jco', ggtheme = theme_bw())
png(file.path(fig_dir, paste0(tag, '_GLM_KM.png')), width = 1600, height = 1400, res = 200)
print(g, newpage = FALSE); dev.off()

sink(file.path(res_dir, paste0(tag, '_final_metrics.txt')))
cat('===== 11 基因 Firth logistic（落地版）=====\n')
cat('AUC:', round(auc_v, 4), ' 准确率:', round(acc, 4),
    ' 敏感度:', round(cc$sensitivity, 4), ' 特异度:', round(cc$specificity, 4), '\n')
print(coef_df, row.names = FALSE)
cat('\n公式:\n', formula, '\n')
cat('\n验证集预后:\n'); print(table(sv$pred, sv$death28))
cat('log-rank p =', round(p_lr, 4), '\n')
cat('\n===== 对照：四分类 40 基因 =====\n')
cat('基因数:', length(m$quad$panel), ' 准确率:', round(m$quad$cm$overall['Accuracy'], 3),
    ' Kappa:', round(m$quad$cm$overall['Kappa'], 3), '\n')
sink()

saveRDS(list(fit = fit, panel = panel, threshold = thr, auc = auc_v,
             sens = cc$sensitivity, spec = cc$specificity, acc = acc),
        file.path(res_dir, paste0(tag, '_GLM_model.rds')))
cat('\n[完成] 落地版模型\n')
