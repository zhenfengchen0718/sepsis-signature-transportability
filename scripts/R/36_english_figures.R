## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# 36 Regenerate figures with English labels
suppressMessages({
  library(ggplot2); library(pROC); library(pheatmap); library(logistf); library(dplyr)
})
res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')
theme_set(theme_bw(base_size = 11) +
            theme(panel.grid.minor = element_blank(),
                  plot.title = element_text(size = 10.5, face = 'bold')))

## ---------- 4A: internal ROC (Firth model, internal validation) ----------
expr  <- readRDS(file.path(PROJ_ROOT, 'data/expr_raw.rds'))
pheno <- readRDS(file.path(PROJ_ROOT, 'data/pheno.rds'))
clu   <- readRDS(file.path(res_dir, 'gse65682_cluster_res.rds'))
m     <- readRDS(file.path(res_dir, 'gse65682_GLM_model.rds'))
pheno$cluster <- c(clu$clust_d, clu$clust_v)[pheno$gsm]
vali <- which(pheno$cohort == 'validation' & !is.na(pheno$cluster))
d <- data.frame(t(expr[m$panel, pheno$gsm[vali]]), check.names = FALSE)
y <- as.integer(pheno$cluster[vali] == 'C3')
pr <- as.numeric(predict(m$fit, newdata = d, type = 'response'))
ro <- roc(y, pr, quiet = TRUE)
a  <- as.numeric(auc(ro)); ci <- as.numeric(ci.auc(ro))
p4a <- ggplot(data.frame(fpr = 1 - ro$specificities, tpr = ro$sensitivities), aes(fpr, tpr)) +
  geom_line(linewidth = 1, colour = '#E64B35') +
  geom_abline(linetype = 'dashed', colour = 'grey60') +
  annotate('text', x = .58, y = .16, size = 4.2,
           label = sprintf('AUC %.3f\n(95%% CI %.3f-%.3f)', a, ci[1], ci[3])) +
  coord_equal() +
  labs(x = '1 - specificity', y = 'Sensitivity', title = 'Internal validation (n = 216)')
ggsave(file.path(fig_dir, 'F4A_internal_ROC.png'), p4a, width = 4.3, height = 4.1, dpi = 300)

## ---------- 4B: panel heatmap ----------
panel <- m$panel
hm <- t(scale(t(expr[panel, pheno$gsm[!is.na(pheno$cluster)]])))
hm[hm > 2] <- 2; hm[hm < -2] <- -2
ord <- order(pheno$cluster[!is.na(pheno$cluster)])
ann <- data.frame(cluster = factor(pheno$cluster[!is.na(pheno$cluster)][ord]),
                  row.names = pheno$gsm[!is.na(pheno$cluster)][ord])
pal <- c('#4DBBD5', '#E64B35', '#00A087', '#3C5488')
png(file.path(fig_dir, 'F4B_panel_heatmap.png'), width = 1800, height = 780, res = 300)
pheatmap(hm[, ord], cluster_cols = FALSE, show_colnames = FALSE,
         annotation_col = ann,
         annotation_colors = list(cluster = setNames(pal, levels(ann$cluster))),
         main = '11-gene score genes across subtypes (row z-score)',
         fontsize = 9, fontsize_row = 9)
dev.off()

## ---------- 4C: external ROC (GSE95233 baseline) ----------
P <- readRDS(file.path(res_dir, 'gse95233_scores.rds'))
d0 <- P[!is.na(P$survival) & P$timepoint == 'D01', ]
y0 <- as.integer(d0$survival == 'Non Survivor')
ro0 <- roc(y0, d0$prob, quiet = TRUE)
a0 <- as.numeric(auc(ro0)); ci0 <- as.numeric(ci.auc(ro0))
p4c <- ggplot(data.frame(fpr = 1 - ro0$specificities, tpr = ro0$sensitivities), aes(fpr, tpr)) +
  geom_line(linewidth = 1, colour = '#00A087') +
  geom_abline(linetype = 'dashed', colour = 'grey60') +
  annotate('text', x = .52, y = .16, size = 4.2,
           label = sprintf('AUC %.3f\n(95%% CI %.3f-%.3f)', a0, ci0[1], ci0[3])) +
  coord_equal() +
  labs(x = '1 - specificity', y = 'Sensitivity',
       title = 'External: GSE95233 (n = 51, 17 deaths)')
ggsave(file.path(fig_dir, 'F4C_external_ROC.png'), p4c, width = 4.3, height = 4.1, dpi = 300)

## ---------- 6A: calibration ----------
fit <- glm(y0 ~ d0$prob, family = binomial)
p_cal <- plogis(coef(fit)[1] + coef(fit)[2] * d0$prob)
q <- cut(p_cal, breaks = unique(quantile(p_cal, seq(0, 1, .2))), include.lowest = TRUE)
agg <- data.frame(q = q, obs = y0, pred = p_cal) %>%
  group_by(q) %>% summarise(pred = mean(pred), obs = mean(obs), n = n(), .groups = 'drop')
p6a <- ggplot(agg, aes(pred, obs)) +
  geom_abline(linetype = 'dashed', colour = 'grey60') +
  geom_line(colour = '#E64B35') +
  geom_point(aes(size = n), colour = '#E64B35') +
  scale_size_area(max_size = 5, guide = 'none') +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  annotate('text', x = .06, y = .92, hjust = 0, size = 3.4,
           label = 'calibration slope = 0.056\nBrier 0.360 \u2192 0.207') +
  labs(x = 'Predicted 28-day mortality', y = 'Observed mortality',
       title = 'Recalibration (GSE95233)')
ggsave(file.path(fig_dir, 'F6A_calibration.png'), p6a, width = 4.3, height = 4.1, dpi = 300)

## ---------- 6B: LODO ----------
l <- read.csv(file.path(res_dir, 'expanded_panel_lodo.csv'))
l$direction <- factor(l$direction, levels = c('65682->95233', '95233->65682'),
                      labels = c('Train GSE65682 \u2192 test GSE95233',
                                 'Train GSE95233 \u2192 test GSE65682'))
p6b <- ggplot(l, aes(K_target, auc, colour = direction, shape = direction)) +
  geom_hline(yintercept = .5, linetype = 'dotted', colour = 'grey50') +
  geom_line(linewidth = .9) + geom_point(size = 2.6) +
  scale_colour_manual(values = c('#E64B35', '#4DBBD5'), name = NULL) +
  scale_shape_manual(values = c(16, 17), name = NULL) +
  scale_x_continuous(breaks = c(10, 20, 30, 40, 50)) +
  scale_y_continuous(limits = c(.45, 1)) +
  labs(x = 'Number of genes in panel', y = 'Leave-one-dataset-out AUC',
       title = 'Outcome-derived signature') +
  theme(legend.position = c(.62, .16), legend.text = element_text(size = 7.5),
        legend.key.size = unit(.35, 'cm'), legend.background = element_blank())
ggsave(file.path(fig_dir, 'F6B_LODO.png'), p6b, width = 4.6, height = 4.1, dpi = 300)

## ---------- 6C: expansion ----------
e <- read.csv(file.path(res_dir, 'subtype_panel_expand.csv'))
p6c <- ggplot(e, aes(K_target, auc_external)) +
  geom_hline(yintercept = .687, linetype = 'dashed', colour = 'grey45') +
  annotate('text', x = 47, y = .693, size = 3.2, label = '11-gene = 0.687') +
  geom_line(linewidth = .9, colour = '#3C5488') +
  geom_point(size = 2.6, colour = '#3C5488') +
  scale_x_continuous(breaks = c(10, 20, 30, 40, 50, 60)) +
  scale_y_continuous(limits = c(.58, .72)) +
  labs(x = 'Number of genes in panel', y = 'External AUC (GSE95233)',
       title = 'Subtype-derived signature')
ggsave(file.path(fig_dir, 'F6C_expansion.png'), p6c, width = 4.6, height = 4.1, dpi = 300)

cat('done\n')
cat(sprintf('internal AUC %.4f (%.3f-%.3f)\n', a, ci[1], ci[3]))
cat(sprintf('external AUC %.4f (%.3f-%.3f)\n', a0, ci0[1], ci0[3]))
