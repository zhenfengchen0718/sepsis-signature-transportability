## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# 70 Rebuild Figures 2-6 at final print size (170 mm) with 600 dpi export
suppressMessages({
  library(ggplot2); library(patchwork); library(pROC); library(survival); library(survminer)
  library(reshape2); library(dplyr); library(IOBR); library(logistf)
})
fig_dir <- file.path(PROJ_ROOT, '08_BMC_submission/Figures')
res_dir <- file.path(PROJ_ROOT, '03_results')

## 170 mm = 6.69 in
W <- 6.69
theme_set(theme_bw(base_size = 8) +
            theme(panel.grid.minor = element_blank(),
                  axis.text = element_text(size = 7),
                  axis.title = element_text(size = 8),
                  plot.title = element_text(size = 8.5, face = 'bold'),
                  strip.text = element_text(size = 7),
                  legend.text = element_text(size = 6.8),
                  legend.title = element_text(size = 7),
                  legend.key.size = unit(0.32, 'cm'),
                  plot.margin = margin(3, 3, 3, 3)))

save_fig <- function(p, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, '.pdf')), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(name, '.tif')), p, width = w, height = h,
         dpi = 600, compression = 'lzw', bg = 'white')
  cat('saved', name, sprintf('(%.2f x %.2f in)', w, h), '\n')
}

## ---------- 通用：把矩阵画成 ggplot 热图 ----------
tile_heat <- function(M, ord, ann, pal, lim = 1, title = NULL) {
  M <- M[ord, ord]
  df <- expand.grid(i = seq_len(nrow(M)), j = seq_len(ncol(M)))
  df$v <- as.vector(M)
  p <- ggplot(df, aes(i, j, fill = v)) +
    geom_raster() +
    scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B',
                         midpoint = lim/2, limits = c(0, lim), guide = 'none') +
    coord_fixed(expand = FALSE) +
    labs(title = title) +
    theme_void(base_size = 8) +
    theme(plot.title = element_text(size = 8, face = 'bold', hjust = .5, margin = margin(b = 1)),
          plot.margin = margin(1, 1, 1, 1))
  p
}

## =========================================================
## Figure 2 — consensus clustering
## =========================================================
clu <- readRDS(file.path(res_dir, 'gse65682_cluster_res.rds'))
cc <- clu$cc
ps <- lapply(2:6, function(k) {
  cl <- cc[[k]]$consensusClass
  tile_heat(cc[[k]]$consensusMatrix, order(cl), NULL, NULL, 1, sprintf('k = %d', k))
})

pac <- read.csv(file.path(res_dir, 'gse65682_PAC.csv'))
pP <- ggplot(pac, aes(k, PAC)) +
  geom_line(colour = '#4DBBD5', linewidth = .6) +
  geom_point(size = 1.1, colour = '#4DBBD5') +
  geom_point(data = subset(pac, k == 4), size = 2, colour = '#E64B35') +
  annotate('text', x = 4.3, y = pac$PAC[pac$k == 4] - 9, label = 'k = 4', size = 2.6, colour = '#E64B35') +
  scale_x_continuous(breaks = 2:6) +
  labs(x = 'Number of clusters', y = 'PAC (%)', title = 'Cluster ambiguity') +
  theme(axis.text = element_text(size = 6.5))

tab <- read.csv(file.path(res_dir, 'gse65682_mars_vs_cluster.csv'), check.names = FALSE)
names(tab)[1] <- 'mars'
long <- melt(tab, id.vars = 'mars', variable.name = 'cluster', value.name = 'n')
pM <- ggplot(long, aes(cluster, mars, fill = n)) +
  geom_tile(colour = 'white', linewidth = .5) +
  geom_text(aes(label = n, fontface = ifelse(n >= 50, 'bold', 'plain')), size = 2.5) +
  scale_fill_gradient(low = 'white', high = '#F4A582', guide = 'none') +
  coord_fixed() +
  labs(x = 'Derived subtype', y = 'Published endotype', title = 'Agreement with Mars1-4') +
  theme_minimal(base_size = 7) +
  theme(panel.grid = element_blank(),
        axis.text = element_text(size = 6.5),
        plot.title = element_text(size = 7.5, face = 'bold'))

f2 <- (ps[[1]] | ps[[2]] | ps[[3]]) / (ps[[4]] | ps[[5]] | pP) / (pM | plot_spacer()) +
  plot_layout(heights = c(1, 1, .95)) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = 9, face = 'bold'))
save_fig(f2, 'Fig2', W, 7.4)

## =========================================================
## Figure 3 — KM + immune heatmap (both ggplot)
## =========================================================
sv <- read.csv(file.path(res_dir, 'gse65682_survival_data.csv'), stringsAsFactors = FALSE)
sv$time28[sv$time28 <= 0] <- .5
sv$cluster <- factor(sv$cluster, levels = paste0('C', 1:4))

fit <- survfit(Surv(time28, death28) ~ cluster, data = sv)
km <- ggsurvplot(fit, data = sv, pval = TRUE, risk.table = TRUE, conf.int = FALSE,
                 palette = c('#4DBBD5', '#E64B35', '#00A087', '#3C5488'),
                 xlab = 'Days', ylab = '28-day survival',
                 ggtheme = theme_bw(base_size = 8),
                 tables.theme = theme_cleantable(base_size = 7),
                 risk.table.height = .26, pval.size = 3, legend = 'top',
                 legend.title = '', legend.labs = paste0('C', 1:4))

expr <- readRDS(file.path(PROJ_ROOT, '01_data/expr_raw.rds'))
pheno <- readRDS(file.path(PROJ_ROOT, '01_data/pheno.rds'))
pheno$cluster <- c(clu$clust_d, clu$clust_v)[pheno$gsm]
keep <- !is.na(pheno$cluster)
E <- expr[, pheno$gsm[keep]]
cl <- pheno$cluster[keep]

mcp <- suppressMessages(deconvo_tme(eset = E, method = 'mcpcounter', tumor = FALSE))
m <- mcp[, -1]
m[] <- lapply(m, function(x) suppressWarnings(as.numeric(x)))
rownames(m) <- mcp[[1]]
z <- t(scale(as.matrix(m)))
z[z > 2.5] <- 2.5; z[z < -2.5] <- -2.5
ord <- order(cl)

dz <- data.frame(gene = rep(rownames(z), ncol(z)),
                 sample = rep(seq_len(ncol(z)), each = nrow(z)),
                 v = as.vector(z))
dz$sample <- factor(dz$sample, levels = seq_len(ncol(z)))
ann <- data.frame(sample = factor(seq_len(ncol(z))), cluster = factor(cl[ord]))
pB <- ggplot(dz, aes(sample, gene, fill = v)) +
  geom_raster() +
  scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B',
                       midpoint = 0, limits = c(-2.5, 2.5), name = 'z') +
  scale_y_discrete(limits = rev(rownames(z))) +
  coord_cartesian(expand = FALSE) +
  labs(x = NULL, y = NULL, title = 'MCPcounter cell-type scores (row z-score)') +
  theme_minimal(base_size = 7) +
  theme(axis.text.x = element_blank(), panel.grid = element_blank(),
        axis.text.y = element_text(size = 6.2),
        plot.title = element_text(size = 7.5, face = 'bold'),
        legend.key.height = unit(.5, 'cm'), legend.key.width = unit(.22, 'cm'))

f3 <- (km$plot / km$table / pB) + plot_layout(heights = c(2.6, .9, 1.5)) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = 9, face = 'bold'))
save_fig(f3, 'Fig3', W, 8.6)

## =========================================================
## Figure 4 — internal ROC, gene heatmap, external ROC
## =========================================================
m_glm <- readRDS(file.path(res_dir, 'gse65682_GLM_model.rds'))
vali <- which(pheno$cohort == 'validation' & !is.na(pheno$cluster))
d <- data.frame(t(expr[m_glm$panel, pheno$gsm[vali]]), check.names = FALSE)
y <- as.integer(pheno$cluster[vali] == 'C3')
pr <- as.numeric(predict(m_glm$fit, newdata = d, type = 'response'))
ro <- roc(y, pr, quiet = TRUE)
a <- as.numeric(auc(ro)); ci <- as.numeric(ci.auc(ro))
pA <- ggplot(data.frame(fpr = 1 - ro$specificities, tpr = ro$sensitivities), aes(fpr, tpr)) +
  geom_line(linewidth = .7, colour = '#E64B35') +
  geom_abline(linetype = 'dashed', colour = 'grey60', linewidth = .3) +
  annotate('text', x = .50, y = .12, size = 2.7, lineheight = .9,
           label = sprintf('AUC %.3f\n(%.3f-%.3f)', a, ci[1], ci[3])) +
  coord_equal() +
  labs(x = '1 - specificity', y = 'Sensitivity', title = 'Internal validation (n = 216)')

panel <- m_glm$panel
hm <- t(scale(t(expr[panel, pheno$gsm[keep]])))
hm[hm > 2] <- 2; hm[hm < -2] <- -2
od2 <- order(cl)
dh <- data.frame(gene = rep(rownames(hm), ncol(hm)),
                 sample = rep(seq_len(ncol(hm)), each = nrow(hm)),
                 v = as.vector(hm[, od2]))
pB4 <- ggplot(dh, aes(sample, gene, fill = v)) +
  geom_raster() +
  scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B',
                       midpoint = 0, limits = c(-2, 2), name = 'z') +
  scale_y_discrete(limits = rev(panel)) +
  coord_cartesian(expand = FALSE) +
  labs(x = NULL, y = NULL, title = '11-gene panel across subtypes') +
  theme_minimal(base_size = 7) +
  theme(axis.text.x = element_blank(), panel.grid = element_blank(),
        axis.text.y = element_text(size = 6.4),
        plot.title = element_text(size = 7.5, face = 'bold'))

P <- readRDS(file.path(res_dir, 'gse95233_scores.rds'))
d0 <- P[!is.na(P$survival) & P$timepoint == 'D01', ]
y0 <- as.integer(d0$survival == 'Non Survivor')
ro0 <- roc(y0, d0$prob, quiet = TRUE)
a0 <- as.numeric(auc(ro0)); ci0 <- as.numeric(ci.auc(ro0))
pC <- ggplot(data.frame(fpr = 1 - ro0$specificities, tpr = ro0$sensitivities), aes(fpr, tpr)) +
  geom_line(linewidth = .7, colour = '#00A087') +
  geom_abline(linetype = 'dashed', colour = 'grey60', linewidth = .3) +
  annotate('text', x = .46, y = .12, size = 2.7, lineheight = .9,
           label = sprintf('AUC %.3f\n(%.3f-%.3f)', a0, ci0[1], ci0[3])) +
  coord_equal() +
  labs(x = '1 - specificity', y = 'Sensitivity', title = 'External (n = 51)')

f4 <- (pA | pC) / pB4 + plot_layout(heights = c(1.15, 1)) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = 9, face = 'bold'))
save_fig(f4, 'Fig4', W, 7.0)

cat('\nFig 2-4 done\n')
