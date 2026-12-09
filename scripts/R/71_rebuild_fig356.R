## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# 71 Fig3 fix + Fig5 + Fig6 at final print size
suppressMessages({
  library(ggplot2); library(patchwork); library(survival); library(survminer)
  library(dplyr); library(pROC); library(IOBR)
})
fig_dir <- file.path(PROJ_ROOT, '08_BMC_submission/Figures')
res_dir <- file.path(PROJ_ROOT, '03_results')
W <- 6.69
theme_set(theme_bw(base_size = 8) +
            theme(panel.grid.minor = element_blank(),
                  axis.text = element_text(size = 7),
                  axis.title = element_text(size = 8),
                  plot.title = element_text(size = 8.5, face = 'bold'),
                  legend.text = element_text(size = 6.8),
                  plot.margin = margin(3, 3, 3, 3)))

save_fig <- function(p, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, '.pdf')), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(name, '.tif')), p, width = w, height = h,
         dpi = 600, compression = 'lzw', bg = 'white')
  cat('saved', name, '\n')
}

## ================= Figure 3 =================
clu <- readRDS(file.path(res_dir, 'gse65682_cluster_res.rds'))
expr <- readRDS(file.path(PROJ_ROOT, '01_data/expr_raw.rds'))
pheno <- readRDS(file.path(PROJ_ROOT, '01_data/pheno.rds'))
pheno$cluster <- c(clu$clust_d, clu$clust_v)[pheno$gsm]
keep <- !is.na(pheno$cluster)

sv <- read.csv(file.path(res_dir, 'gse65682_survival_data.csv'), stringsAsFactors = FALSE)
sv$time28[sv$time28 <= 0] <- .5
sv$cluster <- factor(sv$cluster, levels = paste0('C', 1:4))

## KM 主图（不含风险表），避免 survminer 表格主题冲突
fit <- survfit(Surv(time28, death28) ~ cluster, data = sv)
km <- ggsurvplot(fit, data = sv, pval = TRUE, risk.table = FALSE, conf.int = FALSE,
                 palette = c('#4DBBD5', '#E64B35', '#00A087', '#3C5488'),
                 xlab = 'Days', ylab = '28-day survival',
                 ggtheme = theme_bw(base_size = 8),
                 pval.size = 2.8, legend = 'top',
                 legend.title = '', legend.labs = paste0('C', 1:4))
km$plot <- km$plot + labs(tag = 'A') +
  theme(legend.text = element_text(size = 6.5), legend.key.size = unit(.3, 'cm'),
        plot.tag = element_text(size = 9, face = 'bold'))

## 手工绘制风险表（数字来自同一 survfit 对象）
tt <- summary(fit, times = c(0, 10, 20, 30), extend = TRUE)
risk <- data.frame(cluster = rep(paste0('C', 1:4), each = 4),
                   time = rep(c(0, 10, 20, 30), 4),
                   n = as.integer(tt$n.risk))
risk$cluster <- factor(risk$cluster, levels = rev(paste0('C', 1:4)))
pTab <- ggplot(risk, aes(time, cluster, label = n)) +
  geom_text(size = 2.6, colour = 'grey15') +
  scale_x_continuous(limits = c(-1, 31), breaks = c(0, 10, 20, 30)) +
  labs(x = NULL, y = NULL, title = 'Number at risk') +
  theme_minimal(base_size = 7) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 6.5),
        plot.title = element_text(size = 7, face = 'bold', hjust = 0),
        plot.margin = margin(2, 4, 2, 6))

E <- expr[, pheno$gsm[keep]]
cl <- pheno$cluster[keep]
mcp <- suppressMessages(deconvo_tme(eset = E, method = 'mcpcounter', tumor = FALSE))
m <- mcp[, -1]
m[] <- lapply(m, function(x) suppressWarnings(as.numeric(x)))
rownames(m) <- mcp[[1]]
z <- t(scale(as.matrix(m))); z[z > 2.5] <- 2.5; z[z < -2.5] <- -2.5
ord <- order(cl)

dz <- data.frame(gene = rep(rownames(z), ncol(z)),
                 sample = rep(seq_len(ncol(z)), each = nrow(z)),
                 v = as.vector(z))
pB <- ggplot(dz, aes(sample, gene, fill = v)) +
  geom_raster() +
  scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B',
                       midpoint = 0, limits = c(-2.5, 2.5), name = 'z') +
  scale_y_discrete(limits = rev(rownames(z))) +
  coord_cartesian(expand = FALSE) +
  labs(x = 'Samples ordered by subtype', y = NULL,
       title = 'MCPcounter cell-type scores (row z-score)') +
  theme_minimal(base_size = 7) +
  theme(axis.text.x = element_blank(), panel.grid = element_blank(),
        axis.text.y = element_text(size = 6.2),
        plot.title = element_text(size = 7.5, face = 'bold'))

pB <- pB + labs(tag = 'B') + theme(plot.tag = element_text(size = 9, face = 'bold'))

f3 <- (km$plot / pTab / pB) + plot_layout(heights = c(2.4, .5, 1.4)) &
  theme(plot.tag = element_text(size = 9, face = 'bold'))
save_fig(f3, 'Fig3', W, 7.2)

## ================= Figure 5 =================
P1 <- readRDS(file.path(res_dir, 'gse95233_scores.rds'))
P2 <- readRDS(file.path(res_dir, 'gse57065_scores.rds'))

d1 <- P1[!is.na(P1$survival) & !is.na(P1$ext_cluster), ]
a <- d1 %>% group_by(cluster = ext_cluster) %>%
  summarise(n = n(), deaths = sum(survival == 'Non Survivor'), .groups = 'drop') %>%
  mutate(mort = 100 * deaths / n, sev = mort == max(mort))

pA <- ggplot(a, aes(reorder(cluster, -mort), mort, fill = sev)) +
  geom_col(width = .66, colour = 'grey30', linewidth = .25) +
  geom_text(aes(label = sprintf('%d/%d', deaths, n)), vjust = -.3, size = 2.5) +
  scale_fill_manual(values = c(`FALSE` = '#9ECAE1', `TRUE` = '#E64B35'), guide = 'none') +
  scale_y_continuous(limits = c(0, 110), expand = c(0, 0)) +
  labs(x = 'Cluster', y = '28-day mortality (%)', title = 'GSE95233: severe cluster') +
  theme(axis.text.x = element_text(size = 6.5))

d1b <- d1[d1$survival %in% c('Survivor', 'Non Survivor'), ]
pB <- ggplot(d1b, aes(factor(survival, levels = c('Survivor', 'Non Survivor')), score_z, fill = survival)) +
  geom_boxplot(width = .5, alpha = .85, outlier.size = .3, linewidth = .25) +
  geom_jitter(width = .1, size = .35, alpha = .4, colour = 'grey20') +
  scale_fill_manual(values = c(Survivor = '#4DBBD5', `Non Survivor` = '#E64B35'), guide = 'none') +
  labs(x = NULL, y = 'Score (z)', title = 'GSE95233: score vs outcome') +
  theme(axis.text.x = element_text(size = 6.5))

d2 <- P2[!is.na(P2$ext_cluster), ]
c2 <- d2 %>% group_by(cluster = ext_cluster) %>%
  summarise(n_high = sum(saps == 'High', na.rm = TRUE), n_ok = sum(!is.na(saps)), .groups = 'drop') %>%
  filter(n_ok > 0) %>% mutate(pct = 100 * n_high / n_ok, sev = pct == max(pct))

pC <- ggplot(c2, aes(reorder(cluster, -pct), pct, fill = sev)) +
  geom_col(width = .66, colour = 'grey30', linewidth = .25) +
  geom_text(aes(label = sprintf('%d/%d', n_high, n_ok)), vjust = -.3, size = 2.5) +
  scale_fill_manual(values = c(`FALSE` = '#A8DDB5', `TRUE` = '#E64B35'), guide = 'none') +
  scale_y_continuous(limits = c(0, 110), expand = c(0, 0)) +
  labs(x = 'Cluster', y = 'SAPS II-high (%)', title = 'GSE57065: severe cluster') +
  theme(axis.text.x = element_text(size = 6.5))

d2b <- d2[!is.na(d2$saps), ]
pD <- ggplot(d2b, aes(factor(saps, levels = c('Low', 'High')), score_z, fill = saps)) +
  geom_boxplot(width = .5, alpha = .85, outlier.size = .3, linewidth = .25) +
  geom_jitter(width = .1, size = .35, alpha = .4, colour = 'grey20') +
  scale_fill_manual(values = c(Low = '#4DBBD5', High = '#E64B35'), guide = 'none') +
  labs(x = 'SAPS II', y = 'Score (z)', title = 'GSE57065: score vs severity') +
  theme(axis.text.x = element_text(size = 6.5))

f5 <- (pA | pB) / (pC | pD) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = 9, face = 'bold'))
save_fig(f5, 'Fig5', W, 4.9)

## ================= Figure 6 =================
y  <- as.integer(d1$survival == 'Non Survivor')
d0 <- P1[!is.na(P1$survival) & P1$timepoint == 'D01', ]
y0 <- as.integer(d0$survival == 'Non Survivor')
brier <- function(yy, pp) mean((yy - pp)^2)
fitl <- glm(y0 ~ qlogis(d0$prob), family = binomial)
b <- coef(fitl)[2]
p_cal <- plogis(coef(fitl)[1] + b * qlogis(d0$prob))
agg <- data.frame(pred = p_cal, obs = y0) %>% mutate(bin = ntile(pred, 5)) %>%
  group_by(bin) %>% summarise(pred = mean(pred), obs = mean(obs), n = n(), .groups = 'drop')

p6a <- ggplot(data.frame(pred = p_cal, obs = y0), aes(pred, obs)) +
  geom_abline(linetype = 'dashed', colour = 'grey55', linewidth = .3) +
  geom_smooth(method = 'loess', span = 1.3, se = FALSE, colour = '#E64B35', linewidth = .55) +
  geom_point(data = agg, aes(size = n), colour = '#E64B35') +
  scale_size_area(max_size = 2.6, guide = 'none') +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  annotate('text', x = .03, y = .97, hjust = 0, vjust = 1, size = 2.4, lineheight = .95,
           label = sprintf('slope = %.3f\nBrier %.3f \u2192 %.3f', b, brier(y0, d0$prob), brier(y0, p_cal))) +
  labs(x = 'Predicted mortality', y = 'Observed mortality', title = 'Recalibration')

l <- read.csv(file.path(res_dir, 'expanded_panel_lodo.csv'))
l$direction <- factor(l$direction, levels = c('65682->95233', '95233->65682'),
                      labels = c('Train 65682 \u2192 test 95233', 'Train 95233 \u2192 test 65682'))
p6b <- ggplot(l, aes(K_target, auc, colour = direction, shape = direction)) +
  geom_hline(yintercept = .5, linetype = 'dotted', colour = 'grey55', linewidth = .3) +
  geom_line(linewidth = .5) + geom_point(size = 1.4) +
  scale_colour_manual(values = c('#E64B35', '#4DBBD5'), name = NULL) +
  scale_shape_manual(values = c(16, 17), name = NULL) +
  scale_x_continuous(breaks = c(10, 20, 30, 40, 50)) +
  scale_y_continuous(limits = c(.45, 1), breaks = seq(.5, 1, .1)) +
  labs(x = 'Genes in panel', y = 'LODO AUC', title = 'Outcome-derived') +
  theme(legend.position = 'top', legend.direction = 'vertical',
        legend.text = element_text(size = 6), legend.key.size = unit(.3, 'cm'),
        legend.margin = margin(0, 0, -2, 0))

e <- read.csv(file.path(res_dir, 'subtype_panel_expand.csv'))
p6c <- ggplot(e, aes(K_target, auc_external)) +
  geom_hline(yintercept = .687, linetype = 'dashed', colour = 'grey45', linewidth = .3) +
  annotate('text', x = 45, y = .694, size = 2.2, label = '11-gene: 0.687') +
  geom_line(linewidth = .5, colour = '#3C5488') + geom_point(size = 1.4, colour = '#3C5488') +
  scale_x_continuous(breaks = c(10, 20, 30, 40, 50, 60)) +
  scale_y_continuous(limits = c(.58, .72)) +
  labs(x = 'Genes in panel', y = 'External AUC', title = 'Subtype-derived')

f6 <- (p6a | p6b | p6c) + plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = 9, face = 'bold'))
save_fig(f6, 'Fig6', W, 2.6)
cat('\nFig 3/5/6 done\n')
