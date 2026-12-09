## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# 73 Build Additional file 1 as a single publication-quality PDF
suppressMessages({ library(ggplot2); library(patchwork) })
res_dir <- file.path(PROJ_ROOT, '03_results')
out_dir <- file.path(PROJ_ROOT, '08_BMC_submission/Additional_files')

clu <- readRDS(file.path(res_dir, 'gse65682_cluster_res.rds'))
cc <- clu$cc
pac <- read.csv(file.path(res_dir, 'gse65682_PAC.csv'))

W <- 6.69; H <- 6.2
pal <- c('#4DBBD5', '#E64B35', '#00A087', '#3C5488', '#F39B7F', '#8491B4')

page_k <- function(k) {
  M <- cc[[k]]$consensusMatrix
  cl <- cc[[k]]$consensusClass
  ord <- order(cl)
  df <- expand.grid(i = seq_len(nrow(M)), j = seq_len(ncol(M)))
  df$v <- as.vector(M[ord, ord])

  p1 <- ggplot(df, aes(i, j, fill = v)) +
    geom_raster() +
    scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B',
                         midpoint = .5, limits = c(0, 1), name = 'Consensus') +
    coord_fixed(expand = FALSE) +
    labs(title = sprintf('Consensus matrix, k = %d', k),
         x = 'Samples (ordered by assigned cluster)', y = 'Samples') +
    theme_minimal(base_size = 9) +
    theme(panel.grid = element_blank(),
          plot.title = element_text(face = 'bold', size = 10),
          axis.text = element_text(size = 8),
          legend.key.height = unit(.7, 'cm'))

  bar <- data.frame(x = seq_along(cl), cl = factor(paste0('C', cl[ord])))
  p2 <- ggplot(bar, aes(x, 1, fill = cl)) +
    geom_raster() +
    scale_fill_manual(values = setNames(pal[seq_len(k)], paste0('C', seq_len(k))), name = NULL) +
    coord_cartesian(expand = FALSE) +
    labs(x = NULL, y = NULL, title = 'Assigned cluster') +
    theme_void(base_size = 8) +
    theme(plot.title = element_text(size = 8, hjust = 0),
          legend.position = 'bottom', legend.key.size = unit(.3, 'cm'),
          legend.text = element_text(size = 7))

  (p1 / p2) + plot_layout(heights = c(1, .12))
}

pdf(file.path(out_dir, 'Additional_file_1.pdf'), width = W, height = H, onefile = TRUE)
for (k in 2:6) {
  print(page_k(k))
}
## 最后一页：PAC 与簇大小汇总
tab <- do.call(rbind, lapply(2:6, function(k) {
  tb <- table(cc[[k]]$consensusClass)
  data.frame(k = k,
             PAC = pac$PAC[pac$k == k],
             sizes = paste(names(tb), tb, sep = '=', collapse = '  '))
}))
pP <- ggplot(tab, aes(k, PAC)) +
  geom_line(colour = '#4DBBD5', linewidth = .8) + geom_point(size = 2, colour = '#4DBBD5') +
  geom_point(data = subset(tab, k == 4), size = 3.4, colour = '#E64B35') +
  scale_x_continuous(breaks = 2:6) +
  labs(x = 'Number of clusters (k)', y = 'Proportion of ambiguous clustering (%)',
       title = 'Cluster ambiguity') +
  theme_bw(base_size = 9)

## 簇大小表（用 geom_text 绘制，避免依赖额外包）
lab <- data.frame(
  y = rev(seq_len(nrow(tab))),
  k = sprintf('k = %d', tab$k),
  pac = sprintf('%.1f%%', tab$PAC),
  sz = gsub('  +', '  ', tab$sizes)
)
pT <- ggplot(lab) +
  annotate('text', x = 0.05, y = max(lab$y) + 0.8, label = 'Cluster sizes', hjust = 0,
           size = 3.1, fontface = 'bold') +
  geom_text(aes(x = 0.05, y = y, label = k), hjust = 0, size = 2.7) +
  geom_text(aes(x = 0.95, y = y, label = sz), hjust = 0, size = 2.7) +
  scale_x_continuous(limits = c(0, 3.2)) +
  scale_y_continuous(limits = c(0.4, max(lab$y) + 1.4)) +
  theme_void(base_size = 9)

print(pP / pT + plot_layout(heights = c(1.6, 1)))
dev.off()
cat('saved Additional_file_1.pdf\n')
print(tab)
