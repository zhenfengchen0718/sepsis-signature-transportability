## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# Fig 2: consensus clustering composite
suppressMessages({ library(ggplot2); library(patchwork); library(reshape2) })
res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')

clu <- readRDS(file.path(res_dir, 'gse65682_cluster_res.rds'))
cc <- clu$cc

mk_matrix_plot <- function(k) {
  M <- cc[[k]]$consensusMatrix
  cl <- cc[[k]]$consensusClass
  ord <- order(cl)
  M <- M[ord, ord]
  df <- expand.grid(i = seq_len(nrow(M)), j = seq_len(ncol(M)))
  df$v <- as.vector(M)
  ggplot(df, aes(i, j, fill = v)) +
    geom_raster() +
    scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B',
                         midpoint = 0.5, limits = c(0, 1), guide = 'none') +
    coord_fixed() +
    labs(x = NULL, y = NULL, title = sprintf('k = %d', k)) +
    theme_void(base_size = 9) +
    theme(plot.title = element_text(hjust = .5, size = 10, face = 'bold'))
}

ps <- lapply(2:6, mk_matrix_plot)

## PAC curve
pac <- read.csv(file.path(res_dir, 'gse65682_PAC.csv'))
pP <- ggplot(pac, aes(k, PAC)) +
  geom_line(colour = '#4DBBD5', linewidth = 1) +
  geom_point(size = 2.4, colour = '#4DBBD5') +
  geom_point(data = subset(pac, k == 4), size = 3.6, colour = '#E64B35') +
  annotate('text', x = 4.45, y = pac$PAC[pac$k == 4] + 5,
           label = 'k = 4\n(primary)', size = 3.1, colour = '#E64B35', hjust = 0) +
  scale_x_continuous(breaks = 2:6) +
  labs(x = 'Number of clusters (k)', y = 'Proportion of ambiguous clustering (%)',
       title = 'Ambiguity versus k') +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(size = 10, face = 'bold'))

## Mars cross-tabulation
tab <- read.csv(file.path(res_dir, 'gse65682_mars_vs_cluster.csv'), check.names = FALSE)
names(tab)[1] <- 'mars'
long <- melt(tab, id.vars = 'mars', variable.name = 'cluster', value.name = 'n')
pM <- ggplot(long, aes(cluster, mars, fill = n)) +
  geom_tile(colour = 'white', linewidth = .8) +
  geom_text(aes(label = n, fontface = ifelse(n >= 50, 'bold', 'plain')), size = 3.6) +
  scale_fill_gradient(low = 'white', high = '#F4A582') +
  labs(x = 'Derived subtype', y = 'Published endotype',
       title = 'Agreement with Mars1–4') +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(size = 10, face = 'bold'),
        panel.grid = element_blank())

fig <- (ps[[1]] | ps[[2]] | ps[[3]]) /
       (ps[[4]] | ps[[5]] | pP) /
       pM +
  plot_layout(heights = c(1, 1, 0.95)) +
  plot_annotation(tag_levels = 'A', tag_prefix = '', tag_suffix = '') &
  theme(plot.tag = element_text(size = 13, face = 'bold'))

ggsave(file.path(fig_dir, 'Fig2_consensus_clustering.png'), fig,
       width = 10, height = 9.2, dpi = 300, bg = 'white')
cat('saved Fig2\n')
cat('\n=== 各 k 的最小类样本数 ===\n')
for (k in 2:6) cat(sprintf('k=%d: %s\n', k, paste(table(cc[[k]]$consensusClass), collapse = '/')))
