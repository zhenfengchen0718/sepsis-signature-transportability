## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# Fig 5: external validation against de novo severe subgroups
suppressMessages({ library(ggplot2); library(patchwork); library(dplyr) })
res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')

P1 <- readRDS(file.path(res_dir, 'gse95233_scores.rds'))
P2 <- readRDS(file.path(res_dir, 'gse57065_scores.rds'))

## ---------- A: GSE95233 cluster mortality ----------
d1 <- P1[!is.na(P1$survival) & !is.na(P1$ext_cluster), ]
a <- d1 %>% group_by(cluster = ext_cluster) %>%
  summarise(n = n(), deaths = sum(survival == 'Non Survivor'), .groups = 'drop') %>%
  mutate(mort = 100 * deaths / n, sev = mort == max(mort))

pA <- ggplot(a, aes(x = reorder(cluster, -mort), y = mort, fill = sev)) +
  geom_col(width = .68, colour = 'grey30') +
  geom_text(aes(label = sprintf('%d/%d\n(%.1f%%)', deaths, n, mort)),
            vjust = -0.25, size = 3.1, lineheight = .9) +
  scale_fill_manual(values = c(`FALSE` = '#9ECAE1', `TRUE` = '#E64B35'), guide = 'none') +
  scale_y_continuous(limits = c(0, 108), expand = c(0, 0)) +
  labs(x = 'Independently derived cluster', y = '28-day mortality (%)',
       title = 'GSE95233: 51 patients, 4 de novo clusters') +
  theme_bw(base_size = 11) + theme(plot.title = element_text(size = 10.5, face = 'bold'))

## ---------- B: GSE95233 score by outcome ----------
d1b <- d1[d1$survival %in% c('Survivor', 'Non Survivor'), ]
pB <- ggplot(d1b, aes(x = factor(survival, levels = c('Survivor', 'Non Survivor')),
                      y = score_z, fill = survival)) +
  geom_boxplot(width = .55, alpha = .85, outlier.size = .5) +
  geom_jitter(width = .12, size = .7, alpha = .35, colour = 'grey20') +
  scale_fill_manual(values = c(Survivor = '#4DBBD5', `Non Survivor` = '#E64B35'), guide = 'none') +
  labs(x = NULL, y = '11-gene score (z)', title = 'Score versus 28-day outcome') +
  theme_bw(base_size = 11) + theme(plot.title = element_text(size = 10.5, face = 'bold'))

## ---------- C: GSE57065 cluster severity ----------
d2 <- P2[!is.na(P2$ext_cluster), ]
c2 <- d2 %>% group_by(cluster = ext_cluster) %>%
  summarise(n = n(), n_high = sum(saps == 'High', na.rm = TRUE),
            n_ok = sum(!is.na(saps)), .groups = 'drop') %>%
  filter(n_ok > 0) %>% mutate(pct = 100 * n_high / n_ok, sev = pct == max(pct))

pC <- ggplot(c2, aes(x = reorder(cluster, -pct), y = pct, fill = sev)) +
  geom_col(width = .68, colour = 'grey30') +
  geom_text(aes(label = sprintf('%d/%d\n(%.0f%%)', n_high, n_ok, pct)),
            vjust = -0.25, size = 3.1, lineheight = .9) +
  scale_fill_manual(values = c(`FALSE` = '#A8DDB5', `TRUE` = '#E64B35'), guide = 'none') +
  scale_y_continuous(limits = c(0, 108), expand = c(0, 0)) +
  labs(x = 'Independently derived cluster', y = 'SAPS II-high (%)',
       title = 'GSE57065: 82 samples, 4 de novo clusters') +
  theme_bw(base_size = 11) + theme(plot.title = element_text(size = 10.5, face = 'bold'))

## ---------- D: GSE57065 score by severity ----------
d2b <- d2[!is.na(d2$saps), ]
pD <- ggplot(d2b, aes(x = factor(saps, levels = c('Low', 'High')), y = score_z, fill = saps)) +
  geom_boxplot(width = .55, alpha = .85, outlier.size = .5) +
  geom_jitter(width = .12, size = .7, alpha = .35, colour = 'grey20') +
  scale_fill_manual(values = c(Low = '#4DBBD5', High = '#E64B35'), guide = 'none') +
  labs(x = 'SAPS II stratum', y = '11-gene score (z)', title = 'Score versus severity') +
  theme_bw(base_size = 11) + theme(plot.title = element_text(size = 10.5, face = 'bold'))

fig <- (pA | pB) / (pC | pD) +
  plot_annotation(tag_levels = 'A', tag_prefix = '', tag_suffix = '') &
  theme(plot.tag = element_text(size = 14, face = 'bold'))

ggsave(file.path(fig_dir, 'Fig5_external_subgroups.png'), fig,
       width = 9.5, height = 8, dpi = 300, bg = 'white')
cat('saved Fig5\n')

cat('\n=== A 数据 ===\n'); print(as.data.frame(a))
cat('\n=== C 数据 ===\n'); print(as.data.frame(c2))
