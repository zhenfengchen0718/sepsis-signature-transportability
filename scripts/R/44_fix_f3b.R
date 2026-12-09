## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# 44 Rebuild Fig 3B heatmap (clear colour scale, visible annotation, ordered blocks)
suppressMessages({ library(IOBR); library(pheatmap) })
res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')

expr  <- readRDS(file.path(PROJ_ROOT, 'data/expr_raw.rds'))
pheno <- readRDS(file.path(PROJ_ROOT, 'data/pheno.rds'))
clu   <- readRDS(file.path(res_dir, 'gse65682_cluster_res.rds'))
pheno$cluster <- c(clu$clust_d, clu$clust_v)[pheno$gsm]
keep <- !is.na(pheno$cluster)
E <- expr[, pheno$gsm[keep]]
cl <- pheno$cluster[keep]

mcp <- suppressMessages(deconvo_tme(eset = E, method = 'mcpcounter', tumor = FALSE))
m <- mcp[, -1]
m[] <- lapply(m, function(x) suppressWarnings(as.numeric(x)))
rownames(m) <- mcp[[1]]

## 行=细胞类型, 列=样本；按细胞类型 z 标准化并截断
z <- t(scale(as.matrix(m)))
z[z > 2.5] <- 2.5; z[z < -2.5] <- -2.5

ord <- order(cl)
z <- z[, ord]
ann <- data.frame(cluster = factor(cl[ord]), row.names = colnames(z))
pal <- c('#4DBBD5', '#E64B35', '#00A087', '#3C5488')

png(file.path(fig_dir, 'F3B_immune_heatmap.png'), width = 2400, height = 1100, res = 300)
pheatmap(z, cluster_cols = FALSE, cluster_rows = TRUE, show_colnames = FALSE,
         annotation_col = ann,
         annotation_colors = list(cluster = setNames(pal, levels(ann$cluster))),
         color = colorRampPalette(c('#2166AC', 'white', '#B2182B'))(101),
         breaks = seq(-2.5, 2.5, length.out = 102),
         main = 'MCPcounter cell-type scores across subtypes (row z-score)',
         fontsize = 9, fontsize_row = 8.5,
         border_color = NA, annotation_names_col = FALSE)
dev.off()
cat('saved F3B_immune_heatmap.png\n')
