## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# ============================================================
# 03 免疫浸润：MCPcounter / xCell / ESTIMATE + 亚型间差异
# ============================================================
suppressMessages({
  library(IOBR); library(ggplot2); library(reshape2); library(ggpubr)
})

args <- commandArgs(trailingOnly = TRUE)
expr_p  <- if (length(args) >= 1) args[1] else file.path(PROJ_ROOT, 'data/expr_raw.rds')
pheno_p <- if (length(args) >= 2) args[2] else file.path(PROJ_ROOT, 'data/pheno.rds')
clu_p   <- if (length(args) >= 3) args[3] else file.path(PROJ_ROOT, 'results/gse65682_cluster_res.rds')
tag     <- if (length(args) >= 4) args[4] else 'gse65682'

res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')

expr  <- readRDS(expr_p); pheno <- readRDS(pheno_p); clu <- readRDS(clu_p)

clust <- c(clu$clust_d, clu$clust_v)
pheno$cluster <- clust[pheno$gsm]
keep <- !is.na(pheno$cluster)
pheno <- pheno[keep, ]; expr <- expr[, pheno$gsm]
cat('分析样本:', ncol(expr), ' 分群:', paste(names(table(pheno$cluster)),
      table(pheno$cluster), sep = '=', collapse = ' '), '\n')

## ---------- MCPcounter ----------
mcp <- tryCatch(
  deconvo_tme(eset = expr, method = 'mcpcounter', tumor = FALSE),
  error = function(e) { cat('MCPcounter 失败:', conditionMessage(e), '\n'); NULL })

## ---------- ESTIMATE ----------
est <- tryCatch(
  deconvo_tme(eset = expr, method = 'estimate', platform = 'affymetrix'),
  error = function(e) { cat('ESTIMATE 失败:', conditionMessage(e), '\n'); NULL })

## ---------- 汇总打分并做组间检验 ----------
score_block <- function(df, label) {
  if (is.null(df)) return(NULL)
  id <- df[[1]]
  m  <- as.data.frame(df[, -1, drop = FALSE])
  m[] <- lapply(m, function(x) suppressWarnings(as.numeric(x)))
  m <- m[, colSums(is.na(m)) < nrow(m) * 0.5, drop = FALSE]
  m$cluster <- pheno$cluster[match(id, pheno$gsm)]
  m <- m[!is.na(m$cluster), ]
  long <- melt(m, id.vars = 'cluster')
  pv <- sapply(setdiff(names(m), 'cluster'), function(v) {
    x <- m[[v]]; g <- m$cluster
    if (length(unique(g)) < 2) return(NA)
    kruskal.test(x ~ g)$p.value
  })
  out <- data.frame(cell_type = names(pv), p = pv,
                    padj = p.adjust(pv, 'BH'), row.names = NULL)
  out <- out[order(out$p), ]
  write.csv(out, file.path(res_dir, paste0(tag, '_', label, '_kruskal.csv')), row.names = FALSE)
  cat(sprintf('\n--- %s 组间差异 (前 10) ---\n', label)); print(head(out, 10))

  p <- ggplot(long, aes(x = cluster, y = value, fill = cluster)) +
    geom_boxplot(outlier.size = 0.3, alpha = 0.85) +
    facet_wrap(~variable, scales = 'free_y', ncol = 4) +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = 'none') +
    labs(x = NULL, y = 'Score', title = paste0(label, ' by subtype'))
  ggsave(file.path(fig_dir, paste0(tag, '_', label, '_box.png')), p,
         width = 10, height = 8, dpi = 200)
  m
}

mm <- score_block(mcp, 'MCPcounter')
ee <- score_block(est, 'ESTIMATE')

## ---------- 热图（z-score）----------
if (!is.null(mm) && nrow(mm) > 1 && ncol(mm) > 2) {
  mat <- as.matrix(mm[, setdiff(names(mm), 'cluster')])
  mat <- t(scale(mat))
  mat[is.na(mat)] <- 0
  ord <- order(pheno$cluster)
  ann <- data.frame(cluster = factor(pheno$cluster[ord]), row.names = pheno$gsm[ord])
  pal <- c('#4DBBD5', '#E64B35', '#00A087', '#3C5488', '#F39B7F', '#8491B4')
  anno_col <- list(cluster = setNames(pal[seq_along(levels(ann$cluster))], levels(ann$cluster)))
  png(file.path(fig_dir, paste0(tag, '_MCP_heatmap.png')), width = 1800, height = 1200, res = 200)
  pheatmap::pheatmap(mat[, ord, drop = FALSE], cluster_cols = FALSE, show_colnames = FALSE,
                     annotation_col = ann, annotation_colors = anno_col,
                     main = 'MCPcounter (z-score)')
  dev.off()
}
cat('\n[完成] 免疫浸润\n')
