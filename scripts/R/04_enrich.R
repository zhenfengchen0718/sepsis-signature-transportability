## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# ============================================================
# 04 亚型间差异表达 + 功能富集
# ============================================================
suppressMessages({
  library(limma); library(clusterProfiler); library(org.Hs.eg.db)
  library(ggplot2); library(enrichplot)
})

args <- commandArgs(trailingOnly = TRUE)
expr_p  <- if (length(args) >= 1) args[1] else file.path(PROJ_ROOT, 'data/expr_raw.rds')
pheno_p <- if (length(args) >= 2) args[2] else file.path(PROJ_ROOT, 'data/pheno.rds')
clu_p   <- if (length(args) >= 3) args[3] else file.path(PROJ_ROOT, 'results/gse65682_cluster_res.rds')
tag     <- if (length(args) >= 4) args[4] else 'gse65682'
ref     <- if (length(args) >= 5) args[5] else NA   # 参照亚型，如 "C2"

res_dir <- file.path(PROJ_ROOT, 'results')
fig_dir <- file.path(PROJ_ROOT, 'figures')

expr  <- readRDS(expr_p); pheno <- readRDS(pheno_p); clu <- readRDS(clu_p)
clust <- c(clu$clust_d, clu$clust_v)
pheno$cluster <- clust[pheno$gsm]
keep <- !is.na(pheno$cluster); pheno <- pheno[keep, ]; expr <- expr[, pheno$gsm]

grp <- factor(pheno$cluster)
if (is.na(ref)) ref <- names(sort(table(grp), decreasing = TRUE))[1]
cat('参照亚型:', ref, ' 分组:', paste(levels(grp), table(grp), sep='=', collapse=' '), '\n')

design <- model.matrix(~ 0 + grp)
colnames(design) <- levels(grp)
fit <- eBayes(lmFit(expr, design))

## 每个亚型 vs 其余
all_res <- list()
for (k in levels(grp)[levels(grp) != ref]) {
  cm <- makeContrasts(contrasts = paste0(k, ' - ', ref), levels = design)
  f2 <- eBayes(contrasts.fit(fit, cm))
  tt <- topTable(f2, number = Inf, sort.by = 'P')   # 注意 limma 4.x 无 ID 列
  tt$gene <- rownames(tt)
  all_res[[k]] <- tt
  write.csv(tt, file.path(res_dir, paste0(tag, '_DEG_', k, '_vs_', ref, '.csv')), row.names = FALSE)
  cat(sprintf('%s vs %s : 上调 %d / 下调 %d (FDR<0.05, |logFC|>0.5)\n', k, ref,
              sum(tt$adj.P.Val < 0.05 & tt$logFC > 0.5),
              sum(tt$adj.P.Val < 0.05 & tt$logFC < -0.5)))
}

## ---------- 富集 ----------
main <- all_res[[1]]
deg <- main[main$adj.P.Val < 0.05 & abs(main$logFC) > 0.5, ]
if (nrow(deg) < 10) {
  cat('差异基因过少，用全部基因排序做 GSEA 式富集\n')
  gene_list <- sort(setNames(main$t, main$gene), decreasing = TRUE)
} else {
  eg <- suppressWarnings(suppressMessages(
    clusterProfiler::bitr(deg$gene, 'SYMBOL', 'ENTREZID', org.Hs.eg.db)))
  cat('可映射差异基因:', nrow(eg), '\n')
  for (ont in c('BP', 'MF', 'CC')) {
    go <- enrichGO(eg$ENTREZID, OrgDb = org.Hs.eg.db, ont = ont,
                   pvalueCutoff = 0.05, readable = TRUE)
    if (!is.null(go) && nrow(as.data.frame(go)) > 0) {
      write.csv(as.data.frame(go),
                file.path(res_dir, paste0(tag, '_GO_', ont, '.csv')), row.names = FALSE)
      p <- dotplot(go, showCategory = 15) + ggtitle(paste('GO', ont))
      ggsave(file.path(fig_dir, paste0(tag, '_GO_', ont, '.png')), p,
             width = 9, height = 6, dpi = 200)
      cat(ont, '通路数:', nrow(as.data.frame(go)), '\n')
    }
  }
  kk <- tryCatch(enrichKEGG(eg$ENTREZID, organism = 'hsa', pvalueCutoff = 0.05),
                 error = function(e) NULL)
  if (!is.null(kk) && nrow(as.data.frame(kk)) > 0) {
    write.csv(as.data.frame(kk), file.path(res_dir, paste0(tag, '_KEGG.csv')), row.names = FALSE)
    ggsave(file.path(fig_dir, paste0(tag, '_KEGG.png')),
           dotplot(kk, showCategory = 15) + ggtitle('KEGG'), width = 9, height = 6, dpi = 200)
    cat('KEGG 通路数:', nrow(as.data.frame(kk)), '\n')
  } else cat('KEGG 无显著结果（需联网）\n')
}
cat('\n[完成] 差异表达与富集\n')
