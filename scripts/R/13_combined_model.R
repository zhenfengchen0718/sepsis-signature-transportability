## ------------------------------------------------------------------
## Project root: override with the environment variable SEPSIS_PROJ_ROOT
## ------------------------------------------------------------------
if (!exists("PROJ_ROOT")) {
  PROJ_ROOT <- Sys.getenv("SEPSIS_PROJ_ROOT", unset = normalizePath("."))
}

# 13 组合模型：11 基因得分 + 临床变量（年龄、性别）
suppressMessages({ library(pROC); library(glmnet) })
set.seed(2026)
res_dir <- file.path(PROJ_ROOT, 'results')

cv_auc <- function(X, y, folds = 5, alpha = 0) {
  fold <- integer(nrow(X))
  for (k in unique(y)) { i <- which(y == k); fold[i] <- sample(rep(1:folds, length.out = length(i))) }
  out <- numeric(folds)
  for (f in 1:folds) {
    tr <- fold != f; te <- fold == f
    if (ncol(X) == 1) {
      df <- data.frame(y = y[tr], x = X[tr, 1])
      m <- glm(y ~ x, data = df, family = binomial)
      pr <- predict(m, newdata = data.frame(x = X[te, 1]), type = 'response')
    } else {
      m <- cv.glmnet(X[tr, , drop = FALSE], y[tr], family = 'binomial', alpha = alpha,
                     lambda = exp(seq(-5, 0, length.out = 40)))
      pr <- as.numeric(predict(m, newx = X[te, , drop = FALSE], s = 'lambda.min', type = 'response'))
    }
    out[f] <- as.numeric(auc(roc(y[te], pr, quiet = TRUE, direction = '<')))
  }
  c(mean = mean(out), sd = sd(out))
}

## ---------- GSE95233 ----------
P <- readRDS(file.path(res_dir, 'gse95233_scores.rds'))
P$y <- as.integer(P$survival == 'Non Survivor')
d <- P[!is.na(P$y), ]
d$age <- as.numeric(d$age)
d$sex <- as.integer(d$gender != 'F')

set.seed(7)
X1 <- matrix(scale(d$score_z), ncol = 1, dimnames = list(NULL, 'score'))
X2 <- cbind(X1, age = scale(d$age)[, 1], sex = d$sex)
a1 <- cv_auc(X1, d$y); a2 <- cv_auc(X2, d$y)
cat('=== GSE95233（结局：院内死亡，n=102）===\n')
cat(sprintf('  仅 11 基因得分        CV AUC = %.3f ± %.3f\n', a1[1], a1[2]))
cat(sprintf('  得分 + 年龄 + 性别    CV AUC = %.3f ± %.3f\n', a2[1], a2[2]))

## 临床变量单独
X3 <- cbind(age = scale(d$age)[, 1], sex = d$sex)
a3 <- cv_auc(X3, d$y)
cat(sprintf('  仅年龄 + 性别         CV AUC = %.3f ± %.3f\n', a3[1], a3[2]))

## ---------- GSE57065 ----------
P2 <- readRDS(file.path(res_dir, 'gse57065_scores.rds'))
P2$y <- as.integer(P2$saps == 'High')
d2 <- P2[!is.na(P2$y), ]
d2$age <- as.numeric(gsub('[^0-9]', '', d2$age))
d2$sex <- as.integer(grepl('MALE', d2$gender))

X1b <- matrix(scale(d2$score_z), ncol = 1, dimnames = list(NULL, 'score'))
X2b <- cbind(X1b, age = scale(d2$age)[, 1], sex = d2$sex)
b1 <- cv_auc(X1b, d2$y); b2 <- cv_auc(X2b, d2$y)
cat('\n=== GSE57065（结局：SAPSII-High，n=82）===\n')
cat(sprintf('  仅 11 基因得分        CV AUC = %.3f ± %.3f\n', b1[1], b1[2]))
cat(sprintf('  得分 + 年龄 + 性别    CV AUC = %.3f ± %.3f\n', b2[1], b2[2]))

## ---------- 汇总 ----------
lines <- c(
  '组合模型：11 基因 + 临床变量',
  '=============================',
  '',
  'GSE95233（院内死亡，n=102）：',
  sprintf('  仅得分             CV AUC = %.3f ± %.3f', a1[1], a1[2]),
  sprintf('  仅年龄+性别        CV AUC = %.3f ± %.3f', a3[1], a3[2]),
  sprintf('  得分+年龄+性别     CV AUC = %.3f ± %.3f', a2[1], a2[2]),
  '',
  'GSE57065（SAPSII-High，n=82）：',
  sprintf('  仅得分             CV AUC = %.3f ± %.3f', b1[1], b1[2]),
  sprintf('  得分+年龄+性别     CV AUC = %.3f ± %.3f', b2[1], b2[2])
)
writeLines(lines, file.path(res_dir, 'combined_model_result.txt'))
cat('\n'); cat(paste(lines, collapse = '\n'), '\n')
