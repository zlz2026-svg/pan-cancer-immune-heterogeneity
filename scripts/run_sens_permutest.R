# Permutation tests for the key sensitivity models (grade / DSS versions)
# Mirrors run_permutest.R but for results/sens_grade_dss/per_cancer_sens.csv
library(metafor)

# 2026-12-25 (A9): 固定种子（与主分析 run_permutest.R 同一预置种子）；
# 只跑一次，结果如实入稿。
set.seed(20261128)

res <- read.csv("results/sens_grade_dss/per_cancer_sens.csv")
mods <- read.csv("results/specB/moderators_abs.csv")
res <- merge(res, mods, by = "cancer", all.x = TRUE)

# key sensitivity models to permutation-test
targets <- list(
  c("CD8_cyto","prolif_abs","B2_grade"),
  c("CD8_cyto","prolif_abs","B2_dss"),
  c("IFNg_path","prolif_abs","B2_grade"),
  c("IFNg_path","prolif_abs","B2_dss"),
  c("CAF","prolif_abs","B2_grade"),
  c("TLS","prolif_abs","B2_grade"),
  c("TLS","prolif_abs","B2_dss"),
  c("TAN","estimate_abs","B2_grade"),
  c("TAN","estimate_abs","B2_dss"),
  # 2026-12-25 (A9): CAF 的 DSS 值在 Table S3 中已有报告（0.053），
  # 但旧 target 列表漏了它；补在列表末尾以保持前面各项的随机流不变。
  c("CAF","prolif_abs","B2_dss")
)

out <- c()
for (t in targets) {
  nm <- t[1]; mn <- t[2]; ver <- t[3]
  d <- res[res$signature == nm & res$version == ver & is.finite(res$beta) & res$se > 0, ]
  if (nrow(d) < 8) { out <- c(out, sprintf("%s ~ %s (%s): skip (k=%d)", nm, mn, ver, nrow(d))); next }
  fit <- rma(yi = beta, sei = se, mods = as.formula(paste("~", mn)), data = d, method = "REML")
  pt <- tryCatch(permutest(fit, iter = 2000, exact = FALSE), error = function(e) NULL)
  if (is.null(pt)) { out <- c(out, sprintf("%s ~ %s (%s): permutest FAILED", nm, mn, ver)); next }
  # permutest pval: intercept + slope; take the slope (last)
  pslope <- tail(pt$pval, 1)
  out <- c(out, sprintf("%s ~ %s (%s, k=%d): perm_p=%.4f (z p=%.4f)", nm, mn, ver, nrow(d), pslope, tail(fit$pval, 1)))
}
writeLines(out, "results/sens_grade_dss/sens_permutest.txt")
cat(out, sep = "\n")
cat("\nDONE\n")
