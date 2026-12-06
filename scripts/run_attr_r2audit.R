# 留存判定: 分析计算 | 复用(审稿要求复核 R² 口径时直接跑) | 对应技能: 无
# 用法: Rscript scripts/run_attr_r2audit.R   （项目根执行，约 3 秒）
# S1：R² 截断审计
# 目的：披露 metafor 对负 R² 的 floor 处理——主表报 0 的单元格真实值均为负
# 输出：results/attr_sens/r2_raw_audit.csv（28 行）
#       results/attr_sens/r2_raw_audit.txt
# 约束：不修改 results/specB/meta_regression_v5.csv

source("scripts/lib/attr_data.R")

dir.create("results/attr_sens", showWarnings = FALSE, recursive = TRUE)
d <- load_attr_data()

out <- do.call(rbind, lapply(SIGS, function(sg) attr_one_sig(d, sg)))
write.csv(out, "results/attr_sens/r2_raw_audit.csv", row.names = FALSE)

# ---- 验收 1：R2_reported 必须与主表逐位一致 ----
main <- read.csv("results/specB/meta_regression_v5.csv", stringsAsFactors = FALSE)
cmp  <- merge(out[, c("signature","moderator","R2_reported","raw_R2")],
              main[, c("signature","moderator","R2")],
              by = c("signature","moderator"))
if (nrow(cmp) != 28L) stop(sprintf("merge produced %d rows, expected 28", nrow(cmp)))
dev <- max(abs(cmp$R2_reported - cmp$R2), na.rm = TRUE)
cat(sprintf("验收1 max |R2_reported - main$R2| = %.12f\n", dev))
if (!is.finite(dev) || dev > 1e-6)
  stop("R2_reported 与主表不一致：helper 口径偏离 run_meta_v5.R")

# ---- 汇总 ----
n_zero <- sum(out$R2_reported == 0, na.rm = TRUE)
neg    <- out[out$raw_R2 < 0, ]
cat(sprintf("验收2 报告 R2=0 的格子数 = %d（应等于负值个数 %d）\n",
            n_zero, nrow(neg)))
if (n_zero != nrow(neg))
  warning("存在 R2=0 但 raw_R2 非负的格子，需人工检查")

txt <- c(
  "=== S1 R² 截断审计 ===",
  sprintf("生成时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  sprintf("模型数 k = %d（7 签名 x 4 moderator）", nrow(out)),
  sprintf("R² 定义：(tau2_null - tau2_model) / tau2_null x 100"),
  "",
  "报告 R2 = 0 但真实值为负的格子：",
  sprintf("  %-10s %-13s raw_R2 = %8.2f%%", neg$signature, neg$moderator, neg$raw_R2),
  "",
  sprintf("负值区间：[%.2f%%, %.2f%%]", min(neg$raw_R2), max(neg$raw_R2)),
  sprintf("三列合计：null τ² 最大 %.6f / 最小 %.6f",
          max(out$tau2_null), min(out$tau2_null))
)
writeLines(txt, "results/attr_sens/r2_raw_audit.txt")
cat(paste(txt, collapse = "\n"), "\n")
cat("\nDONE S1\n")
