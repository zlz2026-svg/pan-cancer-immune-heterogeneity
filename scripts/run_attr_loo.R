# 留存判定: 分析计算 | 复用(审稿要求补 leave-one-out 时直接跑) | 对应技能: 无
# 用法: Rscript scripts/run_attr_loo.R   （项目根执行，约 5 秒）
# S2：leave-one-cancer-out（换癌种）归因稳健性
# 目的：回答"该归因份额是否由某一癌种单独撑起"
# 输出：results/attr_sens/attr_loo_r2.csv（868 行 = 7 签名 x 4 moderator x 31 癌种）
#       results/attr_sens/attr_loo_summary.csv（28 行）
#       results/attr_sens/attr_loo.txt
# 说明：metafor 的 influence() 只给 leave-one-out τ²，不给 leave-one-out R²，
#       因此 null 模型的 τ² 必须在每次剔除后重算；influence() 仅用于交叉校验。

source("scripts/lib/attr_data.R")

dir.create("results/attr_sens", showWarnings = FALSE, recursive = TRUE)
d <- load_attr_data()

# ---- 交叉校验：循环内的模型 τ² 必须与 influence()$tau2.del 一致 ----
check_influence <- function(ds, mod) {
  r <- r2_raw(ds, mod)
  if (is.null(r)) return(NA_real_)
  inf <- tryCatch(influence(r$fit), error = function(e) NULL)
  if (is.null(inf) || is.null(inf$inf$tau2.del)) return(NA_real_)
  manual <- sapply(ds$cancer, function(ca) {
    rr <- r2_raw(ds[ds$cancer != ca, ], mod)
    if (is.null(rr)) NA_real_ else rr$tau2_model
  })
  suppressWarnings(max(abs(manual - as.numeric(inf$inf$tau2.del)), na.rm = TRUE))
}

cat("=== influence() 交叉校验 ===\n")
chk <- c()
for (sg in SIGS) {
  ds <- d[d$signature == sg, ]
  dv <- check_influence(ds, "prolif_abs")
  chk <- c(chk, sprintf("  %-10s max|Δτ²| = %.3e", sg, dv))
}
cat(paste(chk, collapse = "\n"), "\n")
if (any(grepl("e-0[1-9]|e-[1-9][0-9]|NaN", chk)))
  warning("交叉校验偏差偏大，请检查剔除顺序")

# ---- 主循环 ----
loo_rows <- list()
sum_rows <- list()

for (sg in SIGS) {
  ds <- d[d$signature == sg, ]
  for (mn in MODS) {
    full <- r2_raw(ds, mn)
    if (is.null(full)) next
    vals <- sapply(ds$cancer, function(ca) {
      rr <- r2_raw(ds[ds$cancer != ca, ], mn)
      if (is.null(rr)) NA_real_ else rr$raw_R2
    })
    for (i in seq_along(ds$cancer)) {
      loo_rows[[length(loo_rows) + 1]] <- data.frame(
        signature = sg, moderator = mn, dropped_cancer = ds$cancer[i],
        k = nrow(ds) - 1L, raw_R2 = vals[i], stringsAsFactors = FALSE)
    }
    v <- vals[is.finite(vals)]
    sum_rows[[length(sum_rows) + 1]] <- data.frame(
      signature = sg, moderator = mn, k = full$k,
      full_raw_R2 = full$raw_R2,
      loo_min = min(v), loo_q25 = unname(quantile(v, .25)),
      loo_median = median(v), loo_q75 = unname(quantile(v, .75)),
      loo_max = max(v),
      argmin_cancer = ds$cancer[which.min(vals)],
      argmax_cancer = ds$cancer[which.max(vals)],
      n_below_half = sum(v < full$raw_R2 / 2),
      n_nonpos = sum(v <= 0),
      stringsAsFactors = FALSE)
  }
}

loo <- do.call(rbind, loo_rows)
sm  <- do.call(rbind, sum_rows)
write.csv(loo, "results/attr_sens/attr_loo_r2.csv", row.names = FALSE)
write.csv(sm,  "results/attr_sens/attr_loo_summary.csv", row.names = FALSE)

# ---- 文本摘要（核心 7 个模型 + 全部负值模型）----
key_models <- list(c("CD8_cyto","prolif_abs"), c("CAF","prolif_abs"),
                   c("IFNg_path","prolif_abs"), c("TLS","prolif_abs"),
                   c("TAN","estimate_abs"), c("TAN","germ"),
                   c("Prolifer","prolif_abs"))

txt <- c("=== S2 leave-one-cancer-out ===",
         sprintf("生成时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
         sprintf("排除数：每个模型 31 次，共 %d 次重拟合", nrow(loo)),
         "",
         sprintf("%-10s %-13s %8s %8s %8s %8s  %-6s %-6s %s",
                 "signature","moderator","full","LOOmin","LOOmax","median","argmin","argmax","<full/2"))
for (km in key_models) {
  r <- sm[sm$signature == km[1] & sm$moderator == km[2], ]
  if (nrow(r) == 0) next
  txt <- c(txt, sprintf("%-10s %-13s %8.2f %8.2f %8.2f %8.2f  %-6s %-6s %d/%d",
                        r$signature, r$moderator, r$full_raw_R2, r$loo_min,
                        r$loo_max, r$loo_median, r$argmin_cancer, r$argmax_cancer,
                        r$n_below_half, r$k))
}
txt <- c(txt, "", "全部 n_below_half > 0 或 n_nonpos > 0 的模型（稳健性弱点）：")
weak <- sm[sm$n_below_half > 0 | sm$n_nonpos > 0, ]
if (nrow(weak) == 0) {
  txt <- c(txt, "  无")
} else {
  txt <- c(txt, sprintf("  %-10s %-13s full=%6.2f  min=%8.2f(%s)  n_below_half=%d  n_nonpos=%d",
                        weak$signature, weak$moderator, weak$full_raw_R2,
                        weak$loo_min, weak$argmin_cancer, weak$n_below_half, weak$n_nonpos))
}
writeLines(txt, "results/attr_sens/attr_loo.txt")
cat("\n", paste(txt, collapse = "\n"), "\n", sep = "")
cat("\nDONE S2\n")
