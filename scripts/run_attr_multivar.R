# 留存判定: 分析计算 | 复用(审稿质疑方法选择时直接跑) | 对应技能: 无
# 用法: Rscript scripts/run_attr_multivar.R   （项目根执行，约 6 分钟，bagging B=500）
# S3：多方法排序一致性（单变量 / 成对 / 联合 / bagged）
# 目的：检验 4 个 moderator 的重要性排序是否依赖方法选择
# 输出：results/attr_sens/attr_multivar.csv      联合模型系数
#       results/attr_sens/attr_importance.csv    各 moderator 的重要性
#       results/attr_sens/attr_rank_compare.csv  排序一致性
#       results/attr_sens/attr_multivar.txt
# 说明：
#   - 成对模型（3 参数）为主口径，与正文 Limitation「避免 k=31 过拟合」自洽
#   - 4-moderator 联合（6 参数）仅用于排序，其联合 R² 与单变量 R² 不可比
#   - 不依赖 metaforest / ranger（本机 R-4.3.3 无 Rtools，装不上），用 base R bagging 替代

source("scripts/lib/attr_data.R")

dir.create("results/attr_sens", showWarnings = FALSE, recursive = TRUE)
d <- load_attr_data()

B_BAG <- 500
set.seed(20261204)

# ---- 工具 ----
null_tau2 <- function(ds) {
  n0 <- tryCatch(rma(yi = beta, sei = se, data = ds, method = "REML"),
                 error = function(e) NULL)
  if (is.null(n0)) NA_real_ else n0$tau2
}

fit_r2 <- function(ds, mods) {
  if (length(mods) == 0) return(NA_real_)
  t0 <- null_tau2(ds)
  f <- tryCatch(rma(yi = beta, sei = se,
                    mods = as.formula(paste("~", paste(mods, collapse = "+"))),
                    data = ds, method = "REML", test = "knha"),
                error = function(e) NULL)
  if (is.null(f) || !is.finite(t0) || t0 <= 0) return(NA_real_)
  100 * (t0 - f$tau2) / t0
}

# ---- 逐签名 ----
imp_rows <- list(); mv_rows <- list(); rank_rows <- list()

for (sg in SIGS) {
  ds <- d[d$signature == sg, ]
  uni <- sapply(MODS, function(m) {
    r <- r2_raw(ds, m); if (is.null(r)) NA_real_ else r$raw_R2
  })

  # (b) 成对模型（主口径）
  pair_sets <- list(c("prolif_abs","estimate_abs"),
                    c("prolif_abs","median_TMB"),
                    c("prolif_abs","germ"))
  pair_r2 <- sapply(pair_sets, function(p) fit_r2(ds, p))

  # (c) 联合模型（6 系数：截距 + 3 连续 + germ 2 dummy）
  joint <- fit_r2(ds, MODS)
  joint_drop <- sapply(MODS, function(m) {
    joint - fit_r2(ds, setdiff(MODS, m))
  })
  jf <- tryCatch(rma(yi = beta, sei = se,
                     mods = as.formula(paste("~", paste(MODS, collapse = "+"))),
                     data = ds, method = "REML", test = "knha"),
                 error = function(e) NULL)
  if (!is.null(jf)) {
    mv_rows[[length(mv_rows) + 1]] <- data.frame(
      signature = sg, term = rownames(jf$b),
      coef = as.numeric(jf$b), se = jf$se,
      p_kh = as.numeric(jf$pval), QMp = jf$QMp,
      joint_R2 = joint, resid_df = jf$k - jf$p, stringsAsFactors = FALSE)
  }

  # (d) bagged importance（有放回抽 31 癌种）
  # 关键：germ 为 3 水平因子，抽样后若某层观测 < 2 会导致模型秩亏
  # （redundant predictor dropped），ΔR² 失真；此类抽样直接跳过并计数
  bag <- matrix(NA_real_, B_BAG, length(MODS), dimnames = list(NULL, MODS))
  n_skip <- 0L; n_drop <- 0L; n_drop_tau0 <- 0L; n_ok <- 0L
  for (b in seq_len(B_BAG)) {
    idx <- sample(nrow(ds), replace = TRUE)
    db  <- ds[idx, ]
    if (any(table(droplevels(db$germ)) < 2)) { n_skip <- n_skip + 1L; next }
    fb  <- fit_r2(db, MODS)
    if (!is.finite(fb)) {
      # 区分：null τ² 触零（比率无条件） vs 其他拟合失败
      n_drop <- n_drop + 1L
      t0b <- null_tau2(db)
      if (!is.finite(t0b) || t0b <= 0) n_drop_tau0 <- n_drop_tau0 + 1L
      next
    }
    n_ok <- n_ok + 1L
    for (m in MODS) {
      rb <- fit_r2(db, setdiff(MODS, m))
      if (is.finite(rb)) bag[b, m] <- fb - rb
    }
  }
  if (n_ok + n_skip + n_drop != B_BAG)
    stop(sprintf("%s: n_ok+n_skip+n_drop = %d, expected %d",
                 sg, n_ok + n_skip + n_drop, B_BAG))
  bag_mean <- colMeans(bag, na.rm = TRUE)
  bag_freq <- colMeans(bag > 0, na.rm = TRUE)
  n_eff    <- sum(is.finite(bag[, 1]))
  n_partial <- n_ok - n_eff

  for (m in MODS) {
    imp_rows[[length(imp_rows) + 1]] <- data.frame(
      signature = sg, moderator = m,
      n_df = if (m == "germ") 2L else 1L,
      univ_R2 = uni[[m]], joint_dR2 = joint_drop[[m]],
      bag_mean_dR2 = bag_mean[[m]], bag_freq = bag_freq[[m]],
      bag_n_eff = n_eff, bag_n_skip = n_skip,
      bag_n_ok = n_ok, bag_n_drop = n_drop, bag_n_drop_tau0 = n_drop_tau0,
      bag_n_partial = n_partial,
      stringsAsFactors = FALSE)
  }

  # 排序一致性：单变量 vs 联合 dR2 vs bagging
  r_uni   <- rank(-uni,       ties.method = "min")
  r_joint <- rank(-joint_drop, ties.method = "min")
  r_bag   <- rank(-bag_mean,  ties.method = "min")
  kt_j <- suppressWarnings(cor(uni, joint_drop, method = "kendall"))
  kt_b <- suppressWarnings(cor(uni, bag_mean,  method = "kendall"))
  top1_j <- names(which.max(uni)) == names(which.max(joint_drop))
  top1_b <- names(which.max(uni)) == names(which.max(bag_mean))
  rank_rows[[length(rank_rows) + 1]] <- data.frame(
    signature = sg,
    top1_univ = names(which.max(uni)),
    top1_joint = names(which.max(joint_drop)),
    top1_bag = names(which.max(bag_mean)),
    top1_agree_joint = top1_j,
    top1_agree_bag = top1_b,
    kendall_univ_joint = kt_j,
    kendall_univ_bag = kt_b,
    joint_R2 = joint,
    pair_prolif_estimate = pair_r2[1],
    pair_prolif_TMB = pair_r2[2],
    pair_prolif_germ = pair_r2[3],
    stringsAsFactors = FALSE)
  cat(sprintf("  %-10s joint_R2=%7.2f  n_ok=%d skip=%d drop=%d(τ²0:%d) partial=%d  top1=%s/%s/%s\n",
              sg, joint, n_ok, n_skip, n_drop, n_drop_tau0, n_partial,
              names(which.max(uni)), names(which.max(joint_drop)), names(which.max(bag_mean))))
}

imp  <- do.call(rbind, imp_rows)
mv   <- if (length(mv_rows)) do.call(rbind, mv_rows) else NULL
rankc <- do.call(rbind, rank_rows)

write.csv(imp,   "results/attr_sens/attr_importance.csv", row.names = FALSE)
write.csv(rankc, "results/attr_sens/attr_rank_compare.csv", row.names = FALSE)
if (!is.null(mv)) write.csv(mv, "results/attr_sens/attr_multivar.csv", row.names = FALSE)

# ---- 文本摘要 ----
txt <- c("=== S3 多方法排序一致性 ===",
         sprintf("生成时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
         sprintf("bagging B = %d，seed = 20261204", B_BAG),
         "",
         "【主口径：成对模型 R²（3 参数）】",
         sprintf("%-10s %14s %14s %14s", "signature",
                 "prolif+est", "prolif+TMB", "prolif+germ"))
for (i in seq_len(nrow(rankc)))
  txt <- c(txt, sprintf("%-10s %14.2f %14.2f %14.2f",
                        rankc$signature[i], rankc$pair_prolif_estimate[i],
                        rankc$pair_prolif_TMB[i], rankc$pair_prolif_germ[i]))

txt <- c(txt, "", "【联合模型排序（仅排序，R² 不与单变量比）】",
         sprintf("%-10s %8s  %-16s %-16s %-16s %5s %5s",
                 "signature","jointR2","top1 univ","top1 joint","top1 bag","τ_J","τ_B"))
for (i in seq_len(nrow(rankc)))
  txt <- c(txt, sprintf("%-10s %8.2f  %-16s %-16s %-16s %5.2f %5.2f",
                        rankc$signature[i], rankc$joint_R2[i],
                        rankc$top1_univ[i], rankc$top1_joint[i], rankc$top1_bag[i],
                        rankc$kendall_univ_joint[i], rankc$kendall_univ_bag[i]))

txt <- c(txt, "",
         "⚠ germ 为 3 水平因子（2 df），其余 moderator 为 1 df；",
         "  joint_dR2 与 bag_mean_dR2 存在自由度偏差，germ 的 ΔR² 被结构性高估，",
         "  不可直接与其他 moderator 比大小，top1 一致率仅作粗粒度参考。",
         "  判断主依据为成对模型（prolif+各 moderator，3 参数）与单变量 R²。",
         "",
         sprintf("top1 与单变量一致：联合 %d/7，bagging %d/7",
                 sum(rankc$top1_agree_joint, na.rm = TRUE),
                 sum(rankc$top1_agree_bag, na.rm = TRUE)))

txt <- c(txt, "",
         "【bagging 重抽样去向（B=500，须相加等于 500）】",
         sprintf("%-10s %5s %6s %6s %10s %8s", "signature", "n_ok", "n_skip", "n_drop", "  of which τ²=0", "n_partial"),
         sapply(SIGS, function(s) {
           r <- imp[imp$signature == s, ][1, ]
           sprintf("%-10s %5d %6d %6d %10d %8d", s, r$bag_n_ok, r$bag_n_skip,
                   r$bag_n_drop, r$bag_n_drop_tau0, r$bag_n_partial)
         }),
         "n_partial = 全模型成功但部分 moderator 删除后失败（该 cell 为 NA，colMeans 按可用样本平均）")

writeLines(txt, "results/attr_sens/attr_multivar.txt")
cat("\n", paste(txt, collapse = "\n"), "\n", sep = "")
cat("\nDONE S3\n")
