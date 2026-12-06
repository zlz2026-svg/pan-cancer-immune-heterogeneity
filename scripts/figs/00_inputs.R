# 00_inputs.R -- 图管线的输入依赖清单 + 启动检查
#
# 为什么有这份文件
# ----------------
# 2026-11-28 做目录整理时，把 results/sens/ 当作"旧版结果"删掉了。但它不是旧版：
# m2_prolif_alt.txt 与 s2_age_sex.txt 分别是 FigS2 面板 a 与面板 b 的唯一数据源。
# 结果 run_all.R 跑到第三步就停在
#     Error in file(con, "r") : cannot open the connection
#     cannot open file 'results/sens/m2_prolif_alt.txt': No such file
# 报错只说"打不开"，不说"谁生成、怎么补"，于是被当成代码 bug 查了一轮。
#
# 这份文件把"哪个图吃哪个文件、那个文件由谁生成"写成一张表，并在管线启动时
# 一次性核对。缺文件时的报错长这样：
#     [00_inputs] 2 of 14 figure inputs are missing:
#       results/sens/m2_prolif_alt.txt    <- produced by scripts/run_sens_m2.R
#       results/sens/s2_age_sex.txt       <- produced by scripts/run_sens_s2.R
#     Re-run the producer(s) above, or restore from git:
#       git log --diff-filter=D --name-only -- results/sens/
#       git checkout <commit>^ -- results/sens/
#
# 维护规则：新增或改名任何图输入，必须同步这张表；否则检查会静默放过。
# 2026-12-04：run_sens_m2.R / run_sens_s2.R 原在 scripts/历史版本/（该目录被 .gitignore 排除），
# 造成代码包里 FigS2 的数据在、生成它的脚本不在——图能重画，数据不能重建。
# 已移回 scripts/ 并同步下面的 producer。

FIGURE_INPUTS <- data.frame(
  path = c(
    "results/specB/per_cancer_three.csv",
    "data/cancer_meta.csv",
    "results/specB/pooled_comparison.csv",
    "results/specB/meta_regression_v5.csv",
    "results/specB/permutest.txt",
    "results/specB/moderators_abs.csv",
    "results/specB/ph_check_review.csv",
    "results/glass_validation_cox.csv",
    "results/specB/leave_one_out_B2.txt",
    "results/sens/m2_prolif_alt.txt",
    "results/sens/s2_age_sex.txt",
    "results/sc_dilution/sc_bulk_comparison.csv",
    "results/prolif_adj/pooled_prolifadj.csv",
    "results/prolif_adj/loo_prolifadj.csv"
  ),
  producer = c(
    "scripts/run_specB.R",
    "scripts/run_specB.R",
    "scripts/run_meta_v5.R",
    "scripts/run_meta_v5.R",
    "scripts/run_permutest.R",
    "scripts/run_specB.R",
    "scripts/run_ph_check.R",
    "scripts/run_glass_validation.R",
    "scripts/run_leave_one_out_B2.R",
    "scripts/run_sens_m2.R",
    "scripts/run_sens_s2.R",
    "scripts/run_sc_dilution_tests.py",
    "scripts/run_sens_prolifadj.R",
    "scripts/run_prolifadj_loo.R"
  ),
  used_by = c(
    "01_data.R (all main figures)",
    "01_data.R (all main figures)",
    "01_data.R (pooled strip)",
    "01_data.R (attribution)",
    "01_data.R (permutation p)",
    "01_data.R (moderators)",
    "01_data.R (PH counts)",
    "01_data.R (Fig4b)",
    "figS2.R (panel c)",
    "figS2.R (panel a) -- NOT a cache",
    "figS2.R (panel b) -- NOT a cache",
    "figS3.R (both panels)",
    "figS4.R (panel a)",
    "figS4.R (panel b)"
  ),
  stringsAsFactors = FALSE
)

# TRUE = 缺文件就停；FALSE = 只警告（用于交互式调试）
check_inputs <- function(spec = FIGURE_INPUTS, stop_on_missing = TRUE, quiet = FALSE) {
  ok <- file.exists(spec$path)
  if (all(ok)) {
    if (!quiet) cat(sprintf("[00_inputs] %d figure inputs present.\n", nrow(spec)))
    return(invisible(TRUE))
  }

  miss <- spec[!ok, , drop = FALSE]
  lines <- c(
    sprintf("[00_inputs] %d of %d figure inputs are MISSING:", nrow(miss), nrow(spec)),
    sprintf("  %-42s <- produced by %s", miss$path, miss$producer),
    "",
    "Re-run the producer(s) listed above, or restore from git:",
    "  git log --diff-filter=D --name-only -- <path>",
    "  git checkout <commit>^ -- <path>",
    "",
    "Reminder: results/sens/ and results/sc_dilution/ are NOT caches."
  )
  msg <- paste(lines, collapse = "\n")

  if (stop_on_missing) stop(msg, call. = FALSE)
  warning(msg, call. = FALSE)
  invisible(FALSE)
}

# 写一份机器可读的依赖清单，顺带标出每个文件是否被 git 跟踪。
# "tracked = FALSE" 是真正危险的那一类：删掉就找不回来，只能重跑或重新下载。
write_manifest <- function(spec = FIGURE_INPUTS,
                           out = "results/data_manifest.csv") {
  tracked <- vapply(spec$path, function(p) {
    st <- suppressWarnings(
      system2("git", c("ls-files", "--error-unmatch", shQuote(p)),
              stdout = FALSE, stderr = FALSE)
    )
    identical(as.integer(st), 0L)
  }, logical(1))

  man <- data.frame(
    path = spec$path,
    exists = file.exists(spec$path),
    tracked_in_git = unname(tracked),
    producer = spec$producer,
    used_by = spec$used_by,
    stringsAsFactors = FALSE
  )
  dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
  write.csv(man, out, row.names = FALSE)
  cat(sprintf("[00_inputs] manifest written: %s (%d rows, %d untracked)\n",
              out, nrow(man), sum(!man$tracked_in_git)))
  invisible(man)
}
