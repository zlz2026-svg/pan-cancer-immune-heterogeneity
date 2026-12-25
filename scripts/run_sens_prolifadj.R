#!/usr/bin/env Rscript
# 留存判定: 可复用 | 回答审稿人必问的一句"校正掉肿瘤自身增殖后，免疫签名还剩多少预后价值" | 对应技能: 交付前自检闸门
# 用法: cd 到项目根目录后 Rscript scripts/run_sens_prolifadj.R
# 输入: data/tcga_RSEM_gene_tpm.gz, data/survival_pancanatlas.tsv, data/symbol2ensg.tsv,
#       data/hallmark_prolif_alt_ensg.tsv, results/specB/per_cancer_three.csv, results/specB/pooled_comparison.csv
# 产出: results/prolif_adj/ 下
#       per_cancer_prolifadj.csv   31×7，三个模型的 score 系数（未校正 / 主增殖校正 / 替代增殖校正）
#       pooled_prolifadj.csv       七签名 pooled HR 对照 + 衰减幅度
#       collinearity_prolifadj.csv 癌种内 signature 与增殖的 Pearson r（共线性诊断）
#       verification_prolifadj.txt 与原 B2 结果的逐位核对
#
# 口径说明（写正文时必须一致）：
#   1. 签名分与主分析完全相同：泛癌 z → 癌种内 z（B2）。
#   2. 增殖协变量取同一套 Prolifer 8 基因的癌种内 z 值（样本级），
#      与 meta 回归里使用的癌种级均值同源但层级不同：这里是**样本级**协变量。
#   3. 替代增殖分 = Hallmark E2F+G2M 剔除 Prolifer 8 基因（321 基因）的样本级均值，
#      再癌种内 z 标准化，用于排除"用 Prolifer 签名当协变量"的自指。
#   4. Prolifer 行自身与协变量完全共线，校正模型不可识别 → 该行校正值置 NA，正文需明示。

suppressPackageStartupMessages({
  library(survival)
  library(metafor)
})

dir.create("results/prolif_adj", showWarnings = FALSE)

# ============ 1. 读数据（与 run_specB.R 完全一致） ============
cat("[1/6] Reading expression matrix...\n")
expr_raw <- read.delim(gzfile("data/tcga_RSEM_gene_tpm.gz"), header = TRUE,
                       check.names = FALSE, row.names = 1)
E <- as.matrix(expr_raw)
rm(expr_raw); invisible(gc())
rownames(E) <- sub("\\..*$", "", rownames(E))
E <- E[, grepl("-01[A-Z]?$", colnames(E)), drop = FALSE]
cat("  Tumor samples:", ncol(E), "\n")

surv <- read.delim("data/survival_pancanatlas.tsv", header = TRUE, check.names = FALSE)
colnames(surv)[1] <- "sample"
surv <- surv[grepl("-01[A-Z]?$", surv$sample), ]

s2e <- read.delim("data/symbol2ensg.tsv", header = TRUE, stringsAsFactors = FALSE)

signatures <- list(
  CD8_cyto  = c("CD8A","CD8B","CD3D","CD3E","GZMA","GZMB","PRF1","IFNG","PDCD1","CTLA4","LAG3","HAVCR2","TIGIT","TOX"),
  TLS       = c("CXCL13","CCL19","CCL21","CD79A","MS4A1","LTB","TNFRSF17"),
  CAF       = c("COL1A1","COL1A2","COL3A1","ACTA2","FAP","PDGFRB","POSTN","FN1","MMP2"),
  TAN       = c("CSF3R","S100A8","S100A9","FCGR3B","CXCR2","OLR1"),
  cDC2      = c("CD1C","FCER1A","CLEC10A","CD1E"),
  IFNg_path = c("IFNG","CXCL9","CXCL10","CXCL11","GBP1","STAT1","IRF1","GBP2"),
  Prolifer  = c("MKI67","PCNA","TOP2A","BIRC5","CCNB1","MCM2","AURKA","CDK1")
)
sig_ensg <- lapply(signatures, function(syms) s2e$ensg[s2e$symbol %in% syms])

# ============ 2. 签名分（pan z → within-cancer z），与主分析同源 ============
cat("[2/6] Computing signature scores (pan z -> within-cancer z)...\n")
pan_score <- function(ensg_ids) {
  g <- intersect(ensg_ids, rownames(E))
  z <- t(scale(t(E[g, , drop = FALSE])))
  colMeans(z, na.rm = TRUE)
}
S_pan <- do.call(rbind, lapply(sig_ensg, pan_score))
rownames(S_pan) <- names(signatures)

sample_to_cancer <- surv[["cancer type abbreviation"]][match(colnames(E), surv$sample)]
names(sample_to_cancer) <- colnames(E)
cancers_all <- sort(unique(sample_to_cancer[!is.na(sample_to_cancer)]))

S_B2 <- S_pan
for (ca in cancers_all) {
  idx <- which(sample_to_cancer == ca)
  if (length(idx) < 3) next
  for (nm in names(signatures)) {
    v <- S_pan[nm, idx]; s <- sd(v, na.rm = TRUE)
    if (!is.na(s) && s > 1e-8) S_B2[nm, idx] <- (v - mean(v, na.rm = TRUE)) / s
  }
}

# ============ 3. 样本级增殖协变量 ============
cat("[3/6] Building sample-level proliferation covariates...\n")
prolif_z <- S_B2["Prolifer", ]                      # 主：Prolifer 8 基因，癌种内 z

alt <- read.delim("data/hallmark_prolif_alt_ensg.tsv", stringsAsFactors = FALSE)
alt_ensg <- unique(alt$ensg); alt_ensg <- alt_ensg[alt_ensg %in% rownames(E)]
cat("  alternative proliferation genes mapped:", length(alt_ensg), "\n")
alt_raw <- colMeans(E[alt_ensg, , drop = FALSE], na.rm = TRUE)
alt_z <- alt_raw
for (ca in cancers_all) {
  idx <- which(sample_to_cancer == ca)
  if (length(idx) < 3) next
  s <- sd(alt_raw[idx], na.rm = TRUE)
  if (!is.na(s) && s > 1e-8) alt_z[idx] <- (alt_raw[idx] - mean(alt_raw[idx], na.rm = TRUE)) / s
}

# ============ 4. 合并生存表（协变量构造与主分析逐字一致） ============
merged <- merge(data.frame(sample = colnames(E)), surv, by = "sample", all = FALSE)
merged$age <- as.numeric(merged$age_at_initial_pathologic_diagnosis)
merged$OS.time <- as.numeric(merged$OS.time)
merged$OS <- as.numeric(merged$OS)
merged$stage <- as.character(merged$ajcc_pathologic_tumor_stage)
# 长→短匹配，避免 "^Stage I" 命中 "Stage III"
merged$stage_grp <- ifelse(grepl("^Stage III", merged$stage) | grepl("^Stage IV", merged$stage), "III-IV",
                    ifelse(grepl("^Stage II", merged$stage), "I-II",
                    ifelse(grepl("^Stage I", merged$stage), "I-II", NA)))
merged$prolif_z <- as.numeric(prolif_z[match(merged$sample, names(prolif_z))])
merged$alt_z    <- as.numeric(alt_z[match(merged$sample, names(alt_z))])

# ============ 5. 三模型逐癌种 Cox ============
cat("[5/6] Fitting per-cancer Cox (unadjusted / prolif-adjusted / alt-adjusted)...\n")

fit_one <- function(d2, extra) {
  terms <- c("score", extra, "age")
  if (length(unique(d2$gender)) >= 2) terms <- c(terms, "gender")
  if (length(unique(d2$stage_grp[!is.na(d2$stage_grp)])) >= 2) terms <- c(terms, "stage_grp")
  f <- as.formula(paste("Surv(OS.time, OS) ~", paste(terms, collapse = " + ")))
  fit <- tryCatch(coxph(f, data = d2), error = function(e) NULL)
  if (is.null(fit)) return(c(beta = NA, se = NA, p = NA, n = nrow(d2)))
  s <- summary(fit)
  c(beta = s$coefficients["score", "coef"], se = s$coefficients["score", "se(coef)"],
    p = s$coefficients["score", "Pr(>|z|)"], n = nrow(d2))
}

res_list <- list(); coll_list <- list()
for (ca in unique(merged[["cancer type abbreviation"]])) {
  d <- merged[merged[["cancer type abbreviation"]] == ca, ]
  if (nrow(d) < 30 || sum(d$OS == 1, na.rm = TRUE) < 5) next
  for (nm in names(signatures)) {
    sc <- as.numeric(S_B2[nm, match(d$sample, colnames(E))])
    keep <- !is.na(sc) & !is.na(d$OS) & !is.na(d$OS.time) & d$OS.time > 0
    if (sum(keep) < 25) next
    d2 <- d[keep, ]; d2$score <- sc[keep]

    m0 <- fit_one(d2, character(0))
    # Prolifer 行与协变量完全共线：校正模型不可识别，置 NA
    if (nm == "Prolifer") {
      m1 <- c(beta = NA, se = NA, p = NA, n = m0["n"])
      m2 <- c(beta = NA, se = NA, p = NA, n = m0["n"])
    } else {
      ok1 <- d2[!is.na(d2$prolif_z), ]; ok2 <- d2[!is.na(d2$alt_z), ]
      m1 <- fit_one(ok1, "prolif_z")
      m2 <- fit_one(ok2, "alt_z")
    }
    res_list[[length(res_list) + 1]] <- data.frame(
      cancer = ca, signature = nm,
      n = as.numeric(m0["n"]),
      b0 = m0[["beta"]], se0 = m0[["se"]], p0 = m0[["p"]],
      b1 = m1[["beta"]], se1 = m1[["se"]], p1 = m1[["p"]],
      b2 = m2[["beta"]], se2 = m2[["se"]], p2 = m2[["p"]],
      stringsAsFactors = FALSE)

    r <- suppressWarnings(cor(d2$score, d2$prolif_z, use = "complete.obs"))
    coll_list[[length(coll_list) + 1]] <- data.frame(cancer = ca, signature = nm, r_score_prolif = r)
  }
}
res <- do.call(rbind, res_list)
coll <- do.call(rbind, coll_list)
write.csv(res,  "results/prolif_adj/per_cancer_prolifadj.csv", row.names = FALSE)
write.csv(coll, "results/prolif_adj/collinearity_prolifadj.csv", row.names = FALSE)
cat("  models:", nrow(res), "rows\n")

# ============ 6. pooled 汇总 + 验收 ============
cat("[6/6] Pooling and verification...\n")
pool <- function(b, se) {
  ok <- is.finite(b) & is.finite(se) & se > 0
  if (sum(ok) < 3) return(c(HR = NA, lo = NA, hi = NA, p = NA, I2 = NA, tau2 = NA, k = sum(ok)))
  m <- rma(yi = b[ok], sei = se[ok], method = "REML")
  c(HR = exp(as.numeric(m$b)), lo = exp(m$ci.lb), hi = exp(m$ci.ub),
    p = m$pval, I2 = m$I2, tau2 = m$tau2, k = sum(ok))
}
out <- list()
for (nm in names(signatures)) {
  s <- res[res$signature == nm, ]
  p0 <- pool(s$b0, s$se0); p1 <- pool(s$b1, s$se1); p2 <- pool(s$b2, s$se2)
  # 2026-12-25 (B2): 与 Table S6 定义对齐 —— log-HR 保留比（%），
  # 即 100 × log(HR_adj)/log(HR_unadj)。旧字段用 (HR_adj-1)/(HR_unadj-1)，
  # 与表中数值不一致（例如 TLS 旧值 121.9% vs 表中 +123%）。
  att <- if (is.na(p0["HR"]) || is.na(p1["HR"]) || p0["HR"] <= 0 || p1["HR"] <= 0) {
    NA_real_
  } else {
    100 * log(p1["HR"]) / log(p0["HR"])
  }
  out[[nm]] <- data.frame(signature = nm,
    HR_unadj = p0["HR"], lo_unadj = p0["lo"], hi_unadj = p0["hi"], p_unadj = p0["p"], k_unadj = p0["k"],
    HR_adj   = p1["HR"], lo_adj   = p1["lo"], hi_adj   = p1["hi"], p_adj   = p1["p"],
    HR_alt   = p2["HR"], lo_alt   = p2["lo"], hi_alt   = p2["hi"], p_alt   = p2["p"],
    retained_loghr_pct = att, stringsAsFactors = FALSE)
}
P <- do.call(rbind, out)
write.csv(P, "results/prolif_adj/pooled_prolifadj.csv", row.names = FALSE)

# 验收 1：未校正模型必须复现 per_cancer_three.csv 的 B2
base <- read.csv("results/specB/per_cancer_three.csv")
base <- base[base$version == "B2", ]
m <- merge(res[, c("cancer", "signature", "b0", "se0")], base[, c("cancer", "signature", "beta", "se")],
           by = c("cancer", "signature"), all = FALSE)
d_beta <- max(abs(m$b0 - m$beta), na.rm = TRUE)
d_se   <- max(abs(m$se0 - m$se),   na.rm = TRUE)

# 验收 2：未校正 pooled HR 必须复现 pooled_comparison.csv 的 B2_HR
pc <- read.csv("results/specB/pooled_comparison.csv")
mm <- merge(P[, c("signature", "HR_unadj")], pc[, c("signature", "B2_HR")], by = "signature")
d_pool <- max(abs(mm$HR_unadj - mm$B2_HR), na.rm = TRUE)

sink("results/prolif_adj/verification_prolifadj.txt")
cat("增殖校正分析 — 验收\n==============================\n")
cat("模型行数:", nrow(res), "（应为 31×7 = 217）\n")
cat("与 per_cancer_three.csv (B2) 比对:\n")
cat("  max|Δbeta| =", format(d_beta, scientific = TRUE), "\n")
cat("  max|Δse|   =", format(d_se,   scientific = TRUE), "\n")
cat("与 pooled_comparison.csv (B2_HR) 比对:\n")
cat("  max|ΔHR|   =", format(d_pool, scientific = TRUE), "\n")
cat("判定:", if (d_beta < 1e-8 && d_se < 1e-8 && d_pool < 1e-8) "PASS（未校正模型复现主分析）" else "FAIL", "\n\n")
cat("pooled 对照（HR，95% CI）:\n")
print(P, row.names = FALSE)
sink()
cat("  max|Δbeta| =", format(d_beta), " max|ΔHR| =", format(d_pool), "\n")
cat("done -> results/prolif_adj/\n")
