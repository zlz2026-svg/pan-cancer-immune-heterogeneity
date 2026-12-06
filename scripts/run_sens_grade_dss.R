# Sensitivity analyses S1 (grade adjustment) + S2 (DSS endpoint)
# Usage: cd to project root; Rscript scripts/run_sens_grade_dss.R
# Outputs: results/sens_grade_dss/per_cancer_sens.csv
#          （sens_meta_compare.txt 不要由本脚本产出，见文件末尾第 6 节说明）
# Four versions: B2_repro (OS, no grade; reproduces main B2), B2_grade (OS + grade),
#                B2_dss (DSS, no grade), B2_dss_grade (DSS + grade)
library(survival)
library(metafor)

dir.create("results/sens_grade_dss", showWarnings = FALSE)

# ============ 1. Read data ============
cat("[1/4] Reading expression matrix...\n")
expr_raw <- read.delim(gzfile("data/tcga_RSEM_gene_tpm.gz"), header=TRUE, check.names=FALSE, row.names=1)
E <- as.matrix(expr_raw)
rownames(E) <- sub("\\..*$", "", rownames(E))
tumor_cols <- grepl("-01[A-Z]?$", colnames(E))
E <- E[, tumor_cols, drop = FALSE]
cat("  Tumor samples:", ncol(E), "\n")

surv <- read.delim("data/survival_pancanatlas.tsv", header=TRUE, check.names=FALSE)
colnames(surv)[1] <- "sample"
surv <- surv[grepl("-01[A-Z]?$", surv$sample), ]

s2e <- read.delim("data/symbol2ensg.tsv", header=TRUE, stringsAsFactors=FALSE)

# ============ 2. Signature gene sets (same as run_specB.R) ============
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

# ============ 3. Pan-cancer z score + B2 within-cancer standardization ============
pan_score <- function(ensg_ids) {
  g <- intersect(ensg_ids, rownames(E))
  sub <- E[g, , drop = FALSE]
  z <- t(scale(t(sub)))
  colMeans(z, na.rm = TRUE)
}
S_pan <- do.call(rbind, lapply(sig_ensg, pan_score))
sig_names <- rownames(S_pan)
sample_to_cancer <- surv[["cancer type abbreviation"]][match(colnames(E), surv$sample)]
names(sample_to_cancer) <- colnames(E)
cancers <- sort(unique(sample_to_cancer[!is.na(sample_to_cancer)]))

S_B2 <- S_pan
for (ca in cancers) {
  idx <- which(sample_to_cancer == ca)
  if (length(idx) < 3) next
  for (nm in sig_names) {
    vals <- S_pan[nm, idx]
    sd_c <- sd(vals, na.rm = TRUE)
    if (!is.na(sd_c) && sd_c > 1e-8) {
      S_B2[nm, idx] <- (vals - mean(vals, na.rm = TRUE)) / sd_c
    }
  }
}

# ============ 4. Clinical covariates + grade + endpoints ============
merged <- merge(data.frame(sample = colnames(E)), surv, by = "sample", all = FALSE)
merged$age <- as.numeric(merged$age_at_initial_pathologic_diagnosis)
merged$OS.time <- as.numeric(merged$OS.time)
merged$OS <- as.numeric(merged$OS)
merged$DSS.time <- as.numeric(merged$DSS.time)
merged$DSS <- as.numeric(merged$DSS)
merged$stage <- as.character(merged$ajcc_pathologic_tumor_stage)
merged$stage_grp <- ifelse(grepl("^Stage III", merged$stage) | grepl("^Stage IV", merged$stage), "III-IV",
                    ifelse(grepl("^Stage II", merged$stage), "I-II",
                    ifelse(grepl("^Stage I", merged$stage), "I-II", NA)))

# grade: low = G1/G2/Low Grade, high = G3/G4/High Grade; GX/Unknown/blank = NA
g <- as.character(merged$histological_grade)
merged$grade_grp <- ifelse(g %in% c("G1","G2","Low Grade"), "low",
                    ifelse(g %in% c("G3","G4","High Grade"), "high", NA))

# ============ 5. Per-cancer Cox (4 versions) ============
run_cox <- function(score_mat, tag, endpoint, use_grade) {
  tcol <- paste0(endpoint, ".time")
  ecol <- endpoint
  res_list <- list()
  for (ca in unique(merged[["cancer type abbreviation"]])) {
    d <- merged[merged[["cancer type abbreviation"]] == ca, ]
    if (nrow(d) < 30 || sum(d[[ecol]] == 1, na.rm = TRUE) < 5) next
    for (nm in sig_names) {
      scores <- score_mat[nm, match(d$sample, colnames(E))]
      keep <- !is.na(scores) & !is.na(d[[ecol]]) & !is.na(d[[tcol]]) & d[[tcol]] > 0
      d2 <- d[keep, ]
      sc <- scores[keep]
      if (length(sc) < 25) next
      d2$score <- as.numeric(sc)
      mod_terms <- "score + age"
      if (length(unique(d2$gender)) >= 2) mod_terms <- paste(mod_terms, "+ gender")
      if (length(unique(d2$stage_grp[!is.na(d2$stage_grp)])) >= 2) mod_terms <- paste(mod_terms, "+ stage_grp")
      if (use_grade) {
        n_low  <- sum(d2$grade_grp == "low",  na.rm = TRUE)
        n_high <- sum(d2$grade_grp == "high", na.rm = TRUE)
        if (n_low >= 15 && n_high >= 15) mod_terms <- paste(mod_terms, "+ grade_grp")
      }
      fit <- tryCatch(coxph(as.formula(paste("Surv(", tcol, ",", ecol, ") ~", mod_terms)), data = d2),
                      error = function(e) NULL)
      if (is.null(fit)) next
      s <- summary(fit)
      res_list[[length(res_list)+1]] <- data.frame(
        cancer = ca, signature = nm, version = tag, n = nrow(d2),
        beta = s$coefficients[1, "coef"], se = s$coefficients[1, "se(coef)"],
        p = s$coefficients[1, "Pr(>|z|)"], stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, res_list)
}

cat("[2/4] B2 repro (OS, no grade)...\n")
res_repro <- run_cox(S_B2, "B2_repro", "OS", FALSE)
cat("[3/4] B2+grade (OS), B2 (DSS), B2+grade (DSS)...\n")
res_grade <- run_cox(S_B2, "B2_grade", "OS", TRUE)
res_dss   <- run_cox(S_B2, "B2_dss",   "DSS", FALSE)
res_dssg  <- run_cox(S_B2, "B2_dss_grade", "DSS", TRUE)
res_all <- rbind(res_repro, res_grade, res_dss, res_dssg)
write.csv(res_all, "results/sens_grade_dss/per_cancer_sens.csv", row.names = FALSE)
cat("  total rows:", nrow(res_all), "\n")

# ============ 6. Meta-regression comparison ============
# 本段已于 2026-12-04 移除，不要再加回来。两个缺陷：
#   (1) 量纲错：metafor 的 fit$R2 本身已是百分数（实测 CD8 返回 37.4779），
#       此处再乘 100 会输出 3747.8%；
#   (2) 覆盖：与 run_sens_meta_compare.R 写同一路径，但只汇总 prolif/estimate
#       两个 moderator，而正式版本含全部四个。
# 汇总统一由 scripts/run_sens_meta_compare.R 产出（读本脚本的 per_cancer_sens.csv）。
cat("[4/4] meta-regression comparison -> run_sens_meta_compare.R\n")
cat("\nDONE\n")
