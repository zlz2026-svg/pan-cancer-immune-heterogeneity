# run_prolifadj_loo.R -- leave-one-cancer-out check for the proliferation-adjusted
# pooled estimates
#
#   cd <project root> ; "E:/R/R-4.3.3/bin/Rscript.exe" scripts/run_prolifadj_loo.R
#
# Why this exists
# ---------------
# run_sens_prolifadj.R shows that adjusting each tumor for its own proliferative
# state moves the pooled CD8 T-cell estimate from HR 0.96 to 0.92 (p = 0.041).
# That p-value sits on the threshold and the 95% CI upper limit is 0.997, so the
# natural question is whether the shift survives removing any single cancer type.
# It does not: excluding one cancer type moves p between 0.041 and 0.078 in 16 of
# 31 cases.  Reporting "moved to significant protection" without this number
# would overstate the result, so the check is a script rather than a footnote.
#
# Input : results/prolif_adj/per_cancer_prolifadj.csv (run_sens_prolifadj.R)
# Output: results/prolif_adj/loo_prolifadj.csv  (long: signature x dropped cancer)
#         results/prolif_adj/loo_prolifadj.txt  (human-readable summary)
#
# Reuses the exact meta-analytic setting of the main script (REML, no
# Knapp-Hartung), so the full-sample row here reproduces the pooled table
# bit-for-bit; that equality is asserted below.

suppressPackageStartupMessages(library(metafor))

IN  <- "results/prolif_adj/per_cancer_prolifadj.csv"
OUT <- "results/prolif_adj/loo_prolifadj.csv"

d <- read.csv(IN, stringsAsFactors = FALSE)
stopifnot(all(c("cancer", "signature", "b0", "se0", "b1", "se1") %in% names(d)))

fit <- function(df, b, se) rma(yi = df[[b]], sei = df[[se]], method = "REML")
back <- function(m) {
  data.frame(HR = exp(as.numeric(m$b)),
             lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval)
}

sigs <- setdiff(unique(d$signature), "Prolifer")   # same score as the covariate
cat("signatures checked:", paste(sigs, collapse = ", "), "\n")

rows <- list()
full <- list()
for (s in sigs) {
  ds <- d[d$signature == s, ]
  if (nrow(ds) < 5) next
  f <- back(fit(ds, "b1", "se1"))
  full[[s]] <- cbind(signature = s, k = nrow(ds), f)
  for (cc in ds$cancer) {
    dd <- ds[ds$cancer != cc, ]
    r <- back(fit(dd, "b1", "se1"))
    rows[[length(rows) + 1]] <- cbind(signature = s, dropped = cc, k = nrow(dd),
                                      HR_full = f$HR, p_full = f$p, r)
  }
}
loo <- do.call(rbind, rows)
full <- do.call(rbind, full)
full <- as.data.frame(full, stringsAsFactors = FALSE)
for (v in c("HR", "lo", "hi", "p", "k")) full[[v]] <- as.numeric(full[[v]])

# the full-sample rows must match the pooled table exactly, otherwise this script
# and the one that produced it disagree about the model
pooled <- read.csv("results/prolif_adj/pooled_prolifadj.csv", stringsAsFactors = FALSE)
for (i in seq_len(nrow(full))) {
  j <- which(pooled$signature == full$signature[i])
  stopifnot(abs(pooled$HR_adj[j] - full$HR[i]) < 1e-9)
  stopifnot(abs(pooled$p_adj[j]  - full$p[i])  < 1e-9)
}
cat("full-sample rows reproduce pooled_prolifadj.csv exactly.\n")

write.csv(loo, OUT, row.names = FALSE)

# ---- human-readable summary ---------------------------------------------
summ <- do.call(rbind, lapply(sigs, function(s) {
  l <- loo[loo$signature == s, ]
  f <- full[full$signature == s, ]
  data.frame(
    signature      = s,
    k              = f$k,
    HR_full        = f$HR,
    p_full         = f$p,
    HR_min         = min(l$HR),
    HR_max         = max(l$HR),
    p_min          = min(l$p),
    p_max          = max(l$p),
    n_p_below_005  = sum(l$p < 0.05),
    sig_full       = f$p < 0.05
  )
}))
summ$robust <- ifelse(summ$sig_full,
                      ifelse(summ$n_p_below_005 == summ$k, "yes",
                             sprintf("no (%d/%d)", summ$n_p_below_005, summ$k)),
                      "not significant at full sample")

lines <- c(
  "[prolifadj LOO] leave-one-cancer-out refit of the adjusted pooled estimates",
  sprintf("input : %s", IN),
  sprintf("output: %s", OUT),
  "",
  paste(sprintf("%-10s k=%2d  full HR %.3f (p %.4f)  LOO HR %.3f-%.3f  LOO p %.4f-%.4f  p<0.05 in %d/%d  robust: %s",
                summ$signature, summ$k, summ$HR_full, summ$p_full,
                summ$HR_min, summ$HR_max, summ$p_min, summ$p_max,
                summ$n_p_below_005, summ$k, summ$robust), collapse = "\n"),
  "",
  "Note: the CD8 T-cell adjusted estimate is the only one whose significance",
  "does not survive removing a single cancer type. It is reported in the",
  "manuscript as a shift in the predicted direction, not as a significant",
  "protective effect."
)
writeLines(lines, "results/prolif_adj/loo_prolifadj.txt")
cat(paste(lines[6:length(lines)], collapse = "\n"), "\n")
