# 留存判定: 分析计算 | 复用(三个 run_attr_* 脚本共用，改口径只需改这一处) | 对应技能: 无
# 用法: 被 source("scripts/lib/attr_data.R") 加载，不单独执行
# scripts/lib/attr_data.R
# 统一归因取数（避免 germ 分类在多脚本中重复硬编码）
# 用途：S1 R²审计 / S2 leave-one-out / S3 多方法一致性
# 注意：本文件不写任何输出，仅供 source()

suppressMessages(library(metafor))

ENDODERM <- c("LIHC","COAD","READ","STAD","ESCA","PAAD","CHOL",
              "LUAD","LUSC","THCA","CESC","BLCA","PRAD","THYM")
MESODERM <- c("KIRC","KIRP","KICH","OV","UCS","SARC","MESO",
              "LAML","DLBC","TGCT","ACC","UCEC")
ECTODERM <- c("GBM","LGG","SKCM","HNSC","PCPG","UVM","BRCA")

SIGS <- c("CD8_cyto","TLS","CAF","TAN","cDC2","IFNg_path","Prolifer")
MODS <- c("prolif_abs","estimate_abs","germ","median_TMB")

germ_layer <- function(a) {
  ifelse(a %in% ENDODERM, "endoderm",
         ifelse(a %in% ECTODERM, "ectoderm", "mesoderm"))
}

# 读入并合并归因用数据；返回 217 行（31 癌种 x 7 签名）的 data.frame
# 依赖：results/specB/per_cancer_three.csv
#       results/specB/moderators_abs.csv
#       results/cancer_tmb.csv
load_attr_data <- function(version = "B2", verbose = TRUE) {
  res  <- read.csv("results/specB/per_cancer_three.csv", stringsAsFactors = FALSE)
  mods <- read.csv("results/specB/moderators_abs.csv", stringsAsFactors = FALSE)
  tmb  <- read.csv("results/cancer_tmb.csv", stringsAsFactors = FALSE)

  res$germ <- factor(germ_layer(res$cancer),
                     levels = c("endoderm","mesoderm","ectoderm"))
  d <- merge(res, mods, by = "cancer", all.x = TRUE)
  d <- merge(d, tmb,  by = "cancer", all.x = TRUE)
  d <- d[d$version == version & is.finite(d$beta) & d$se > 0, ]

  # 断言：与 run_meta_v5.R 的口径完全一致
  n_cancer <- length(unique(d$cancer))
  if (n_cancer != 31L) stop(sprintf("expected 31 cancers, got %d", n_cancer))
  if (nrow(d) != 217L) stop(sprintf("expected 217 rows, got %d", nrow(d)))
  # germ 计数按唯一癌种，不能按行（每癌种 7 行）
  cg <- unique(d[, c("cancer", "germ")])
  gt <- table(cg$germ)
  if (gt[["endoderm"]] != 14L || gt[["mesoderm"]] != 10L || gt[["ectoderm"]] != 7L)
    stop(sprintf("germ layer imbalance: %s",
                 paste(names(gt), as.integer(gt), sep="=", collapse=" ")))
  for (sg in SIGS)
    if (sum(d$signature == sg) != 31L)
      stop(sprintf("signature %s does not have 31 rows", sg))

  if (verbose)
    message(sprintf("[attr_data] %d rows, %d cancers, germ 14/10/7 OK", nrow(d), n_cancer))
  d
}

# 单个模型的 τ² 与 R² 归因
# R² 定义：(tau2_null - tau2_model) / tau2_null，与 metafor 的 R2 字段同口径（百分数）
# raw_R2 允许负值；R2_reported 为 metafor 原值（负值被 floor 至 0）
r2_raw <- function(d, mod, knha = TRUE) {
  d <- d[is.finite(d$beta) & d$se > 0, ]
  if (nrow(d) < 8) return(NULL)
  n0 <- tryCatch(rma(yi = beta, sei = se, data = d, method = "REML"),
                 error = function(e) NULL)
  m  <- tryCatch(rma(yi = beta, sei = se,
                     mods = as.formula(paste("~", mod)),
                     data = d, method = "REML",
                     test = if (knha) "knha" else "z"),
                 error = function(e) NULL)
  if (is.null(n0) || is.null(m)) return(NULL)
  list(
    k           = nrow(d),
    tau2_null   = n0$tau2,
    tau2_model  = m$tau2,
    raw_R2      = 100 * (n0$tau2 - m$tau2) / n0$tau2,
    R2_reported = if (is.null(m$R2)) NA_real_ else m$R2,
    p           = if (mod == "germ") m$QMp else m$pval[2],
    QMp         = m$QMp,
    fit         = m
  )
}

# 批量：对某签名的全部 4 个 moderator 求值
attr_one_sig <- function(d, sg) {
  ds <- d[d$signature == sg, ]
  do.call(rbind, lapply(MODS, function(mn) {
    r <- r2_raw(ds, mn)
    if (is.null(r)) return(NULL)
    data.frame(signature = sg, moderator = mn, k = r$k,
               tau2_null = r$tau2_null, tau2_model = r$tau2_model,
               R2_reported = r$R2_reported, raw_R2 = r$raw_R2,
               p = r$p, QMp = r$QMp, stringsAsFactors = FALSE)
  }))
}
