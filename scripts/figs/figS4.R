# figS4.R -- what adjusting for proliferation does to the pooled estimates
#
# Panel a: pooled hazard ratios for the seven signatures before and after adding
#          the sample-level proliferation score as a covariate to every per-cancer
#          Cox model.  The CD8 T-cell interval moves off 1; nothing else changes
#          its direction or its significance.
# Panel b: the same CD8 T-cell estimate with one cancer type removed at a time.
#          Sixteen of the 31 intervals include 1, which is why the manuscript
#          reports the shift as directionally consistent with dilution rather
#          than as a significant protective effect.  Without this panel the
#          reader cannot see how close to the threshold the pooled p = 0.041 is.
#
# Both panels use a log hazard-ratio axis: a linear axis compresses the
# protective side and makes 0.85-to-0.95 look wider than 1.00-to-1.20.
# Limits are set with coord_cartesian(), never with scale_x_log10(limits=),
# which silently drops out-of-range points.
#
# Inputs: results/prolif_adj/pooled_prolifadj.csv   (run_sens_prolifadj.R)
#         results/prolif_adj/loo_prolifadj.csv      (run_prolifadj_loo.R)
source("scripts/figs/00_tokens.R")
source("scripts/figs/00_inputs.R")
source("scripts/figs/00_legend.R")

check_inputs(FIGURE_INPUTS[grepl("figS4", FIGURE_INPUTS$used_by), ])

W <- 183; H <- 100
TAG_GP <- gpar(fontsize = FS$panel, fontface = "bold", fontfamily = "Arial")

pooled <- read.csv("results/prolif_adj/pooled_prolifadj.csv", stringsAsFactors = FALSE)
loo    <- read.csv("results/prolif_adj/loo_prolifadj.csv",    stringsAsFactors = FALSE)

stopifnot(nrow(pooled) == 7)
stopifnot(all(c("HR_unadj", "lo_unadj", "hi_unadj", "HR_adj", "lo_adj", "hi_adj")
              %in% names(pooled)))

# ---- display labels (the csv carries analysis names, the figures carry the
#      names used in the text) ------------------------------------------------
LAB <- c(CD8_cyto = "CD8 T cells", TLS = "TLS", IFNg_path = "IFN\u2013\u03b3",
         cDC2 = "cDC2", CAF = "CAF", TAN = "TAN", Prolifer = "Proliferation\n(not estimable)")
ORD <- c("Prolifer", "TAN", "CAF", "cDC2", "IFNg_path", "TLS", "CD8_cyto")
pooled$label <- factor(unname(LAB[pooled$signature]), levels = unname(LAB[ORD]))
pooled$y     <- as.numeric(pooled$label)
pooled$estimable <- !is.na(pooled$HR_adj)

DODGE <- 0.16
pooled$y_u <- pooled$y - DODGE
pooled$y_a <- pooled$y + DODGE

# Guards: the manuscript quotes 0.96 -> 0.92, and 16 of 31 intervals including 1.
cd8 <- pooled[pooled$signature == "CD8_cyto", ]
stopifnot(abs(cd8$HR_unadj - 0.9627) < 0.002, abs(cd8$HR_adj - 0.9242) < 0.002)
stopifnot(abs(cd8$p_adj - 0.0409) < 0.002)

est <- pooled[pooled$estimable, ]

# ---- panel a: paired estimates with both intervals -----------------------
# Two rows per signature (unadjusted below, adjusted above) so the two intervals
# never overplot; the connecting segment runs between the two point estimates.
XS_A <- c(0.79, 1.36)
pA <- ggplot(pooled) +
  geom_vline(xintercept = 1, linetype = "22", linewidth = lw(LW$ref),
             colour = PAL$ref) +
  geom_segment(data = est, aes(x = HR_unadj, xend = HR_adj,
                               y = y_u, yend = y_a),
               linewidth = lw(LW$thin), colour = PAL$ring_ns) +
  geom_errorbarh(aes(y = y_u, xmin = lo_unadj, xmax = hi_unadj),
                 height = 0, linewidth = lw(LW$thin), colour = PAL$ink2) +
  geom_errorbarh(data = est, aes(y = y_a, xmin = lo_adj, xmax = hi_adj),
                 height = 0, linewidth = lw(LW$thin), colour = PAL$ink) +
  geom_point(aes(x = HR_unadj, y = y_u), shape = 21, size = 1.6,
             stroke = STROKE[["disc"]], fill = "white", colour = PAL$ink2) +
  geom_point(data = est, aes(x = HR_adj, y = y_a), shape = 21, size = 1.6,
             stroke = STROKE[["disc"]], fill = PAL$ink, colour = PAL$ink) +
  scale_x_log10(breaks = c(0.80, 0.85, 0.90, 0.95, 1.00, 1.10, 1.20, 1.30),
                labels = c("0.80", "0.85", "0.90", "0.95", "1.00", "1.10",
                           "1.20", "1.30")) +
  scale_y_continuous(breaks = pooled$y, labels = pooled$label) +
  coord_cartesian(xlim = XS_A, ylim = c(0.35, 7.6), clip = "off") +
  labs(x = "Pooled hazard ratio (log scale)", y = NULL) +
  theme_npj(7) +
  theme(panel.grid.major.y = element_line(linewidth = lw(LW$thin),
                                          colour = PAL$band),
        axis.text.y = element_text(size = FS$label))

# ---- panel b: CD8, one cancer type removed at a time --------------------
cd8l <- loo[loo$signature == "CD8_cyto", ]
stopifnot(nrow(cd8l) == 31)
cd8l$crosses <- cd8l$lo < 1 & cd8l$hi > 1
cd8l$dropped <- factor(cd8l$dropped, levels = cd8l$dropped[order(cd8l$HR)])
cd8l$y <- as.numeric(cd8l$dropped)
n_cross <- sum(cd8l$crosses)
stopifnot(n_cross == 16)

XS_B <- c(0.835, 1.02)
pB <- ggplot(cd8l) +
  geom_vline(xintercept = 1, linetype = "22", linewidth = lw(LW$ref),
             colour = PAL$ref) +
  geom_vline(xintercept = cd8$HR_adj, linewidth = lw(LW$ref),
             colour = PAL$ink2) +
  geom_errorbarh(aes(y = y, xmin = lo, xmax = hi, colour = crosses),
                 height = 0, linewidth = lw(LW$thin)) +
  geom_point(aes(x = HR, y = y, fill = crosses), shape = 21, size = 1.05,
             stroke = STROKE[["ring_ns"]], colour = PAL$ink2) +
  scale_colour_manual(values = c(`FALSE` = PAL$ink, `TRUE` = PAL$ink2),
                      guide = "none") +
  scale_fill_manual(values = c(`FALSE` = PAL$ink, `TRUE` = "white"),
                    guide = "none") +
  scale_x_log10(breaks = c(0.85, 0.90, 0.95, 1.00),
                labels = c("0.85", "0.90", "0.95", "1.00")) +
  scale_y_continuous(breaks = cd8l$y, labels = cd8l$dropped) +
  coord_cartesian(xlim = XS_B, ylim = c(-0.9, 31.6)) +
  annotate("text", x = 0.842, y = -0.55,
           label = sprintf("%d of %d intervals include 1", n_cross, nrow(cd8l)),
           hjust = 0, vjust = 0, size = fsp(FS$stat), colour = PAL$ink) +
  labs(x = "Pooled hazard ratio, one cancer type removed (log scale)", y = NULL) +
  theme_npj(7) +
  theme(axis.text.y = element_text(size = FS$cell),
        panel.grid.major.y = element_line(linewidth = lw(LW$thin),
                                          colour = PAL$band))

# ---- assemble ------------------------------------------------------------
GUT <- 10
WA  <- 74
WB  <- W - WA - GUT

draw_all <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(
    1, 3, widths = unit(c(WA, GUT, WB), "mm"), heights = unit(H, "mm"))))
  for (i in 1:2) {
    vp <- viewport(layout.pos.row = 1, layout.pos.col = 2 * i - 1)
    print(list(pA, pB)[[i]], vp = vp)
    grid.text(c("a", "b")[i], x = unit(1.6, "mm"),
              y = unit(1, "npc") - unit(0.6, "mm"), just = c("left", "top"),
              gp = TAG_GP, vp = vp)
  }
  popViewport()
}

save_fig_fn(draw_all, "FigS4_prolifadj", W, H)

cat("FigS4 saved.\n")
cat(sprintf("panel a: %d signatures, %d estimable\n", nrow(pooled), sum(pooled$estimable)))
cat(sprintf("panel b: %d of %d leave-one-out intervals include HR = 1\n",
            n_cross, nrow(cd8l)))
