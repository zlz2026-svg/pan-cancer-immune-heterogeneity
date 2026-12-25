# figS3.R -- single-cell validation of immune-signal dilution
#
# Panel a: single-cell malignant-cell fraction vs immune-cell fraction (17 cancer
#          types mapped to TCGA) -- the negative slope is the dilution signal.
# Panel b: bulk per-cancer proliferation score vs single-cell cycling-cell
#          fraction -- confirms the bulk signature tracks real cycling activity.
#
# Replaces the matplotlib version (scripts/figs/figS3_sc.py), which sat outside the
# pipeline: DejaVu Sans, 300 dpi, 175.6 mm wide, default matplotlib blue, four
# spines, no SVG, and invisible to both QA scripts.  This version uses the shared
# token set, so it carries Arial, 183 mm, 600 dpi, the locked palette and live
# SVG text like the other seven figures.
#
# Input: results/sc_dilution/sc_bulk_comparison.csv (produced by
#        scripts/run_sc_dilution_tests.py).  Only obs-level cell annotations are
#        used upstream, so no gene expression enters this figure.
source("scripts/figs/00_tokens.R")
source("scripts/figs/00_inputs.R")
source("scripts/figs/00_legend.R")

check_inputs(FIGURE_INPUTS[grepl("figS3", FIGURE_INPUTS$used_by), ])

W <- 183; H <- 80
TAG_GP <- gpar(fontsize = FS$panel, fontface = "bold", fontfamily = "Arial")

cmp <- read.csv("results/sc_dilution/sc_bulk_comparison.csv",
                stringsAsFactors = FALSE)
stopifnot(nrow(cmp) == 17)
stopifnot(all(c("p_malignant", "p_immune", "bulk_prolif", "p_cycling") %in% names(cmp)))

# ---- statistics (recomputed here, not copied from the text) --------------
# cor.test(method = "spearman") returns p = 0 for very small values (AS 89
# underflows), so the p-value is derived from the t approximation of the
# Spearman coefficient, which is also what scipy.stats.spearmanr uses and
# therefore what the numbers in the manuscript come from.
sp <- function(x, y) unname(cor(x, y, method = "spearman"))
sp_p <- function(r, n) 2 * pt(abs(r) * sqrt((n - 2) / (1 - r^2)), n - 2,
                              lower.tail = FALSE)
r_a <- sp(cmp$p_malignant, cmp$p_immune)
p_a <- sp_p(r_a, nrow(cmp))
r_b <- sp(cmp$bulk_prolif, cmp$p_cycling)
p_b <- sp_p(r_b, nrow(cmp))

# Guards against silent drift: the text quotes -0.885 / 0.60 / 0.011 / 2.4e-6.
stopifnot(abs(r_a + 0.885) < 0.002, abs(r_b - 0.60) < 0.005)
stopifnot(abs(p_b - 0.011) < 0.002, p_a < 5e-6)

# ---- helpers -------------------------------------------------------------
MINUS <- "\u2212"                       # typeset minus, not U+002D
# 2026-12-25 (A6.3): the old label used U+207B / U+2076 (superscript minus and
# six).  Arial (the figure family) contains U+2076 but not U+207B, so the minus
# rendered as a tofu box.  The small-p line is now one ordinary string with both
# superscript characters drawn in Segoe UI (which covers them) at the same 5.5 pt
# size as the rest of the block -- no plotmath superscript, whose 0.7x glyph would
# fall below the 5 pt floor and overlap the "10".
SUP_FAMILY <- "Segoe UI"
stat_block <- function(r, p, y) {
  l1 <- if (p < 1e-4) {
    sprintf("Spearman r = %s%.3f", if (r < 0) MINUS else "", abs(r))
  } else {
    sprintf("Spearman r = %s%.2f", if (r < 0) MINUS else "", abs(r))
  }
  if (p < 1e-4) {
    e <- floor(log10(p))
    m <- p / 10^e
    l2 <- sprintf("p = %.1f \u00d7 10\u207b\u2076", m)
    fam2 <- SUP_FAMILY
  } else {
    l2 <- sprintf("p = %.3f", p)
    fam2 <- NULL
  }
  list(x = 0.03, y = y, l1 = l1, l2 = l2, fam2 = fam2)
}

fit_line <- function(d, xv, yv) {
  cf <- coef(lm(d[[yv]] ~ d[[xv]]))
  xs <- seq(min(d[[xv]]), max(d[[xv]]), length.out = 60)
  data.frame(x = xs, y = cf[1] + cf[2] * xs)
}

base_panel <- function(d, xv, yv, xlab, ylab, xlim, ylim, r, p, ystat, xbreaks) {
  st <- stat_block(r, p, ystat)
  dl <- 0.051 * diff(ylim)           # one text line, in data units
  ggplot(d, aes(x = .data[[xv]], y = .data[[yv]])) +
    geom_point(size = 1.5, shape = 21, fill = PAL$ink2, colour = "white",
               stroke = 0.25) +
    geom_line(data = fit_line(d, xv, yv), aes(x = x, y = y),
              colour = PAL$prot, linewidth = lw(LW$ci), inherit.aes = FALSE) +
    annotate("text", x = st$x, y = st$y, label = st$l1, hjust = 0, vjust = 1,
             size = fsp(FS$stat), colour = PAL$ink) +
    annotate("text", x = st$x, y = st$y - dl, label = st$l2, hjust = 0, vjust = 1,
             size = fsp(FS$stat), colour = PAL$ink, family = st$fam2) +
    # explicit breaks: an automatic 1.00 tick just outside xlim is clipped to a
    # lone "0" that looks like a stray glyph inside the panel
    scale_x_continuous(breaks = xbreaks, expand = expansion(mult = 0.04)) +
    scale_y_continuous(expand = expansion(mult = 0.06)) +
    coord_cartesian(xlim = xlim, ylim = ylim) +
    labs(x = xlab, y = ylab) +
    theme_npj(7)
}

pA <- base_panel(cmp, "p_malignant", "p_immune",
                 "Malignant-cell fraction (single-cell)",
                 "Immune-cell fraction (single-cell)",
                 c(0, 0.90), c(0, 1.02), r_a, p_a, 1.02,
                 seq(0, 0.75, by = 0.25))
pB <- base_panel(cmp, "bulk_prolif", "p_cycling",
                 "Bulk proliferation score (per cancer)",
                 "Cycling-cell fraction (single-cell)",
                 c(2.0, 6.4), c(0, 0.20), r_b, p_b, 0.20,
                 seq(2, 6, by = 1))

# ---- assemble: two equal columns on one 183 mm canvas --------------------
# A 5 mm gutter keeps the rotated y-axis title of panel b off the right edge of
# panel a; without it the two plots share one boundary and the title reads as a
# stray glyph inside panel a.
GUT <- 5
COL <- (W - GUT) / 2

draw_all <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(
    1, 3, widths = unit(c(COL, GUT, COL), "mm"), heights = unit(H, "mm"))))
  for (i in 1:2) {
    vp <- viewport(layout.pos.row = 1, layout.pos.col = 2 * i - 1)
    print(list(pA, pB)[[i]], vp = vp)
    grid.text(c("a", "b")[i], x = unit(1.6, "mm"),
              y = unit(1, "npc") - unit(0.6, "mm"), just = c("left", "top"),
              gp = TAG_GP, vp = vp)
  }
  popViewport()
}

save_fig_fn(draw_all, "FigS3_singlecell_dilution", W, H)

cat("FigS3 saved.\n")
cat(sprintf("panel a: r = %.3f, p = %.2e (k = %d)\n", r_a, p_a, nrow(cmp)))
cat(sprintf("panel b: r = %.3f, p = %.4f (k = %d)\n", r_b, p_b, nrow(cmp)))
