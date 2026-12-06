# figGA.R -- Graphical Abstract (183 x 120 mm, 3:2)
#
# Three-column narrative plus a closing line, per figures/briefs/01_GraphicalAbstract.md:
#   Column 1 "Data"          -- 31 germ-layer squares (14 / 10 / 7 in three runs)
#   Column 2 "Heterogeneity" -- a diverging axis: the same signature points both ways
#   Column 3 "Attribution"   -- five attributed shares
#   Closing line             -- the one-sentence consequence
#
# v3 (2026-12-06).  v2 failed on composition, not on content: the 31-square block and
# the two-tone bar both sat low on the canvas, leaving the top 60 mm empty, while five
# filled cards at 13 mm each made the right-hand column carry roughly three times the
# visual weight of the other two.  A two-tone bar with an arrowhead at each end was
# also read as a progress bar rather than as a reversal.  v3 keeps the three columns,
# the palette, every number and the closing sentence; it rebuilds the middle column as
# an explicitly diverging axis and the right column as ruled metric rows, and it
# aligns all three columns on one top and one bottom edge.
#
# Coordinates are mm-canvas (y = 0 at the bottom).
source("scripts/figs/00_tokens.R")
source("scripts/figs/00_legend.R")
source("scripts/figs/00_schematic.R")

W <- 183; H <- 120
Y_TOP <- 110; Y_BOT <- 34        # common vertical extent of the three columns

# ---- Column 1: 31 squares -------------------------------------------------
# 6 rows x 6 columns with the last row short: 14 endoderm, 10 mesoderm, 7 ectoderm,
# filled in three runs so the colour blocks read left-to-right, top-to-bottom.
sq <- 6.6; gap <- 3.3; pitch <- sq + gap
grid_w <- 6 * sq + 5 * gap                 # 56.1 mm -- the block is act 1, so it is sized as the anchor
grid_x0 <- 8 + (60 - grid_w) / 2           # centred in the 8-68 column
grid_top <- Y_TOP

n_endo <- 14; n_meso <- 10; n_ecto <- 7
types <- c(rep("endoderm", n_endo), rep("mesoderm", n_meso), rep("ectoderm", n_ecto))
sq_df <- do.call(rbind, lapply(seq_along(types), function(i) {
  r <- (i - 1) %/% 6L
  c <- (i - 1) %% 6L
  mm_rect(grid_x0 + c * pitch, grid_top - r * pitch - sq,
          grid_x0 + c * pitch + sq, grid_top - r * pitch)
}))
sq_df$fill <- unname(GERM_COL[types])
grid_bottom <- grid_top - 6 * pitch + gap

c1_stats <- data.frame(
  x = grid_x0 + grid_w / 2,
  y = grid_bottom - c(6.9, 13.9, 20.9),
  label = c("31 cancer types", "8,924 tumors", "7 signatures"),
  stringsAsFactors = FALSE
)

# ---- Column 2: the reversal motif -----------------------------------------
# A diverging axis, not a two-tone bar.  The bar read as "we got 50 % of the way";
# the axis reads as "the same signature lands on both sides of 1", which is the claim.
ax_cx <- 101; ax_y <- 70; ax_half <- 24
ax_l <- ax_cx - ax_half; ax_r <- ax_cx + ax_half

head_l <- data.frame(x = c(ax_l - 2.6, ax_l + 0.2, ax_l + 0.2),
                     y = c(ax_y, ax_y + 1.5, ax_y - 1.5), id = 1)
head_r <- data.frame(x = c(ax_r + 2.6, ax_r - 0.2, ax_r - 0.2),
                     y = c(ax_y, ax_y + 1.5, ax_y - 1.5), id = 2)

# ---- Column 3: five attributed shares -------------------------------------
cards <- data.frame(
  name = c("Proliferation", "Stromal\u2013immune content", "Germ layer",
           "Tumor mutational burden", "GLASS validation"),
  value = c("27.6\u201337.5%", "36.5%", "glioma-specific",
            "4.2% maximum", "7/7 consistent"),
  stringsAsFactors = FALSE
)
cx0 <- 132; cx1 <- 178
row_top <- Y_TOP - (seq_len(nrow(cards)) - 1) * 15.2

# ---- closing line ---------------------------------------------------------
band <- mm_rect(8, 8, 178, 20)
band_lab <- data.frame(x = (8 + 178) / 2, y = 14,
                       label = "Immune signatures may need adjustment for proliferation and non-tumoral content",
                       stringsAsFactors = FALSE)

# ---- assemble -------------------------------------------------------------
# Build the five dividers before the layer call: a pipe inside do.call()'s argument
# list binds the lapply() result to the lambda instead of to the rbind().
row_lines <- do.call(rbind, lapply(seq_len(nrow(cards)), function(i)
  mm_rect(cx0, row_top[i] - 15.2, cx1, row_top[i] - 15.2)))

p <- add_layers(
  mm_canvas(W, H) +
    geom_rect(data = sq_df, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = sq_df$fill, colour = NA) +
    rule_layer(ax_l, ax_y, ax_r, ax_y, colour = PAL$ink2, lw_pt = 0.6) +
    geom_polygon(data = head_l, aes(x = x, y = y, group = id),
                 fill = PAL$prot, colour = NA) +
    geom_polygon(data = head_r, aes(x = x, y = y, group = id),
                 fill = PAL$risk, colour = NA) +
    geom_rect(data = band, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = PAL$tint, colour = NA) +
    rule_layer(row_lines$xmin, row_lines$ymin, row_lines$xmax, row_lines$ymin,
               colour = PAL$rule, lw_pt = 0.3),
  text_layers(rbind(
    TXT(c1_stats$x, c1_stats$y, c1_stats$label, size = FS$label, colour = PAL$ink),
    TXT(ax_cx, 86, "Direction reversal", size = FS$stage, colour = PAL$ink, face = "bold"),
    TXT(ax_cx, 83, "I\u00b2 = 51\u201386%", size = FS$body, colour = PAL$ink2),
    TXT(ax_l + 2.2, ax_y - 6.0, "protective", size = FS$body, colour = PAL$ink2, hjust = 0),
    TXT(ax_r - 2.2, ax_y - 6.0, "risk", size = FS$body, colour = PAL$ink2, hjust = 1),
    TXT(cx0, row_top - 5.2, cards$name, size = FS$body, colour = PAL$ink2, hjust = 0),
    TXT(cx0, row_top - 11.0, cards$value, size = FS$axis_title, colour = PAL$ink, hjust = 0),
    TXT(band_lab$x, band_lab$y, band_lab$label, size = FS$axis_title, colour = PAL$ink)
  )))

save_fig(p, "Fig_GA", W, H)
cat("Fig_GA saved:", nrow(sq_df), "squares (", n_endo, "/", n_meso, "/", n_ecto, ")\n")
