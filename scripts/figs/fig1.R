# fig1.R -- study design and conceptual framework
#
# a: a three-stage workflow band instead of nine grey boxes on a serpentine arrow;
# b: cohort landscape, with the germ-layer grouping anchored by a colour band and
#    the deaths column given a header;
# c: the two candidate explanations as a fork, drawn with the same cell glyphs as
#    Supplementary Fig S1 so the paper uses one visual language for a "cell field".
source("scripts/figs/00_tokens.R")
source("scripts/figs/01_data.R")
source("scripts/figs/00_legend.R")
source("scripts/figs/00_cells.R")
source("scripts/figs/00_schematic.R")

W <- 183; H <- 178
H_A <- 38; H_ROW <- 120; H_LEG <- 10; GAP <- 2      # 38+2+120+2+10 = 172
W_B <- 92; W_C <- 87; W_GAP <- 4

# ---------------- panel a: three-stage workflow band ----------------------
# v3 (2026-12-06).  v2 was three equal #F2F2F2 slabs on a full-width rail with a
# hollow dot at every card centre.  At print size those dots read as data points on
# an axis, and three identical slabs give the eye nowhere to enter, so the panel read
# as a placeholder rather than as a workflow.  The rebuild keeps every string and
# moves the hierarchy into the type: numbered disc plus bold stage name above a
# hairline, three content lines inside a soft card below.  Chevrons sit in the
# gutters only -- there is no rail for them to be mistaken for an axis.
STAGES <- list(
  list(name = "Cohort assembly",
       lines = c("33 TCGA cancer types",
                 "\u2212 LAML (no primary tumor), \u2212 TGCT",
                 "31 cohorts, 8,924 tumors")),
  list(name = "Estimation",
       lines = c("7 signatures, z-scored",
                 "per-cancer Cox, 217 models",
                 "age, sex, stage")),
  list(name = "Synthesis",
       lines = c("random-effects meta, I\u00b2 51\u201386%",
                 "meta-regression, 4 moderators",
                 "GLASS replication, n = 43"))
)
CARD_W <- 54
CARD_X0 <- c(4.0, 64.5, 125.0)
CARD_X1 <- CARD_X0 + CARD_W
Y_HDR <- 30.6                       # disc centre and stage-name baseline
Y_RULE <- 27.1                      # hairline under the header row
CARD_Y1 <- 23.1; CARD_Y0 <- 5.1     # 18 mm card: three 5.5 pt lines with air

cards <- do.call(rbind, lapply(seq_along(CARD_X0), function(i)
  mm_card(CARD_X0[i], CARD_Y0, CARD_X1[i], CARD_Y1, id = i)))
body_y <- seq(CARD_Y1 - 4.4, by = -4.0, length.out = 3)

pA <- add_layers(
  mm_canvas(W, H_A) +
    card_layer(cards) +
    disc_layer(CARD_X0 + 2.3, Y_HDR, 4.6) +
    rule_layer(CARD_X0, rep(Y_RULE, 3), CARD_X1, rep(Y_RULE, 3), lw_pt = 0.4) +
    chevron_layer((CARD_X1[1:2] + CARD_X0[2:3]) / 2 - 0.85,
                  (CARD_Y0 + CARD_Y1) / 2, w = 1.8, h = 2.6),
  text_layers(rbind(
    TXT(CARD_X0 + 5.8, Y_HDR, sapply(STAGES, `[[`, "name"),
        size = FS$stage, colour = PAL$ink, face = "bold", hjust = 0),
    TXT(CARD_X0 + 2.3, Y_HDR, as.character(seq_along(STAGES)),
        size = 5.5, colour = "white", face = "bold"),
    do.call(rbind, lapply(seq_along(STAGES), function(i)
      TXT(CARD_X0[i] + 5.8, body_y, STAGES[[i]]$lines,
          size = FS$body, colour = PAL$ink2, hjust = 0)))
  )))

# ---------------- panel b: cohort landscape ------------------------------
mb <- cm
mb <- mb[order(as.integer(mb$germ_layer), -mb$modelled_n), ]
mb$y <- rev(seq_len(nrow(mb)))
mb$rowlab <- paste0(mb$cancer, ifelse(mb$deaths <= 10, "\u2020", ""))

X_DEATH <- 1250; X_BAND <- c(1500, 1640); X_GNAME <- 1880
gb1 <- do.call(rbind, lapply(GERM_ORDER, function(g) {
  yy <- mb$y[as.character(mb$germ_layer) == g]
  data.frame(germ = g, y0 = min(yy) - 0.45, y1 = max(yy) + 0.45,
             mid = (min(yy) + max(yy)) / 2, stringsAsFactors = FALSE)
}))
gb1$lab <- c(endoderm = "Endoderm", mesoderm = "Mesoderm",
             ectoderm = "Ectoderm")[gb1$germ]
gb1$fill <- unname(GERM_COL[gb1$germ])
stopifnot(nrow(gb1) == 3, !any(is.na(gb1$lab)))

pB <- ggplot(mb) +
  geom_rect(data = gb1, aes(xmin = X_BAND[1], xmax = X_BAND[2], ymin = y0, ymax = y1),
            fill = gb1$fill, colour = NA) +
  geom_segment(aes(x = eligible_n, xend = modelled_n, y = y, yend = y),
               linewidth = lw(LW$thin), colour = PAL$ns) +
  geom_point(aes(x = eligible_n, y = y), shape = 21, size = 1.45,
             fill = "white", colour = PAL$ink2, stroke = 0.42) +
  geom_point(aes(x = modelled_n, y = y), shape = 21, size = 1.45,
             fill = GERM_COL[as.character(mb$germ_layer)], colour = PAL$ink2,
             stroke = 0.28) +
  geom_text(aes(x = X_DEATH, y = y, label = deaths), size = fsp(FS$cell),
            colour = PAL$ink2, hjust = 1) +
  annotate("text", x = X_DEATH, y = 32.4, label = "deaths",
           size = fsp(FS$foot), colour = PAL$ink2, hjust = 1, fontface = "italic") +
  annotate("text", x = X_GNAME, y = gb1$mid, label = gb1$lab, angle = 90,
           size = fsp(FS$foot), colour = PAL$ink2) +
  scale_x_log10(breaks = c(30, 100, 300, 1000), expand = c(0, 0)) +
  coord_cartesian(xlim = c(30, 2100), clip = "off") +
  scale_y_continuous(breaks = mb$y, labels = mb$rowlab, expand = c(0.015, 0.015)) +
  labs(x = "Tumors (log scale)", y = NULL) +
  theme_npj() +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(size = FS$cell, colour = PAL$ink, hjust = 1),
        plot.margin = margin(5, 2, 1, 1, unit = "mm"))

# ---------------- panel c: the two candidate explanations ----------------
# v3 (2026-12-06).  v2 wrapped each field in a white box with a 0.35 pt grey stroke.
# Those strokes were chartjunk: five boxes of three different widths, each outlined,
# competing with the cells they were meant to contain.  v3 drops the stroke for a
# soft tint, anchors each branch with a bold title over a hairline, and enlarges the
# cells (5.4 -> 6.2 mm in branch 1, 4.4 -> 5.0 mm in branch 2) so membrane shape and
# nucleus offset survive at print size.  Fields are placed as offsets from a card
# centre, so the three tissue cards can be resized without re-deriving 18 coordinates.
VIGN_D <- 6.2; VIGN_D2 <- 5.0

mk_field <- function(cx, cy, dx, dy, types, d, seed) {
  cells <- data.frame(x = cx + dx, y = cy + dy, type = types, stringsAsFactors = FALSE)
  glyphs <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    cell_glyph(cells$x[i], cells$y[i], d, cells$type[i], id = i, seed = seed + i)
  }))
  list(cells = cells, glyphs = glyphs)
}

# branch 1 -- composition reverses while the field size is held constant
f1a <- mk_field(20.75, 98, c(-9.5, 1.5, 12.5, -4.5), c(7, 3, 6, -4),
                c("imm", "imm", "imm", "mal"), VIGN_D, 100)
f1b <- mk_field(66.25, 98, c(8.5, -2.5, -13.5, 5.5), c(7, 3, 6, -4),
                c("mal", "mal", "mal", "imm"), VIGN_D, 200)

# branch 2 -- composition held at 3 + 3 and only the arrangement varies.  The claim
# is about architecture, not abundance, so the counts must never differ here.
f2a <- mk_field(13.3, 49, c(-7, -1, 5, -6, 0, 6), c(8, 8, 8, -8, -8, -8),
                c("imm", "imm", "imm", "mal", "mal", "mal"), VIGN_D2, 300)
f2b <- mk_field(43.5, 49, c(-7, 1, 8, -1, 6, -4), c(6, 1, -5, 8, 4, -6),
                c("imm", "imm", "imm", "mal", "mal", "mal"), VIGN_D2, 400)
f2c <- mk_field(73.7, 49, c(-6, 0, 7, -7, 4, -1), c(-6, 1, 6, 6, -4, 8),
                c("imm", "imm", "imm", "mal", "mal", "mal"), VIGN_D2, 500)

glyphs <- rbind(f1a$glyphs, f1b$glyphs, f2a$glyphs, f2b$glyphs, f2c$glyphs)

cards_c <- rbind(
  mm_card(0,    84, 41.5, 110.5, id = 11),
  mm_card(45.5, 84, 87,   110.5, id = 12),
  mm_card(0,    33, 26.6,  65, id = 13),
  mm_card(30.2, 33, 56.8,  65, id = 14),
  mm_card(60.4, 33, 87,    65, id = 15)
)

pC <- add_layers(
  mm_canvas(W_C, H_ROW) +
    card_layer(cards_c) +
    geom_polygon(data = glyphs, aes(x = x, y = y, group = group, fill = part),
                 colour = NA) +
    scale_fill_manual(values = CELL_FILL, guide = "none") +
    rule_layer(0, 111.9, W_C, 111.9, colour = PAL$ink2, lw_pt = 0.5) +
    rule_layer(0,  67.9, W_C,  67.9, colour = PAL$ink2, lw_pt = 0.5) +
    rule_layer(0, 15, W_C, 15, colour = PAL$rule, lw_pt = 0.4),
  text_layers(rbind(
    TXT(0, 113.5, "Proliferation\u2013dilution", size = FS$stage, colour = PAL$ink,
        face = "bold", hjust = 0, vjust = 0),
    TXT(c(20.75, 66.25), 80.5, c("Low proliferation", "High proliferation"),
        size = FS$label, colour = PAL$ink2),
    TXT(c(20.75, 66.25), 76.5, c("Immune signal intact; HR far from 1",
                               "Immune signal diluted; HR closer to 1"),
        size = FS$caption, colour = PAL$ink2),
    TXT(0, 69.5, "Tissue of origin", size = FS$stage, colour = PAL$ink,
        face = "bold", hjust = 0, vjust = 0),
    TXT(c(13.3, 43.5, 73.7), 29.5, c("Endoderm", "Mesoderm", "Ectoderm"),
        size = FS$label, colour = PAL$ink2),
    TXT(0, 25, "Distinct immune architecture; effect not transferable",
        size = FS$caption, colour = PAL$ink2, hjust = 0),
    TXT(W_C / 2, 10, "Both tested as univariate moderators",
        size = FS$label, colour = PAL$ink)
  )))

# ---------------- legend strip -------------------------------------------
leg_cells <- rbind(
  cell_glyph(5.0, 5.6, 4.2, "mal", id = 1, seed = 7),
  cell_glyph(52.0, 5.6, 4.2, "imm", id = 2, seed = 8)
)
p_leg <- mm_canvas(W, H_LEG) +
  geom_polygon(data = mm_disc(110.0, 6.2, 2.9), aes(x = x, y = y), fill = "white",
               colour = PAL$ink2, linewidth = lw(0.42)) +
  geom_polygon(data = mm_disc(110.0, 2.4, 2.9), aes(x = x, y = y), fill = PAL$ink2,
               colour = PAL$ink2, linewidth = lw(0.28)) +
  annotate("text", x = 113.0, y = 6.2, hjust = 0, size = fsp(FS$legend),
           colour = PAL$ink, label = "eligible, matched expression and survival") +
  annotate("text", x = 113.0, y = 2.4, hjust = 0, size = fsp(FS$legend),
           colour = PAL$ink, label = "modeled, entered the Cox models") +
  geom_polygon(data = leg_cells, aes(x = x, y = y, group = group, fill = part),
               colour = NA) +
  scale_fill_manual(values = CELL_FILL, guide = "none") +
  annotate("text", x = 8.0, y = 5.6, hjust = 0, size = fsp(FS$legend),
           colour = PAL$ink, label = "malignant cell") +
  annotate("text", x = 55.0, y = 5.6, hjust = 0, size = fsp(FS$legend),
           colour = PAL$ink, label = "immune cell") +
  annotate("text", x = 70.0, y = 5.6, hjust = 0, size = fsp(FS$foot),
           colour = PAL$ink2, label = NOTE_DEATHS) +
  annotate("text", x = 8.0, y = 1.6, hjust = 0, size = fsp(FS$foot),
           colour = PAL$ink2,
           label = "Panel b shows observed cohort counts; panel c is schematic (fields not drawn to scale).")

# ---------------- compose -------------------------------------------------
TAG_GP <- gpar(fontsize = FS$panel, fontface = "bold", fontfamily = "Arial")

draw_all <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(
    5, 1, heights = unit(c(H_A, GAP, H_ROW, GAP, H_LEG), "mm"))))

  print(pA, vp = viewport(layout.pos.row = 1))
  grid.text("a", x = unit(1.6, "mm"), y = unit(1, "npc") - unit(0.6, "mm"),
            just = c("left", "top"), gp = TAG_GP, vp = viewport(layout.pos.row = 1))

  pushViewport(viewport(layout.pos.row = 3))
  pushViewport(viewport(layout = grid.layout(
    1, 3, widths = unit(c(W_B, W_GAP, W_C), "mm"), heights = unit(H_ROW, "mm"))))
  print(pB, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  grid.text("b", x = unit(1.6, "mm"), y = unit(1, "npc") - unit(0.6, "mm"),
            just = c("left", "top"), gp = TAG_GP,
            vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(pC, vp = viewport(layout.pos.row = 1, layout.pos.col = 3))
  grid.text("c", x = unit(1.6, "mm"), y = unit(1, "npc") - unit(0.6, "mm"),
            just = c("left", "top"), gp = TAG_GP,
            vp = viewport(layout.pos.row = 1, layout.pos.col = 3))
  popViewport(2)

  print(p_leg, vp = viewport(layout.pos.row = 5))
  popViewport()
}

save_fig_fn(draw_all, "Fig1_design", W, H)

# the four vignettes must not overlap: same diameter, minimum centre distance
for (fl in list(f1a, f1b)) assert_field(fl$cells, VIGN_D, sum(fl$cells$type == "mal"),
                                        sum(fl$cells$type == "imm"))
for (fl in list(f2a, f2b, f2c)) assert_field(fl$cells, VIGN_D2,
                                             sum(fl$cells$type == "mal"),
                                             sum(fl$cells$type == "imm"))
cat("Fig1 saved. Cohorts:", nrow(mb), " deaths sum:", sum(mb$deaths),
    " modelled sum:", sum(mb$modelled_n), "\n")
cat("Fig1 cell fields: d =", VIGN_D, "mm (branch 1),", VIGN_D2, "mm (branch 2)\n")
