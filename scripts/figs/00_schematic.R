# 00_schematic.R -- shared millimetre-coordinate furniture for the hand-drawn panels.
#
# Why this file exists: Fig 1a, Fig 1c, Fig S1 and the graphical abstract are all
# assembled from the same small vocabulary -- a soft card, a numbered disc, a
# hairline rule, a chevron connector.  Before v3 each script re-derived those shapes
# by hand, which is how Fig 1a ended up as three equal grey slabs and Fig GA as five
# unequal rounded boxes: the vocabulary was there, the *weights* were not shared.
#
# Contract, identical to 00_legend.R: callers pass millimetres.  Helpers return a
# bare data.frame to be handed to a geom, or a ggplot layer (or a list of them).
# Text always goes through TXT()/text_layers(), so one size token cannot be applied
# at two different sizes in two places.
#
# Deliberately absent: composites that compute their own geometry (a full stage
# card, a metric row).  Two attempts at those produced callers with 15 mm of
# unexplained padding and an id counter that could collide; the panels are short
# enough to lay out explicitly, which is also easier to audit against the PDF.
# Nothing here draws data.  Containers and connective tissue only.

source("scripts/figs/00_tokens.R")

# ---- text ---------------------------------------------------------------
# One row per string.  `size` is in pt and carried through fsp() untouched;
# grouping happens in text_layers() so a panel costs one geom per style, not one
# geom per string.  colour/face/hjust/vjust are per-string, so a caption can sit
# left-aligned under a centred field without a second layer.
TXT <- function(x, y, label, size = FS$body, colour = PAL$ink,
                face = "plain", hjust = 0.5, vjust = 0.5, angle = 0) {
  n <- max(length(x), length(y), length(label))
  data.frame(x = rep_len(x, n), y = rep_len(y, n), label = rep_len(label, n),
             size = rep_len(size, n), colour = rep_len(colour, n),
             face = rep_len(face, n), hjust = rep_len(hjust, n),
             vjust = rep_len(vjust, n), angle = rep_len(angle, n),
             stringsAsFactors = FALSE)
}

text_layers <- function(df) {
  if (is.null(df) || !nrow(df)) return(list())
  key <- paste(df$size, df$colour, df$face, df$hjust, df$vjust, df$angle, sep = "|")
  lapply(split(df, key), function(g) {
    geom_text(data = g, aes(x = x, y = y, label = label),
              size = fsp(g$size[1]), colour = g$colour[1],
              fontface = g$face[1], hjust = g$hjust[1], vjust = g$vjust[1],
              angle = g$angle[1], lineheight = 0.95)
  })
}

# ---- containers ---------------------------------------------------------
# Soft card: rounded rectangle, fill only, no stroke.  A stroked box was the single
# strongest "PowerPoint" tell in the previous version -- the border competes with
# the content and, at 0.35 pt, prints as a grey smear on coated stock.
mm_card <- function(x0, y0, x1, y1, r = SPACE[["card_r"]], id = 1L, n = 8) {
  mm_roundrect(x0, y0, x1, y1, r = r, id = id, n = n)
}

card_layer <- function(df, fill = PAL$tint) {
  geom_polygon(data = df, aes(x = x, y = y, group = id), fill = fill, colour = NA)
}

# Numbered disc: solid ink circle.  The only filled ink shape in the schematic
# layer, which is what makes it read as a step marker rather than as a data point.
disc_layer <- function(cx, cy, d = 4.6, fill = PAL$ink) {
  cx <- rep_len(cx, max(length(cx), length(cy)))
  cy <- rep_len(cy, length(cx))
  df <- do.call(rbind, lapply(seq_along(cx), function(i) mm_disc(cx[i], cy[i], d, id = i)))
  geom_polygon(data = df, aes(x = x, y = y, group = id), fill = fill, colour = NA)
}

# Hairline: one weight for every separator, so no rule looks accidental.
rule_layer <- function(x0, y0, x1, y1, colour = PAL$rule, lw_pt = 0.35, ...) {
  geom_segment(data = data.frame(x0 = x0, y0 = y0, x1 = x1, y1 = y1),
               aes(x = x0, y = y0, xend = x1, yend = y1),
               linewidth = lw(lw_pt), colour = colour, ...)
}

# ---- connectors ---------------------------------------------------------
# A chevron, not an arrowhead on a rail.  The v2 rail ran the full page width and
# carried a hollow dot at each card centre; at print size the dots read as data
# points on an axis, which is precisely the wrong metaphor for a workflow.  A bare
# chevron in the gutter says "next" and nothing else.
chevron_layer <- function(x, y, w = 1.8, h = 2.6, colour = PAL$ink2, lw_pt = 0.7) {
  y <- rep_len(y, length(x))          # a scalar y used to index NA at i > 1
  df <- do.call(rbind, lapply(seq_along(x), function(i) {
    data.frame(x = c(x[i], x[i] + w, x[i]),
               y = c(y[i] + h, y[i], y[i] - h), id = i)
  }))
  geom_path(data = df, aes(x = x, y = y, group = id),
            linewidth = lw(lw_pt), colour = colour,
            lineend = "round", linejoin = "round")
}

# ---- assembly -----------------------------------------------------------
# ggplot2 defines `+` only between a plot and a layer, so Reduce() over two layer
# objects aborts with "Cannot add <ggproto> objects together".  Fold into the canvas.
add_layers <- function(p, layers) {
  if (is.null(layers)) return(p)
  if (inherits(layers, "Layer")) return(p + layers)
  for (l in layers) p <- p + l
  p
}
