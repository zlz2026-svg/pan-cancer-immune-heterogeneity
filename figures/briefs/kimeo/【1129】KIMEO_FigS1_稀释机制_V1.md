# KIMEO 出图指令 · Supplementary Fig. S1（免疫信号稀释）· V1

> **Date:** 2026-11-29 | **Version:** V1 | **Target:** npj Precision Oncology — Supplementary
> **Pattern lineage:** 6-field format per `【0814】…V2_精简.md`; NEGATIVE LIST / SELF-CHECK per `【1104】…Fig6-7_英文.md`; global rules per `figures/briefs/00_GLOBAL_RULES.md`; counting spec inherited from `figures/briefs/02_FigS1_dilution.md`.
> **Status: 参考版 / non-submission.** 投稿版仍用 R 版（`figures/Supplementary_Figure_S1.pdf`）。原因：这张图的科学论点**依赖"所有细胞直径严格相等"**，R 版用 `assert_diameter()` 从渲染后的多边形逐点复核，KIMEO 无法保证。KIMEO 版用于会议 slides、投稿系统附图与宣传图。

## 这张图要说什么（一句话）

**两个同样大小的视野里，低增殖肿瘤的免疫细胞多、信号条满；高增殖肿瘤的恶性细胞多、信号条空。**

---

# GLOBAL RULES — paste at the start of the KIMEO session

1. **Output format.** White, fully opaque background. No border, no drop shadow, no vignette, no page texture. Deliver at the exact canvas size in Field 1 and the exact aspect ratio; never rescale, crop, letterbox or pad.
2. **Language — absolute ban on non-Latin characters.** Every character must be English. No Chinese anywhere, including hidden layers and decoration. No invented pseudo-characters.
3. **No furniture.** No figure title, no panel letters (a, b), no journal name, no citation numbers, no author names, no logo, no watermark, no caption block, no scale bar, no border frame.
4. **Locked palette.** Only: `#2166AC`, `#E08214`, `#0072B2`, `#009E73`, `#CC79A7`, `#4D4D4D`, `#BDBDBD`, `#F2F2F2`, `#FFFFFF`. No other hue, no gradients.
5. **Typography.** Arial or Helvetica only. Minimum 5 pt at final print size. Sentence case. No italics, no bold, no all-caps, no outlined or shadowed text.
6. **Numbers.** Print only the numbers in the `NUMBERS` whitelist. Never invent a number, percentage, p value or unit.
7. **Line work.** Uniform stroke 0.75–1.0 pt. No arrows anywhere in this figure.
8. **Geometry.** Cells are perfect circles. **Every circle in the figure shares one diameter (±5%)** — this is a hard requirement, not a stylistic choice. No real anatomy, no vessels, no DNA, no organelles beyond the single nucleus described below.
9. **Composition.** Left → right. Align to a 4 mm grid. Nothing overlaps, nothing touches the canvas edge, ≥ 4 mm clear space between blocks.
10. **Scientific restraint.** Schematic, not a data plot. No axes, ticks, error bars. No causal arrows. Never use "causes", "drives", "leads to", "proves".
11. **Deliverables.** `FigS1_dilution.svg` + `.png` at 600 dpi equivalent.
12. **Rules outrank aesthetics.** If a rule conflicts with a prettier result, follow the rule; if it cannot be met, say so.

---

# FIGURE — Supplementary Fig. S1

## Field 1 — Scientific Content

**Canvas 183 × 95 mm, ratio ~1.93:1 (use KIMEO `16:9` and accept a small crop margin; keep all content ≥ 8 mm from the top and bottom edges).**

Two fields of view, side by side, **identical in size (70 × 50 mm)**, sharing one horizontal centre line.

### Left field — Low proliferation

- Position: left edge of the drawing area; outline is a thin rectangle with 1 mm rounded corners, 0.5 pt `#BDBDBD`.
- **Exactly 24 cells** inside, all the same diameter: **6 malignant + 18 immune.**
- Malignant (orange `#CC79A7` fill): **large eccentric nucleus** (about 0.28 × 0.21 of the cell diameter, off-centre, random rotation).
- Immune (green `#009E73` fill): **small central nucleus** (about 0.17 × 0.15 of the diameter).
- Cells are scattered, not on a grid; no two cells touch (≥ 1 mm gaps).
- Under the field, one line, 6.5 pt `#4D4D4D`: `Low proliferation`

### Right field — High proliferation

- Same rectangle, same size, same vertical centre, mirrored to the right.
- **Exactly 31 cells**, same diameter as the left field: **26 malignant + 5 immune.**
- Same cell morphology rules; same non-touching scatter.
- Under the field: `High proliferation`

### Signal bars (one under each field)

- Two identical bars, **66 × 3.2 mm**, sitting 10 mm below each field, centred on that field.
- Left bar: **75% filled** from the left, fill `#2166AC`; the remaining 25% is `#F2F2F2`.
- Right bar: **16% filled** from the left, fill `#2166AC`; the rest `#F2F2F2`.
- Both bars sit on an identical light track (`#F2F2F2`), no outline, square ends.
- To the left of each bar, one 6 pt label `#4D4D4D`: `Immune signal` (both sides, identical wording).

### Bottom note (single line, centred, 5 pt, `#7F7F7F`)

```
Schematic; not to scale. Association, not causation.
```

**LABEL LIST** (print exactly):

```
Low proliferation
High proliferation
Immune signal
Schematic; not to scale. Association, not causation.
```

**NUMBERS whitelist:** **none.** This figure must contain **no digits at all.**

---

## Field 2 — Drawing Requirements + NEGATIVE LIST

1. Both fields must be the same size and be countable: a viewer must be able to see that the left has more blue-free (green) cells and the right has more pink cells.
2. **Cell diameter identical across both fields** — the argument collapses if malignant cells are drawn larger.
3. Cell density differs (24 vs 31 in the same area) but individual cells must not shrink to fit; keep spacing instead.
4. The two bars must be the same length and the same height; only the filled fraction differs.
5. Alignment: the two field outlines share a top edge and a bottom edge.

### NEGATIVE LIST (KIMEO MUST obey)

- ❌ No digits anywhere, including inside bars, corners or decoration.
- ❌ No axes, tick marks, grid lines, or percentage labels on the bars.
- ❌ No arrows of any kind.
- ❌ No third cell colour; no stromal cells, no fibroblasts, no vessels, no bacteria.
- ❌ No cell membranes with receptors, no immune synapses, no cytokine dots.
- ❌ No difference in cell diameter between the two fields.
- ❌ No tissue background, no extracellular matrix texture, no nuclei speckle.
- ❌ No panel letters, no title, no caption inside the canvas.
- ❌ No gradient, glow, 3D, drop shadow, bevel.
- ❌ No Chinese characters or decorative strokes.

---

## Field 3 — Style Settings

- **Style:** flat vector, editorial, restrained. Cells read as schematic circles with one visible nucleus.
- **Background:** white.
- **Fills:** malignant `#CC79A7` with nucleus `#7B3E60`; immune `#009E73` with nucleus `#005741`; bar fill `#2166AC`; bar track and field fill `#F2F2F2`.
- **Text:** `#4D4D4D` for field labels and bar labels; `#7F7F7F` for the bottom note.
- **Line weight:** 0.5 pt field outline; no other strokes.

---

## Field 4 — Illustration Type

Two-panel comparative cell-field schematic with paired proportion bars. Not a flowchart, not a micrograph, not a data chart.

---

## Field 5 — Aspect Ratio

**KIMEO dropdown: `16:9`.** Content must stay inside a centred safe area; do not stretch the cells to fill the frame.

---

## Field 6 — Figure Legend (reference only — DO NOT render into the figure)

> Schematic comparison of a low-proliferation tumour (left) and a high-proliferation tumour (right), drawn at the same field size and with every cell at the same diameter. In the low-proliferation tumour immune cells outnumber malignant cells (18 of 24) and the signal bar is largely filled, indicating an immune-signature prognostic effect far from HR = 1; in the high-proliferation tumour malignant cells outnumber immune cells (26 of 31), the same field is occupied mainly by proliferating malignant cells, the signal bar is largely empty and the effect moves toward HR = 1. The panels are schematic and not to scale.

---

## POST-GENERATION SELF-CHECK

- [ ] Left field contains exactly 24 cells (18 green + 6 pink); right field exactly 31 (26 pink + 5 green).
- [ ] All cells across both fields have the same diameter.
- [ ] No two cells overlap or touch.
- [ ] Left bar is ~75% filled, right bar ~16% filled, both the same length.
- [ ] Zero digits on the canvas.
- [ ] Zero arrows.
- [ ] All four LABEL LIST strings present and exact.
- [ ] Bottom note sits inside the canvas, at least 4 mm from the edge.

---

# ACCEPTANCE & DELIVERY

1. Export `FigS1_dilution.svg` + `.png`. Name the files with a `_kimeo` suffix so they never overwrite the R version.
2. We check counts by connected-component counting, measure cell diameters, and OCR the four labels. Mismatch → one re-render, then stop.
3. **This file's output never replaces `figures/Supplementary_Figure_S1.*`.** The submitted version is the R build, which carries a hard `assert_diameter()` check that the dilution argument depends on.
