# KIMEO 出图指令 · Graphical Abstract（机制场景）· V1

> **Date:** 2026-11-29 | **Version:** V1 | **Target:** npj Precision Oncology（Article）
> **Pattern lineage:** 6-field format per `【0814】KIMEO出图指令_7图完整版_英文V2_精简.md`; NEGATIVE LIST / SELF-CHECK conventions per `【1104】KIMEO重画指令_Fig6-7_英文.md`; global rules per `figures/briefs/00_GLOBAL_RULES.md` (12 items).
> **Status:** 投稿可选（npj 初投不强制 GA）。数据图仍由 R 管线出，本图只做叙事。

## 这张图要说什么（一句话）

**同样多的细胞，增殖高的肿瘤里免疫细胞被恶性细胞挤占，免疫转录信号因此变空，免疫签名的预后效应被拉向无效（HR → 1）。**

一句话落点必须在图上看得见，不靠读文字。

---

# GLOBAL RULES — paste at the start of the KIMEO session

1. **Output format.** White, fully opaque background. No border, no drop shadow, no vignette, no page texture. Deliver at the exact canvas size in Field 1 and the exact aspect ratio; never rescale, crop, letterbox or pad.
2. **Language — absolute ban on non-Latin characters.** Every character on the canvas must be English. No Chinese characters anywhere, including hidden layers, watermarks, corner marks, brush strokes and background decoration. No invented pseudo-characters or glyph-like marks.
3. **No furniture.** No figure title, no panel letters (a, b, c), no journal name, no citation numbers such as [1], no author names, no logo, no watermark, no caption block, no scale bar, no border frame.
4. **Locked palette.** Use only these fills: `#2166AC` (blue), `#E08214` (orange), `#0072B2` (dark blue), `#009E73` (green), `#CC79A7` (pink-purple), `#4D4D4D` (dark grey), `#BDBDBD` (light grey), `#F2F2F2` (pale grey), `#FFFFFF` (white). No other hue, no gradients, no jet/rainbow/neon.
5. **Typography.** Arial or Helvetica only. Minimum 5 pt at final print size; body labels 6–7 pt. Sentence case: only the first word and proper nouns capitalised. No italics, no bold, no all-caps, no outlined or shadowed text, no letter-spacing tricks, no vertical stacking of letters.
6. **Numbers.** Print only the numbers in the `NUMBERS` whitelist, exactly as written. Never invent a number, percentage, p value, sample size, axis tick or unit.
7. **Line work.** Uniform stroke 0.75–1.0 pt. Arrows are thin straight lines with one small solid triangular head, all identical in size.
8. **Geometry.** Cells are perfect circles. All circles within one field share a single diameter (±5%). No real anatomy, no organ cross-sections, no blood-vessel trees, no DNA double helix, no syringes, no microscopes, no test tubes.
9. **Composition.** One reading direction (left → right). At most two nesting levels. Align to a 4 mm grid. At least 4 mm clear space between blocks. Nothing overlaps, nothing sits on text, nothing touches the canvas edge.
10. **Scientific restraint.** Schematic, not a data plot. No axes, ticks, error bars, forest plots or any chart with values. No causal arrows between biological entities. Never use the words "causes", "drives", "leads to", "proves", "predicts response", "cures".
11. **Deliverables.** `GraphicalAbstract_mechanism.svg` + `.png` at 600 dpi equivalent.
12. **Rules outrank aesthetics.** If a rule conflicts with a prettier result, follow the rule. If a rule cannot be met, say so in the reply instead of silently deviating.

---

# FIGURE — Graphical Abstract (two-field mechanism panel)

## Field 1 — Scientific Content

**Canvas 183 × 120 mm, ratio 3:2. Four horizontal bands, top → bottom:**

### Band 1 (top, y 104–116 mm) — the dataset line

One row of three short statistics, evenly spaced, left-aligned as a group starting at x = 14 mm:

```
31 cancer types        8,924 tumors        7 signatures
```

- 7 pt, `#1A1A1A`, sentence case, no separators other than ≥12 mm of white space between the three items.
- No boxes, no rules, no icons beside them.

### Band 2 (y 44–100 mm) — the two fields, side by side

Two circular fields of **identical diameter (48 mm)**, side by side, same vertical centre (y = 72 mm):

- **Left field centre (52, 72)**; **right field centre (131, 72)**. Gap between them ≥ 30 mm.
- Each field is drawn as a thin circle outline only (0.5 pt, `#BDBDBD`), white inside — the outline marks "one equal field of view", it is not a cell.

**Inside each field: exactly 12 cells, all the same diameter (7 mm), non-overlapping, at least 1 mm apart.**

| Field | Immune cells (blue `#2166AC`) | Malignant cells (orange `#E08214`) | Arrangement |
|---|---|---|---|
| Left — low proliferation | **9** | **3** | the 3 orange cells sit together near the lower-right arc, the 9 blue cells fill the rest |
| Right — high proliferation | **3** | **9** | the 9 orange cells fill the field, the 3 blue cells are pushed to the upper-left arc |

- This is the whole argument: **same number of cells, majority inverted**. Do not change either count.
- Cells are flat filled circles, no outline, no nucleus, no shading, no 3D.

### Band 3 (y 26–40 mm) — labels under each field + the proliferation axis between them

Under the left field, centred at x = 52, three stacked lines:

```
Low proliferation
Immune signal intact
HR far from 1
```

Under the right field, centred at x = 131, three stacked lines:

```
High proliferation
Immune signal diluted
HR closer to 1
```

- Line 1: 6.5 pt, `#4D4D4D`. Line 2: 7 pt, `#1A1A1A`. Line 3: 7 pt, `#1A1A1A`.
- Between the two label blocks, centred at x = 91.5, y = 33: **one horizontal double-headed arrow, 24 mm long**, thin line with a small solid triangular head at each end, `#4D4D4D`, with the single word `Proliferation` centred above it at 6.5 pt.
- **This is the only arrow in the figure.** It marks the direction of the axis, not a causal link between cells.

### Band 4 (bottom, y 8–20 mm) — the conclusion strip

- Pale grey strip `#F2F2F2`, full width from x = 5 to x = 178 mm, height 12 mm, no border, no rounded corners.
- One centred line, 7 pt, `#1A1A1A`:
  `Immune signatures need proliferation adjustment`
- Nothing else inside the strip.

**LABEL LIST** (print exactly; no rephrasing, no abbreviations, no added words):

```
31 cancer types
8,924 tumors
7 signatures
Low proliferation
Immune signal intact
HR far from 1
Proliferation
High proliferation
Immune signal diluted
HR closer to 1
Immune signatures need proliferation adjustment
```

**NUMBERS whitelist** — nothing else may appear as a number:
`31` · `8,924` · `7` · `1`

---

## Field 2 — Drawing Requirements + NEGATIVE LIST

1. **Two fields must read as equal** — same diameter, same vertical centre, same cell diameter, same cell count. A viewer must be able to count 12 circles on each side.
2. The **only** difference between the two fields is the blue/orange ratio (9:3 vs 3:9).
3. Cells must not touch each other or the field outline; keep ≥ 1 mm clearance.
4. The two statistics blocks under the fields must be vertically aligned with each other and centred under their own field.
5. The bottom strip must be the last element, visually separated from the fields by ≥ 6 mm of white space.
6. Everything on a 4 mm grid; nothing inside the 5 mm outer margin.

### NEGATIVE LIST (KIMEO MUST obey)

- ❌ No figure title, no "Graphical Abstract", no manuscript title, no panel letters.
- ❌ No third cell colour. Only `#2166AC` and `#E08214` inside the fields.
- ❌ No cell nucleus, no membrane texture, no organelles, no receptors, no T-cell spikes, no antibodies.
- ❌ No blood vessel, no tissue section, no organ silhouette, no tumour mass illustration, no realistic histology.
- ❌ No causal arrows between the two fields; no arrow from a cell to the labels; no arrow into the bottom strip.
- ❌ No axis with ticks, no bar chart, no error bar, no p value, no percentage other than the whitelisted ones.
- ❌ No gradient, no glow, no 3D, no bevel, no drop shadow, no texture, no paper grain.
- ❌ No Chinese characters, no pseudo-characters, no decorative flourishes.
- ❌ No extra numbers (no year, no n, no p, no "1.0", no "×").
- ❌ No icons: no DNA, no magnifier, no microscope, no syringe, no shield, no lightbulb, no brain.

---

## Field 3 — Style Settings

- **Style:** flat vector schematic, editorial, calm. Not photorealistic, not 3D, not "AI art".
- **Background:** pure white `#FFFFFF`.
- **Fills:** immune `#2166AC`; malignant `#E08214`; field outline `#BDBDBD` (0.5 pt); strip `#F2F2F2`.
- **Text:** `#1A1A1A` for statements, `#4D4D4D` for the state names.
- **Line weight:** 0.5 pt for the field outline, 0.75 pt for the arrow, 1.0 pt nothing.
- **Whitespace:** generous. The figure must not feel crowded; the two fields should occupy roughly the middle third of the canvas height.

---

## Field 4 — Illustration Type

Flat two-panel comparative schematic (side-by-side fields, one shared axis label, one conclusion strip). **Not** a flowchart, **not** an infographic with icons, **not** a data chart.

---

## Field 5 — Aspect Ratio

**KIMEO dropdown: select `3:2`** (183 × 120 mm). Do not choose 16:9 or 9:16.

---

## Field 6 — Figure Legend (reference only — DO NOT render into the figure)

> Graphical abstract. Left, a tumour with low proliferation: immune cells (blue) outnumber malignant cells (orange) and the immune transcriptional signal is intact, so the signature's hazard ratio lies far from 1. Right, a tumour with high proliferation: the same number of cells, but malignant cells now dominate and the immune signal is diluted, so the hazard ratio moves toward 1. This dilution is the strongest candidate driver of the between-cancer heterogeneity quantified in this study.

---

## POST-GENERATION SELF-CHECK (verify before delivering)

- [ ] Canvas is exactly 3:2; nothing inside the 5 mm margin.
- [ ] Left field: 12 cells = 9 blue + 3 orange. Right field: 12 cells = 3 blue + 9 orange.
- [ ] Both fields are the same diameter and share one horizontal centre line.
- [ ] All 24 cells are the same diameter (±5%) and none overlap or touch.
- [ ] Exactly one arrow, horizontal, between the two label blocks; no other arrow anywhere.
- [ ] All eleven labels of the LABEL LIST are present, spelled exactly, correctly cased.
- [ ] No number outside `31 / 8,924 / 7 / 1`.
- [ ] Bottom strip text is on one line, 7 pt or larger, and does not touch the strip edges.

---

# ACCEPTANCE & DELIVERY

1. Export `GraphicalAbstract_mechanism.svg` and `GraphicalAbstract_mechanism.png` (≥ 4322 × 2834 px).
2. On receipt we run OCR against the LABEL LIST, colour-count against the locked palette, and a minimum-font-size measurement at 183 mm width. Any deviation → return for one re-render with a single-line correction, not a full re-brief.
3. If the second render still fails on cell counts or the arrow, we fall back to the R version (`figures/Fig_GA.pdf`) — the R version is already accepted.
