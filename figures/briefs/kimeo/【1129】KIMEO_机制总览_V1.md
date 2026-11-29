# KIMEO 出图指令 · 机制总览（四步流程）· V1

> **Date:** 2026-11-29 | **Version:** V1 | **Usage:** 会议 slides、投稿系统附图、期刊目次图 — **不进入正文图序**
> **Pattern lineage:** 6-field format per `【0814】…V2_精简.md`; NEGATIVE LIST / SELF-CHECK per `【1104】…Fig6-7_英文.md`; palette per `figures/briefs/00_GLOBAL_RULES.md`.
> **Status:** 跨场景复用件。与 GA 的分工：GA 是"两联对比"（同一时刻的两个肿瘤），本图是"四步因果链"（一件事的四个阶段）。

## 这张图要说什么（一句话）

**增殖升高 → 恶性细胞占满视野 → 免疫转录信号被稀释 → 免疫签名的效应被拉向无效，所以跨癌种比较前必须按增殖校正。**

---

# GLOBAL RULES — paste at the start of the KIMEO session

1. **Output format.** White, fully opaque background. No border, no shadow, no vignette, no texture. Exact canvas size and aspect ratio as Field 1.
2. **Language — absolute ban on non-Latin characters.** English only; no Chinese anywhere; no invented glyphs.
3. **No furniture.** No figure title, no panel letters, no journal name, no citation numbers, no author names, no logo, no watermark, no caption block, no scale bar, no border frame.
4. **Locked palette.** Only `#2166AC`, `#E08214`, `#0072B2`, `#009E73`, `#CC79A7`, `#4D4D4D`, `#BDBDBD`, `#F2F2F2`, `#FFFFFF`. No other hue, no gradients.
5. **Typography.** Arial/Helvetica. Minimum 5 pt at print size. Sentence case. No italics, no bold, no all-caps, no outline, no shadow.
6. **Numbers.** Print only the numbers in the `NUMBERS` whitelist, exactly as written.
7. **Line work.** 0.75–1.0 pt. Arrows allowed **only as step connectors between the four blocks** — thin straight lines with one small solid triangular head, all identical in size.
8. **Geometry.** Cells are perfect circles; all circles within one block share one diameter. No real anatomy, no vessels, no DNA.
9. **Composition.** Strictly left → right, four blocks on one horizontal band. 4 mm grid. Nothing overlaps; nothing touches the edge.
10. **Scientific restraint.** Schematic, not a data plot. **No axes, no ticks, no error bars.** No causal arrows between biological entities (cells, tissues). The four step connectors are process arrows between blocks, not entity-level causation.
11. **Deliverables.** `Mechanism_overview.svg` + `.png`.
12. **Rules outrank aesthetics.**

---

# FIGURE — Mechanism overview

## Field 1 — Scientific Content

**Canvas 16:9 (KIMEO dropdown `16:9`).** Four equal blocks in one row, each with a small graphic on top and two short lines of text beneath. Step connectors between adjacent blocks.

### Block 1 — The observation

- Graphic: **seven small equal squares (4 × 4 mm) in a horizontal row**, all filled `#4D4D4D`, 2 mm gaps.
- Text, centred, two lines:
  `Seven signatures`
  `31 cancer types`
- 6.5 pt line 1, 6 pt line 2. Both `#1A1A1A`.

### Block 2 — Proliferation differs

- Graphic: **three small square frames (16 × 16 mm) in a row**, each containing 4 circles of equal diameter (5 mm):
  - frame 1: 1 orange + 3 blue
  - frame 2: 2 orange + 2 blue
  - frame 3: 3 orange + 1 blue
- Below the frames, one 5.5 pt label centred on the group: `Proliferation`
- Text, centred, one line: `Malignant share rises`

### Block 3 — Signal is diluted

- Graphic: **three horizontal bars, stacked, each 26 × 3 mm**, aligned left; fill `#2166AC` decreasing:
  - bar 1: 80% filled
  - bar 2: 50% filled
  - bar 3: 20% filled
- Below, one 5.5 pt label centred: `Immune signal`
- Text, centred, one line: `Transcriptional signal compressed`

### Block 4 — Effect moves toward null

- Graphic: **one horizontal line, 30 mm, `#4D4D4D`, 0.75 pt**, with a small filled circle at the centre and the label `HR 1` above the circle (6 pt). A second, smaller hollow circle sits far to the left of centre, with the label `far` beneath it — moved right over two faint steps to `closer`.
  - Simpler acceptable form: three hollow circles at 25%, 50%, 75% of the line, with a single `HR 1` label above the 50% mark.
- Text, centred, two lines:
  `Effect weakened`
  `Adjust for proliferation`

### Step connectors

- Three short horizontal arrows (12 mm) between blocks 1–2, 2–3, 3–4, vertically centred, `#BDBDBD`, 0.75 pt, identical heads.
- **No other arrows.**

### Footer line (optional, 5.5 pt, `#7F7F7F`, bottom-left)

`Schematic; not to scale.`

**LABEL LIST** (print exactly):

```
Seven signatures
31 cancer types
Proliferation
Malignant share rises
Immune signal
Transcriptional signal compressed
HR 1
Effect weakened
Adjust for proliferation
Schematic; not to scale.
```

(The token `far` / `closer` in Block 4 may be dropped if the simplified three-circle form is used — then `HR 1` is the only label there.)

**NUMBERS whitelist:** `31` · `7` · `1` only.

---

## Field 2 — Drawing Requirements + NEGATIVE LIST

1. Four blocks must be equal in width and share one baseline; the row must be centred horizontally.
2. Block graphics must align on one horizontal axis (their vertical centres on the same line).
3. Fill fractions in Block 3 must decrease strictly left-to-right-to-right (80 → 50 → 20): visual, not labelled.
4. Block 2's three frames must be the same size and must contain 4 circles each with identical diameter.
5. Text under each block is centred on that block, never wider than the block.

### NEGATIVE LIST (KIMEO MUST obey)

- ❌ No chevrons or arrow ribbons (use plain thin arrows between blocks).
- ❌ No axes, ticks, numeric scale, or "0 / 1" labels along the HR line.
- ❌ No percentages printed anywhere (the bar fractions are visual only).
- ❌ No third cell colour; only `#2166AC` and `#E08214` inside frames.
- ❌ No icons: no DNA, no microscope, no syringe, no brain, no shield, no lightbulb.
- ❌ No organ or tissue illustration, no realistic cells, no membranes.
- ❌ No title, no caption, no legend box, no panel letters.
- ❌ No gradient, glow, 3D, drop shadow.
- ❌ No Chinese characters, no decorative strokes.
- ❌ No extra numbers beyond `31 / 7 / 1`.

---

## Field 3 — Style Settings

- **Style:** flat infographic, four-column rhythm, generous white space, quiet greys with two accent colours.
- **Background:** white.
- **Fills:** immune `#2166AC`, malignant `#E08214`, neutral marks `#4D4D4D`, connectors `#BDBDBD`, bar track `#F2F2F2`.
- **Text:** `#1A1A1A` for statements, `#7F7F7F` for the footer.
- **Line weight:** 0.75 pt throughout; nothing heavier.

---

## Field 4 — Illustration Type

Four-step horizontal process scheme (not a flowchart with decision nodes, not a timeline with dates).

---

## Field 5 — Aspect Ratio

**KIMEO dropdown: `16:9`.**

---

## Field 6 — Figure Legend (reference only — DO NOT render into the figure)

> A four-step schematic of the dilution account. Seven immune and proliferation signatures were quantified across 31 cancer types; as the malignant share of a tumour rises, the immune transcriptional signal is progressively compressed; consequently the prognostic effect of an immune signature weakens toward a null hazard ratio. The implication is that immune signatures need adjustment for proliferation before cross-cancer comparison.

---

## POST-GENERATION SELF-CHECK

- [ ] Four blocks, equal width, one baseline, one horizontal axis for their graphics.
- [ ] Block 1 has exactly seven squares.
- [ ] Block 2 has three frames × four circles each (1:3, 2:2, 3:1 orange:blue), all circles equal.
- [ ] Block 3 bars are 80% / 50% / 20% filled left to right, same length.
- [ ] Block 4 shows one `HR 1` label only; no numeric axis.
- [ ] Exactly three arrows, all between blocks, identical heads; no other arrow.
- [ ] No percentage sign anywhere.
- [ ] All LABEL LIST strings present and exact; no number outside `31 / 7 / 1`.

---

# ACCEPTANCE & DELIVERY

1. Export `Mechanism_overview.svg` + `.png` (≥ 3840 × 2160 px).
2. We OCR the labels, count squares/circles/bars, and measure fill fractions from the raster.
3. This figure is **not** part of the manuscript's figure sequence; it never enters `投稿材料包/`.
