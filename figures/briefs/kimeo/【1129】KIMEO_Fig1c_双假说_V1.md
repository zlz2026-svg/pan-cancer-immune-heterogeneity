# KIMEO 出图指令 · Fig. 1c（两条候选解释）· V1

> **Date:** 2026-11-29 | **Version:** V1 | **Target:** npj Precision Oncology — main Fig. 1, panel c
> **Pattern lineage:** 6-field format per `【0814】…V2_精简.md`; NEGATIVE LIST / SELF-CHECK per `【1104】…Fig6-7_英文.md`; structure inherited from `figures/briefs/03_Fig1c_hypotheses.md`.
> **Status: 参考版 / non-submission.** 投稿版仍在 Fig. 1 的 R 装配里（`fig1.R` 的 `pC` 面板）。本图用于会议 slides 与投稿系统附图；若你要替换进 Fig. 1，需整张重排（位图混入会破坏矢量与字号断言）。

## 这张图要说什么（一句话）

**同一个现象（免疫签名预后方向不一致）有两条候选解释：信号被增殖稀释，或免疫构筑随组织来源而不同。**

---

# GLOBAL RULES — paste at the start of the KIMEO session

1. **Output format.** White, fully opaque background. No border, no drop shadow, no vignette, no texture. Exact canvas size and aspect ratio as Field 1.
2. **Language — absolute ban on non-Latin characters.** English only, no Chinese anywhere, no invented glyphs.
3. **No furniture.** No figure title, no panel letters, no journal name, no citation numbers, no author names, no logo, no watermark, no caption block, no scale bar, no border frame.
4. **Locked palette.** Only `#2166AC`, `#E08214`, `#0072B2`, `#009E73`, `#CC79A7`, `#4D4D4D`, `#BDBDBD`, `#F2F2F2`, `#FFFFFF`. No other hue, no gradients.
5. **Typography.** Arial/Helvetica. Minimum 5 pt at print size. Sentence case. No italics, no bold, no all-caps, no outline, no shadow.
6. **Numbers.** **This figure contains no digits at all.** Never print a number, percentage, p value or sample size.
7. **Line work.** 0.75–1.0 pt. **No arrows anywhere.**
8. **Geometry.** Cells are perfect circles; all circles within one field share one diameter. No real anatomy, no vessels, no DNA.
9. **Composition.** Top → bottom, two clearly separated branches. 4 mm grid. Nothing overlaps; nothing touches the edge.
10. **Scientific restraint.** Schematic, not data. No axes, no charts. No causal arrows. Never use "causes", "drives", "leads to", "proves".
11. **Deliverables.** `Fig1C_hypotheses.svg` + `.png`.
12. **Rules outrank aesthetics.**

---

# FIGURE — Fig. 1c

## Field 1 — Scientific Content

**Canvas 87 × 120 mm, ratio ≈ 3:4 (use KIMEO `3:4`).** Two branches stacked vertically, separated by a 6 mm band of white space.

### Branch 1 (top, upper half) — Proliferation–dilution

- Branch heading at the very top, 6 pt, `#4D4D4D`, left-aligned at the left edge of the drawing area:
  `Proliferation–dilution`
- Below the heading, **two small fields side by side**, each 38 × 24 mm, same size, same top edge:
  - **Left field — 4 cells: 3 immune (blue `#2166AC`) + 1 malignant (orange `#E08214`).**
  - **Right field — 4 cells: 1 immune (blue) + 3 malignant (orange).**
- All 8 cells are the same diameter (5.4 mm), no overlap, ≥ 1 mm apart. Flat circles, no nucleus, no membrane texture.
- Under the left field, two lines, centred, 5.5 pt:
  `Low proliferation`
  `Immune signal intact; HR far from 1`
- Under the right field, two lines, centred, 5.5 pt:
  `High proliferation`
  `Immune signal diluted; HR closer to 1`

### Branch 2 (bottom, lower half) — Tissue of origin

- Branch heading, 6 pt, `#4D4D4D`: `Tissue of origin`
- Below it, **three small fields side by side**, each 26 × 24 mm, same size, same top edge.
- **Each field contains exactly 6 cells: 3 immune (blue) + 3 malignant (orange).** Composition is identical across all three; **only the arrangement changes**:

| Field | Arrangement of the 3 blue cells |
|---|---|
| Left — Endoderm | the blue cells cluster together along the top edge |
| Middle — Mesoderm | the blue cells are interleaved among the orange cells |
| Right — Ectoderm | the blue cells are pressed into the top-left corner, orange occupies the rest |

- Cell diameter in this branch: 4.4 mm, identical within and across the three fields.
- Under each field, one line, 5.5 pt, centred: `Endoderm` / `Mesoderm` / `Ectoderm`
- Below the three names, one shared line, 5.5 pt, `#4D4D4D`, centred on the whole branch:
  `Distinct immune architecture; effect not transferable`

### Bottom strip (y 4–15 mm of the panel)

- Pale grey `#F2F2F2` strip, full width, 11 mm high, no border.
- One centred line, 6 pt: `Both tested as univariate moderators`

**LABEL LIST** (print exactly):

```
Proliferation–dilution
Low proliferation
Immune signal intact; HR far from 1
High proliferation
Immune signal diluted; HR closer to 1
Tissue of origin
Endoderm
Mesoderm
Ectoderm
Distinct immune architecture; effect not transferable
Both tested as univariate moderators
```

**NUMBERS whitelist: none** — with one exception, the literal token `1` inside `HR far from 1` and `HR closer to 1`. **No other digit may appear.**

---

## Field 2 — Drawing Requirements + NEGATIVE LIST

1. The two branches must be visually parallel: same left margin, same field heights, same heading style.
2. **Branch 1 encodes composition** — cell count is constant (4) and the majority flips. That is the whole point; do not vary the count.
3. **Branch 2 encodes architecture** — cell composition is constant (3 + 3) and only the arrangement changes. **Do not make one germ layer have more blue cells than another**; we never measured that, and it would be a fabricated claim.
4. The three fields in branch 2 must be the same size; the blue clusters must be clearly different in shape (edge-cluster / interleaved / corner).
5. Nothing may cross the 6 mm separation band between branches.

### NEGATIVE LIST (KIMEO MUST obey)

- ❌ No arrows, brackets with arrowheads, or flow lines between branches.
- ❌ No digits other than the `1` in "HR far from 1" / "HR closer to 1".
- ❌ No fourth cell type, no stroma, no vessels, no neurons, no bacteria.
- ❌ No organ silhouettes, no embryo drawings, no germ-layer colour coding (do not colour the three fields differently — all cells keep the same blue/orange semantics).
- ❌ No different cell diameter between the two branches' fields within a branch.
- ❌ No panel letter "c" anywhere (the assembly draws it).
- ❌ No title, no caption, no legend box.
- ❌ No gradient, glow, 3D, shadow.
- ❌ No Chinese characters.
- ❌ No causal verbs.

---

## Field 3 — Style Settings

- **Style:** flat vector schematic, two-tier comparison, editorial and quiet.
- **Background:** white.
- **Fills:** immune `#2166AC`, malignant `#E08214`, strip `#F2F2F2`.
- **Text:** headings `#4D4D4D`; body labels `#1A1A1A`.
- **Line weight:** 0.75 pt for any field outline (optional; prefer none), nothing heavier.
- **Spacing:** branch headings must clear their fields by ≥ 4 mm.

---

## Field 4 — Illustration Type

Two-branch comparative schematic (composition vs architecture). Not a flowchart, not a data chart.

---

## Field 5 — Aspect Ratio

**KIMEO dropdown: `3:4`.**

---

## Field 6 — Figure Legend (reference only — DO NOT render into the figure)

> **c**, The two candidate explanations entered as univariate moderators. Top, dilution of the immune compartment by proliferating malignant cells: at a constant number of cells, the majority switches from immune to malignant, and the immune signal moves toward a null effect. Bottom, tissue of origin: cell composition is held constant while the spatial arrangement of immune cells differs across germ layers, so a signature's meaning would not transfer between histologies.

---

## POST-GENERATION SELF-CHECK

- [ ] Branch 1: left 3 blue + 1 orange; right 1 blue + 3 orange; all 8 cells same diameter.
- [ ] Branch 2: three fields, each exactly 3 blue + 3 orange; arrangements visibly different (edge / interleaved / corner).
- [ ] Branch 2 does **not** encode different immune abundance per germ layer.
- [ ] No arrow anywhere.
- [ ] No digit except the two literal "1" tokens.
- [ ] All eleven LABEL LIST strings present, exact, correctly cased (note the en dash in "Proliferation–dilution").
- [ ] Both branch headings at least 4 mm above their fields.
- [ ] Nothing crosses the inter-branch gap.

---

# ACCEPTANCE & DELIVERY

1. Export `Fig1C_hypotheses.svg` + `.png`, with `_kimeo` in the filename.
2. We check the 3+1 / 1+3 and the three 3+3 counts by connected components, and OCR all labels.
3. Output stays outside the submission package; `figures/Fig1_design.pdf` remains the submitted Fig. 1.
