# KIMEO 出图指令 01 · 图形摘要（Graphical Abstract）

> **这张图干什么**：三条叙事一屏讲完——31 个癌种的数据面 → 效应方向既一致又翻转 → 异质性归因到增殖与非肿瘤成分，并在独立队列复现。
> **怎么用**：先粘 `00_GLOBAL_RULES.md` 的 12 条，再粘下面 6 个字段。若 KIMEO 一次出图不达标，第二次只说"改哪一处"，不要重述全部。
> **不许改**：三栏结构、四个色值、数字白名单、底栏那句结论。
> **备注**：Nature Portfolio 部分期刊不要求 GA，此图先备好，投稿系统确认后再决定是否上传。

> **v3（2026-12-06）——本文件的坐标与构件已部分失效，以 `scripts/figs/figGA.R` 为准。**
> 当前实现在三处偏离下文：①中栏由"双色条 + 两端箭头"改为**发散轴**（同一根轴左蓝右橙，两端加"protective / risk"文字），因为双色条会被读成进度条而不是方向反转；②右栏五张填充卡片改为**五条带细线的指标行**（标签 5.5 pt、数值 7 pt、行高 15.2 mm），原卡片字号不等导致右栏视觉权重约为另两栏的三倍；③版面上移并撑满：三栏共占 y 34–110 mm，方块阵放大到 6.6 mm 边长（整块 56.1 mm 见方），底栏改为 8–20 mm 浅色带。数字白名单与底栏那句话未改。

---

## Field 1 — CANVAS

- Size: **183 × 120 mm**; aspect ratio **3:2**. Pixel target **2161 × 1417 px** (300 dpi); deliver PNG at **4322 × 2834 px** (600 dpi equivalent) plus SVG.
- White background, no border, no shadow, no vignette.
- Outer margin 5 mm on all four sides; nothing may enter the margin.

## Field 2 — LAYOUT

Three columns plus a bottom band. Reading direction: left → right, then the bottom band.

```
[ 6..58 mm  COLUMN 1 ]  gap 5 mm  [ 63..127 mm COLUMN 2 ]  gap 5 mm  [ 132..177 mm COLUMN 3 ]
                                  (full-height, y 8..96 mm)
------------------------------------------------------------------------------- bottom band y 100..114 mm
```

> Coordinates above are **top-down** (canvas top = y 0). The R implementation
> (`scripts/figs/figGA.R`) uses bottom-up, i.e. y' = 120 − y, so the body area
> becomes y' 24–112 mm and the bottom band y' 6–20 mm. All three columns are
> centred on one optical line at y' = 68 mm. The germ-layer colours in Column 1
> are decorative weight for the 31-square block, not a category encoding, so the
> `99_qa.py` rule "germ-layer names must appear as text" is deliberately not
> applied to this figure (it is set to `uses_germ_colour = False` in REGISTRY).

**COLUMN 1 — "Data"**
- A block of **31 small equal squares** (2.5 × 2.5 mm, 1.2 mm gap), arranged in 6 rows × 6 columns with 5 squares omitted at the end (total exactly 31). Squares are filled with the three germ-layer colours (see Field 4); the split is 14 / 10 / 7 squares, grouped in three runs so the colour blocks read left-to-right.
- Under the grid, centred, three stacked text lines: `31 cancer types`, `8,924 tumors`, `7 signatures`.

**COLUMN 2 — "Heterogeneity"**
- One horizontal bar, 60 mm long × 5 mm high, centred on the y' = 68 mm optical line shared by all three columns (the brief's original "y = 40 mm top-down" puts the bar 12 mm above the other two columns, which left the lower half of the canvas empty), with a **two-step colour transition**: left half `#2166AC`, right half `#E08214`. No gradient, two flat blocks only.
- At the left end of the bar, one small solid arrowhead pointing left; at the right end, one small solid arrowhead pointing right. These are the only arrows in the figure and they are direction indicators, not causal links.
- Above the bar: `I² = 51–86%`. Below the bar: `Direction reversal`.

**COLUMN 3 — "Attribution"**
- Five equal result cards stacked vertically (each 45 × 13 mm, 2 mm gap, fill `#F2F2F2`, no border, 1.5 mm rounded corners). Each card holds two lines: a name line and a value line.
  1. `Proliferation` / `27.6–37.5%`
  2. `Stromal–immune content` / `36.5%`
  3. `Germ layer` / `glioma-specific`
  4. `Tumor mutational burden` / `4.2% maximum`
  5. `GLASS validation` / `7/7 consistent`
- No bars, no proportional lengths inside the cards: the numbers are text, not geometry.

**BOTTOM BAND (y 100–114 mm, full width)**
- One pale grey strip (`#F2F2F2`), 114 × 14 mm, no border.
- Centred single line: `Immune signatures need proliferation adjustment`.

## Field 3 — LOCKED CONTENT

**LABEL LIST** (print exactly; no rephrasing, no abbreviations, no added words):
```
31 cancer types
8,924 tumors
7 signatures
I² = 51–86%
Direction reversal
Proliferation
27.6–37.5%
Stromal–immune content
36.5%
Germ layer
glioma-specific
Tumor mutational burden
4.2% maximum
GLASS validation
7/7 consistent
Immune signatures need proliferation adjustment
```

**NUMBERS** (whitelist — nothing else may appear as a number):
`31` · `8,924` · `7` · `51` · `86` · `27.6` · `37.5` · `36.5` · `4.2` · `7/7`

## Field 4 — VISUAL LANGUAGE

- Squares (Column 1) are flat, no outline. Germ-layer colours — endoderm `#0072B2`, mesoderm `#009E73`, ectoderm `#CC79A7` — in three contiguous runs of 14, 10 and 7 squares.
- Column 2 bar: two flat halves only, `#2166AC` then `#E08214`, meeting at the midpoint with a 1 mm white gap (no blend).
- Cards: `#F2F2F2` fill, `#4D4D4D` text, no icons inside.
- Bottom band: `#F2F2F2` fill, `#1A1A1A` text.
- Line weight 0.75 pt for any divider; 1.0 pt for the bar outline (outline optional — prefer no outline).

## Field 5 — TYPOGRAPHY

- Arial/Helvetica. Column 1 stats: 7 pt, `#1A1A1A`. Column 2: 7 pt above, 6 pt below. Card name line: 6.5 pt `#4D4D4D`; card value line: 7 pt `#1A1A1A`. Bottom band: 7 pt `#1A1A1A`.
- Sentence case everywhere: `31 cancer types`, not `31 Cancer Types`. Only exception: the acronym `GLASS` and the symbol `I²`.
- No bold, no italics, no all-caps.
- Minimum 5 pt anywhere on the canvas.

## Field 6 — NEGATIVE LIST + SELF-CHECK

**NEGATIVE LIST (hard bans)**
- ❌ No Chinese characters, no pseudo-Chinese strokes, no decorative calligraphy.
- ❌ No figure title, no panel letters, no citation numbers, no logo, no watermark, no border.
- ❌ No gradient inside the Column 2 bar (two flat halves only), no rainbow/jet colours, no glow, no 3D, no bevel, no drop shadow.
- ❌ No icons: no brain, no organ, no DNA, no magnifier, no microscope, no syringe, no shield, no lightbulb.
- ❌ No arrows between the three columns (only the two arrowheads at the bar ends).
- ❌ No bar chart, no axis, no tick marks, no error bar, no proportional bars inside the cards.
- ❌ No numbers outside the whitelist (do not add a year, a p value, an n, a percentage, a version).
- ❌ No words `causes`, `drives`, `leads to`, `proves`, `predicts response`, `cures`, `validated in patients`.

**SELF-CHECK (verify before delivering)**
- [ ] Canvas 183 × 120 mm, ratio 3:2, white background, nothing in the 5 mm margin.
- [ ] Column 1 grid counts exactly 31 squares, coloured 14 / 10 / 7 in three runs.
- [ ] Column 2 bar has exactly two flat halves meeting at the midpoint; `I² = 51–86%` above, `Direction reversal` below.
- [ ] Column 3 has exactly 5 cards with the exact 5 name/value pairs, no bars inside.
- [ ] Bottom band text is verbatim and fits on one line without shrinking below 7 pt.
- [ ] Every printed character is English; OCR of the whole canvas returns only the LABEL LIST.
- [ ] Colour count ≤ 6 distinct fills; greyscale render still separates the two bar halves.
- [ ] No banned word, no icon, no extra number anywhere.
