# KIMEO 出图指令 · 总则（每张图开会话时先粘这一段）

> **用途**：本文件是全局规则，投喂任何一张图之前，先原样粘贴 `GLOBAL RULES` 全部 12 条，再粘贴该图的 6 字段正文。
> **配套**：`01_GraphicalAbstract.md`（图形摘要）、`02_FigS1_dilution.md`（稀释机制）、`03_Fig1c_hypotheses.md`（两竞争假说，备选）。
> **目标期刊**：npj Precision Oncology，双栏 183 mm，白底，Arial，最小 5pt，色盲安全。
> **出图后必须跑**：该图文末的 8 项自检；我方再用 OCR + 取色复核，不通过退回重出，最多 2 轮。

---

# GLOBAL RULES — paste at the start of every KIMEO session

1. **Output format.** White, fully opaque background. No border, no drop shadow, no vignette, no page texture. Deliver at the exact canvas size given in Field 1 and the exact aspect ratio; never rescale, crop, letterbox or pad.
2. **Language — absolute ban on non-Latin characters.** Every character on the canvas must be English. No Chinese characters anywhere, including hidden layers, watermarks, corner marks, brush strokes and background decoration. No invented pseudo-characters or glyph-like marks.
3. **No furniture.** No figure title, no panel letters (a, b, c), no journal name, no citation numbers such as [1] or [12], no author names, no logo, no watermark, no caption block, no scale bar, no border frame.
4. **Locked palette.** Use only these fills: `#2166AC` (blue), `#E08214` (orange), `#0072B2` (dark blue), `#009E73` (green), `#CC79A7` (pink-purple), `#4D4D4D` (dark grey), `#BDBDBD` (light grey), `#F2F2F2` (pale grey), `#FFFFFF` (white). Do not introduce any other hue, do not use gradients (except the single two-step transition explicitly allowed in a brief), do not use jet / rainbow / neon palettes.
5. **Typography.** Arial or Helvetica only. Minimum 5 pt at final print size; body labels 6–7 pt. Sentence case: only the first word and proper nouns capitalised. No italics, no bold, no all-caps words, no outlined or shadowed text, no letter-spacing tricks, no vertical stacking of letters.
6. **Numbers.** Print only the numbers listed in the brief's `NUMBERS` whitelist, exactly as written. Never invent a number, percentage, p value, sample size, axis tick or unit.
7. **Line work.** Uniform stroke weight 0.75–1.0 pt. Arrows (where allowed) are thin straight lines with a single small solid triangular head, all identical in size. Square corners or 1.5 mm rounded corners only. No calligraphic strokes, no rough hand-drawn edges, no tapering.
8. **Geometry.** Cells are perfect circles. Circles within one panel share a single diameter (±5%). At most three distinct shapes per figure. No real anatomy, no organ cross-sections, no blood-vessel trees, no DNA double helix, no syringes, no microscopes, no test tubes.
9. **Composition.** One reading direction only (left to right, or top to bottom). At most two nesting levels. Align elements to a 4 mm grid. Keep at least 4 mm clear space between blocks. Nothing may overlap, nothing may sit on top of text, no element may touch the canvas edge.
10. **Scientific restraint.** These are schematics, not data plots. Do not draw axes, tick marks, error bars, forest plots or any chart with values. Do not draw causal arrows between biological entities: show co-occurrence, parallel panels or brackets instead. Never use the words "causes", "drives", "leads to", "proves", "predicts response" or "cures".
11. **Deliverables and naming.** `GraphicalAbstract.svg` + `GraphicalAbstract.png`; `FigS1_dilution.svg` + `.png`; `Fig1C_hypotheses.svg` + `.png`. PNG must be at least 600 dpi equivalent (2× the stated pixel size). No re-compression, no upscaling of a small render.
12. **Rules outrank aesthetics.** If a rule conflicts with a prettier result, follow the rule. If a rule cannot be met, say so in the reply instead of silently deviating.

---

# 我方接收后的核验清单（每张图都跑一遍）

- [ ] 画布尺寸与比例精确（误差 ≤1%）
- [ ] OCR 逐字比对 `LABEL LIST`：字符、标点、大小写、连字符全对，无多余文字
- [ ] 数字只出现在 `NUMBERS` 白名单内，无编造
- [ ] 取色：色值数量 ≤ 白名单色数，无渐变、无杂色
- [ ] 最小字号 ≥5 pt（按 183 mm 实际宽度换算后量）
- [ ] 白底、无边框、无阴影、无 watermark、无中文字符
- [ ] 灰度化后仍可区分主次（色盲安全）
- [ ] 与 Fig1b/Fig2/Fig3 同一套配色语义（蓝=保护/低值，橙=风险/高值）
