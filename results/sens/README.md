# results/sens/ — 这不是缓存

**本目录是 Fig. S2 面板 a 与面板 b 的唯一数据源，不是旧版结果。**

| 文件 | 谁用 | 谁生成 |
|---|---|---|
| `m2_prolif_alt.txt` | `scripts/figs/figS2.R` 面板 a（主增殖度量 vs 替代基因集） | `scripts/run_sens_m2.R` |
| `s2_age_sex.txt` | `scripts/figs/figS2.R` 面板 b（age+sex vs age+sex+stage） | `scripts/run_sens_s2.R` |
| `prolif_alt.csv` | 替代增殖度量的逐癌种打分 | `scripts/run_sens_m2.R` |
| `s4_germ_sensitivity.txt` | **Table S5**（胚层定义敏感性）+ 正文敏感性段的 germ 数字 | `scripts/run_sens_s4.R` |
| `covariate_combo.csv` | 协变量组合 |
| `m2_gene_selection_log.txt` | 321 基因如何筛出来的过程记录 |
| `changelog.md` | 目录变更记录 |

## 2026-11-28 的事故

目录整理时本目录被当成"旧版结果"整体删除。后果不是少一张图，而是 `run_all.R` 在第三步直接崩：

```
Error in file(con, "r") : cannot open the connection
cannot open file 'results/sens/m2_prolif_alt.txt': No such file or directory
Execution halted
```

当时判断"图是旧的、数据也旧"，但图（FigS2）是当前版，数据是这个当前版图的输入。**图旧 ≠ 数据旧，要看引用方向。**

2026-11-29 从 `34f84e4^` 恢复，并在 `scripts/figs/00_inputs.R` 建立输入清单，之后任何依赖缺失都会在管线启动时被点名。

## 如果又被删了怎么找回

```bash
# 1. 找删除它的 commit
git log --diff-filter=D --oneline --name-only -- results/sens/

# 2. 从删除前的那一版恢复
git checkout <commit>^ -- results/sens/

# 3. 或者重跑生成脚本（需要 TCGA 表达矩阵，约 30 分钟）
Rscript scripts/run_sens_m2.R
Rscript scripts/run_sens_s2.R
Rscript scripts/run_sens_s4.R
```

## 规则

- 删除任何 `results/` 子目录前，先跑 `Rscript -e "source('scripts/figs/00_inputs.R'); check_inputs()"`，或在 `results/data_manifest.csv` 里查 `used_by` 列。
- 新增图输入时，同步登记到 `scripts/figs/00_inputs.R` 的 `FIGURE_INPUTS` 表。
