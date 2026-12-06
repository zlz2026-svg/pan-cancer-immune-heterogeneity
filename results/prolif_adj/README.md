# 增殖校正分析（results/prolif_adj/）

> 目的：回答审稿人必问的一句——"校正掉肿瘤自身的增殖后，免疫签名还剩多少预后价值？"
> 生产者：`scripts/run_sens_prolifadj.R`（单生产者，重跑覆盖本目录）
> 建立：2026-12-06

## 口径

| 项 | 定义 |
|---|---|
| 签名分 | 与主分析完全一致：泛癌 z → 癌种内 z（B2） |
| 增殖协变量（主） | Prolifer 8 基因（MKI67/PCNA/TOP2A/BIRC5/CCNB1/MCM2/AURKA/CDK1）的**样本级**癌种内 z |
| 增殖协变量（替代） | Hallmark E2F+G2M 剔除 Prolifer 8 基因，321 基因中 318 个映射到表达矩阵，样本级均值再癌种内 z |
| 模型 | `Surv ~ score + covariate + age [+ gender] [+ stage_grp]`，协变量构造与 `run_specB.R` 逐字一致 |
| 合并 | 逐癌种 log HR 用 `rma(REML)` 合并 |
| 层级 | **样本级**协变量（区别于 meta 回归里用的癌种级均值 moderator） |

## 文件

| 文件 | 内容 |
|---|---|
| `per_cancer_prolifadj.csv` | 31×7 = 217 行，每行三个模型的 score 系数（b0 未校正 / b1 主校正 / b2 替代校正） |
| `pooled_prolifadj.csv` | 七签名 pooled HR 对照（未校正 / 主校正 / 替代校正）+ 保留比例 |
| `collinearity_prolifadj.csv` | 癌种内 r(signature, proliferation)，共线性诊断 |
| `verification_prolifadj.txt` | 与原 B2 的逐位核对 + pooled 对照表 |

## 验收（重跑可复现）

`verification_prolifadj.txt` 记录：

- 未校正模型 vs `results/specB/per_cancer_three.csv`（B2）：`max|Δβ| = 4.9e-15`、`max|Δse| = 0`
- 未校正 pooled HR vs `results/specB/pooled_comparison.csv`：`max|ΔHR| = 3.6e-15`

即：**同一脚本既复现主分析，又在主分析上只加一个协变量**，差异不来自取数或打分。

## 已知限制（写正文/答辩时必须一致）

1. **Prolifer 行不可估计**：协变量与签名是同一个分数，完全共线。表中置 `not estimable`，不得补值。
2. **保留比例在 HR≈1 时无定义**：CD8（未校正 0.96）与 IFN-γ（1.02）的分母接近零，比值会爆炸（曾算出 +207% / −239%），表内改标 `—‡`，并给出 ΔlogHR（CD8 −0.041、IFN-γ −0.074）。
3. **增殖是"测量学混杂"不是"生物学中介"**：正文按前者解释（bulk 组成性稀释）。若审稿人主张它是通路上的中介，则校正会移除真实效应而非假象——Discussion 已写明这一边界。
4. **不能当"校正后的效应量"用于临床**：仍是观察性估计。
5. **共线性**：免疫签名与增殖的癌种内 |r| ≤ 0.53（中位 ≤0.20），故校正结果不是共线性驱动。

## 复跑

```bash
cd <项目根>
Rscript scripts/run_sens_prolifadj.R     # 约 4 分钟（读 740 MB 矩阵为主）
```
