# results/attr_sens — 归因稳健性补充分析

> 与 `results/specB/` 的分工：`specB/` 是正文主分析（不受本目录影响）；
> 本目录只放**补充材料用**的稳健性结果，**不进图管线**（故未登记 `scripts/figs/00_inputs.R`）。
> 删除本目录不会影响 `run_all.R`，但会缺失正文 Table S4 的数据源。

## 文件与生产者

| 文件 | 生产者 | 内容 |
|---|---|---|
| `r2_raw_audit.csv` / `.txt` | `scripts/run_attr_r2audit.R` | 28 个模型的 τ²_null、τ²_model、metafor 报告值、未截断 raw R² |
| `attr_loo_r2.csv` | `scripts/run_attr_loo.R` | 868 行（7 签名 × 4 moderator × 31 癌种）逐次剔除后的 raw R² |
| `attr_loo_summary.csv` / `attr_loo.txt` | `scripts/run_attr_loo.R` | 28 行汇总：full / min / q25 / median / q75 / max / argmin / argmax |
| `attr_multivar.csv` | `scripts/run_attr_multivar.R` | 联合模型（6 系数）的系数、SE、KH p、残差自由度 |
| `attr_importance.csv` | `scripts/run_attr_multivar.R` | 各 moderator 的单变量 R²、联合 ΔR²、bagging 均值与入选频率 |
| `attr_rank_compare.csv` / `attr_multivar.txt` | `scripts/run_attr_multivar.R` | 成对模型 R²、三方法 top1 一致性、Kendall τ |
| `verify/attr_importance_before.csv` | 重跑前快照（手动 `cp`，非脚本产出） | 验收用基线，见下节 |
| `verify/attr_rank_compare.csv` | 重跑前快照（手动 `cp`，非脚本产出） | 验收用基线，见下节 |

## 复现

```bash
cd "E:/1A-AI work/泛癌免疫异质性归因"
"E:/R/R-4.3.3/bin/Rscript.exe" scripts/run_attr_r2audit.R   # 秒级
"E:/R/R-4.3.3/bin/Rscript.exe" scripts/run_attr_loo.R       # 约 5 秒
"E:/R/R-4.3.3/bin/Rscript.exe" scripts/run_attr_multivar.R  # 约 6 分钟（bagging B=500）
```

三者均 `source("scripts/lib/attr_data.R")` 取数，该 helper 内置断言（31 癌种 / 217 行 / germ 14-10-7）。

## 重跑可复现性验收（2026-12-04）

背景：`run_attr_multivar.R` 增加 `n_drop` 计数后需重跑，必须确认脚本改动没有改变任何数值。

做法：重跑前 `cp` 两份输出到 `verify/` 作基线，重跑后逐单元格比对。RNG 已在脚本内固定，故应完全一致。

| 比对文件 | 范围 | 最大绝对偏差 | 不一致单元格 |
|---|---|---|---|
| `attr_importance.csv` | 28 行 × 4 数值列（`univ_R2`/`joint_dR2`/`bag_mean_dR2`/`bag_freq`） | `0.000e+00` | 0 |
| `attr_rank_compare.csv` | 7 行 × 12 列（含字符串列） | `0.000e+00` | 0 |

判定：**通过**。增列 (4 个 `bag_n_*`) 属纯附加，未触及任何既有数值。

`verify/` 下的快照**不是垃圾，请勿删**：它使上述验收可被第三方复算，而不是仅凭本文档的结论。
复算方法：跑一次 `run_attr_multivar.R`，与 `verify/` 同名文件比对即可。

## 已知口径与限制（写正文时必须带上）

1. **R² 定义**：(τ²_null − τ²_model)/τ²_null × 100，REML 估计。
   metafor 的 `R2` 字段对负值 floor 至 0；本目录 `raw_R2` 保留未截断值。
   28 个模型中 10 个 raw R² 为负（−2.26% ~ −18.58%）。

2. **`attr_loo_summary.csv` 的 LOO 范围已用 `metafor::influence()` 交叉校验**，
   循环内模型 τ² 与 `tau2.del` 逐位一致（max|Δ| = 0）。

3. **多方法一致性只有部分成立**，不能写成"高度一致"：
   - top1 与单变量一致：联合模型 5/7，bagging 4/7
   - `germ` 是 3 水平因子（2 df），其余 moderator 为 1 df → `joint_dR2` 里 germ 被结构性高估，不可跨 moderator 比大小
   - bagging 的丢弃全部源于 τ² 触零（`n_drop == n_drop_tau0`，见 `attr_importance.csv` 的 `bag_n_*` 列），故仅作参考
   - **结论口径**：排名对方法选择有敏感性，但"增殖主导 CD8/IFNg/Prolifer"这一条在三种方法下不变

4. **TAN 的极端 LOO 值**（TMB −642.6%、prolif −341.0%、germ −127.3%）源于其 null τ² 极小（0.014），比值不稳定；
   三个模型在主分析中本就不显著。

5. **bagging 部分为探索性分析，未用于正文任何结论。**
   `metaforest` 依赖编译型 `ranger`，本机 R-4.3.3 无 Rtools、CRAN 仅提供 4.5+ 的 Windows 二进制，装不上，故改用 base R bagging。
   其在 k=31 下不稳定：top1 与单变量一致仅 4/7；B=500 的重抽样丢弃**全部来自 τ² 触零**（CD8 4、CAF 5、TAN 26，其余 0；`n_ok + n_skip + n_drop = 500` 已由脚本断言）。
   因此它**仅作为"多变量方法在本数据下不可行"的旁证，不作为效应估计或结论依据**。
