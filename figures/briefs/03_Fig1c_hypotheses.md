# 图规格 03 · Fig 1c（两条候选解释的分叉图）

> **状态（2026-11-20 更新）**：本图**已由 R 代码绘制**（`scripts/figs/fig1.R` 的 `pC` 面板，
> 细胞图元来自 `00_cells.R`，与补充图 S1 同一套）。本文件从此是**验收规格**，不是出图指令。
>
> **改了什么**：原版是左右两栏、随机撒点的彩色小圆。现在改为**上下两条分支**的分叉结构，
> 细胞用矢量形状（膜 + 核），与 S1 视觉语言统一。原"不许画核"禁令作废。

---

## 一、画布

- Fig 1 整幅 183 × 178 mm；c 面板占 **87 × 120 mm**（row 2 右侧，左侧 92 mm 给 b 面板）。
- c 面板内部坐标 y 从 0（底）到 120（顶）。

## 二、结构（自上而下）

```
y=114  分支标题 1      Proliferation–dilution        （粗体 6 pt）
y=84–108  两个小视野   Low proliferation | High proliferation   （各 41 × 24 mm）
y=80.5    状态名       Low proliferation / High proliferation
y=76      结论句       Immune signal intact; HR far from 1
                       Immune signal diluted; HR closer to 1
y=67   分支标题 2      Tissue of origin
y=38–62   三个小视野   Endoderm | Mesoderm | Ectoderm        （各 26–28 × 24 mm）
y=33      行名         Endoderm / Mesoderm / Ectoderm
y=23      结论句       Distinct immune architecture; effect not transferable
y=4–15    底栏         Both tested as univariate moderators（灰底）
```

## 三、每个视野里画什么（关键：两条分支编码的东西不同）

**分支 1 编码"组成"**——细胞总数相同（4 个），多数派相反：

| 视野 | 细胞 |
|---|---|
| Low proliferation | 3 免疫 + 1 恶性 |
| High proliferation | 1 免疫 + 3 恶性 |

**分支 2 编码"构筑"**——组成**相同**（各 3 免疫 + 3 恶性），只变排布：

| 视野 | 排布 |
|---|---|
| Endoderm | 免疫细胞成团贴在上缘 |
| Mesoderm | 两种细胞交错分布 |
| Ectoderm | 免疫细胞挤在左上角，恶性占其余 |

这是刻意设计：第二支的论点是"构筑不同"，**不能**顺手编码成"某胚层免疫细胞更多"——
那是我没测过的数。改图时不得改变这一区分。

## 四、细胞尺寸

- 分支 1：直径 5.4 mm；分支 2：直径 4.4 mm。
- 同一视野内所有细胞外径相等（`assert_field()` 断言不重叠）。
- 形态规则同 S1：恶性=大偏心核 + 轻微起伏膜；免疫=小居中枢 + 近圆膜。

## 五、硬禁

- 无箭头、无因果动词（`causes / drives / leads to / results in`）。
- 无数字、无百分比、无 p 值、无坐标轴。
- 不得出现第三种细胞色；不得加成纤维细胞、血管、细菌等。
- 面板字母由装配层统一画，**不得写进任何文本串**（此前 `b`–`e` 被画两遍就是这条没守住）。

## 六、验收

- [ ] 分支标题与上方面板字母至少隔 4 mm
- [ ] 所有细胞落在自己的视野框内
- [ ] 分支 2 三格组成相同（3+3），只有排布不同
- [ ] `98_audit.py`：0 越界、0 重复绘制、0 重叠
- [ ] 最小字号 ≥ 5 pt
