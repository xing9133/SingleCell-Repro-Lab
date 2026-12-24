# Stage 3.6 | 细胞比例与组成绘图库
一份主脚本：[Composition_gallery.R](Composition_gallery.R)。不重复质控、分群、注释，不需要表达矩阵；从已完成注释的 metadata 或计数表绘图。

## 本地运行
R 4.3，ggplot2 3.5.2、scales；Seurat 输入需在原本能读取 RDS 的环境运行。脚本不会自动升级包。修改顶部 input、input_mode、列名、reference、顺序、配色即可在 RStudio 按段运行。
- metadata：一行一细胞，列 sample（每个独立样本唯一）、condition、celltype。
- seurat：直接读已有 RDS 的 metadata；V4/V5 不读取表达层。实际 Windows/V4/V5 RDS 兼容尚未验收。
- counts：长表，一行一个 sample × celltype，另外有 count 非负整数；缺失组合补为零。sample 只能属于一个条件；配对样本用不同 sample ID，供体 ID 另存。不能把细胞、技术重复或随机拆分当独立生物学重复。

| ID | 视觉风格 | 解释 |
|---|---|---|
| C01 | 样本 100% 堆叠比例 | 每个样本一根柱，按条件分面 |
| C02 | 条件平均 100% 堆叠 | 样本等权平均，不是池化细胞 |
| C03 | 捕获细胞数量堆叠 | 展示测序细胞数和组成，不代表组织绝对丰度 |
| C04 | 分面箱线 + 样本点 | 每个点一个样本，分面 y 轴独立；均值短横线，默认 n≥5 才显示箱线（仅视觉规则，不是统计阈值） |
| C05 | 样本-细胞类型热图 | 共用真实比例色阶，不做 Z-score |
| C06 | 条件均值点阵 | 点面积代表平均比例 |
| C07 | 相对参考组双向差异条 | 百分比点差；不是倍数变化、p 值或显著性 |

输出每种独立 PDF/300 dpi PNG、样本比例、组均值、参考组差值及参数。仅为描述性绘图，组成数据各比例互相依赖，不能据此声称差异丰度显著、组织细胞总量变化或因果效应。正式差异丰度分析需按实验设计另做 scCODA、propeller 等，考虑配对和组成约束。

## 公开参考与方法来源
- [scCODA 0.1.9 数据导入和可视化教程](https://sccoda.readthedocs.io/en/latest/Data_import_and_visualization.html)：样本/条件堆叠、细胞类型箱线与样本点式参考。
- [speckle](https://bioconductor.org/packages/speckle/) 的 plotCellTypeProps 样本条形图与 propeller 样本比例分析思想。此处是独立 ggplot2 实现，不复制第三方源码，不执行 propeller。
- [Haber et al. 2017](https://doi.org/10.1038/nature24489) 的 scCODA 官方示例公开计数表：[固定版本数据路径](https://github.com/theislab/scCODA/blob/eb6da8b1d8d8427e7237ada546fe3462a2ae6b6d/sccoda/datasets/haber_counts.csv)（10 个样本、4 个条件、8 种细胞类型）。CI 在运行时下载；不提交数据副本。
- C03/C05/C06/C07 是同一组成表的独立通用统计图形，非作者 Figure 原图复刻。

验证：CI 测试真实计数表、按原计数展开的等效 metadata 格式、比例和均值一致性、七种输出。首轮 [GitHub Actions](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51506590658) 成功，7 张 PDF/PNG 均生成；下载图形进行视觉检查后修订低样本数组箱线、热图零起点以及对照差异分面等，复测见 [第二轮 Actions](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51506808062)。不同实验样本数、标签长度和目标期刊尺寸仍需人工确认，不称为投稿就绪。
