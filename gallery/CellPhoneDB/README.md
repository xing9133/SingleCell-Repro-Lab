# Stage 3.13 | CellPhoneDB 绘图（首批 7 类）

不重复执行通讯推断，不要求读入完整单细胞矩阵。使用 statistical_analysis 的原生 means、pvalues 表（CSV/TSV），按 interaction ID 对齐。不是 CellChat communication probability；不是 DEG mode 的 relevant_interactions 文件。

## 参考与公开数据
- 官方 [CellPhoneDB v5 protocol](https://doi.org/10.1038/s41596-024-01137-1)；[官方输出定义](https://cellphonedb.readthedocs.io/en/stable/RESULTS-DOCUMENTATION.html)；[ktplots heatmap](https://zktuong.github.io/ktplots/reference/plot_cpdb_heatmap.html)；[ktplotspy tutorial](https://ktplotspy.readthedocs.io/en/stable/notebooks/tutorial.html)。
- 固定公开示例 [ktplotspy commit fa19d6016bcba7799d9aceaf8fb329aff1af6421](https://github.com/zktuong/ktplotspy/tree/fa19d6016bcba7799d9aceaf8fb329aff1af6421/data/out)，源文件 means.txt、pvalues.txt。源仓库 MIT 代码许可；示例为 Stewart et al. 2019 肾免疫图谱演示，原始 accession 未核实，数据不重新上传。直接下载公开文件用于验证，非自行从 counts 推断，也未核实生成示例的 CPDB 具体版本。
- 图形为对官方热图/气泡图范式的独立可读实现；排名、双列网络、覆盖数等为本项目基于原始输出开发的描述图。未将其称为原作者实际图或直接调用 ktplots。

## 独立运行
Python 3.10+；numpy、pandas、matplotlib。安装环境与本脚本分开。

```bash
python cellphonedb_gallery.py --means means.txt --pvalues pvalues.txt --out figures --label "Study and condition" --alpha 0.05
```

可加入 --celltypes "B cell" "CD4T cell" "NK cell"、--pair "B cell|CD4T cell"、--interactions 后接原始 ID、--top-pairs 8、--top-interactions 12。处理原生非日期/带日期文件名均可，传实际路径即可。默认按显著组合数选择显示条目；用于探索而不是选择显著结果来支持预设假说。

## 7 类独立图
- C01 细胞组合显著互作数热图；无对称合并。
- C02 气泡矩阵：颜色是原始 mean，大小是截断显示的 -log10(p)，红圈为显著且 mean>0。
- C03 显著互作均值热图，其余灰色。
- C04 细胞组合互作计数排序条形图。
- C05 Partner A / Partner B 双列网络；边宽与显著互作数相关，只绘最大15个非零组合；A/B 不一定是发送/接收方向。
- C06 重点组合 mean 与 permutation p 散点；p=0 或小于显示下限均截断，仅显示。
- C07 互作在所选细胞组合中的覆盖数棒棒糖图（不是 condition 差异）。

每张图单独保存 PDF/300 dpi PNG，附绘图源表、实际选择、阈值与输入 SHA256。默认 p<0.05 且 mean>0；CellPhoneDB 输出为置换检验 p 值，不能当作调整后 p 值或疾病差异检验；均值不等于通讯概率，预测不等于实验证实。保留原始复合物名称，绝不将 A/B 默认标为 ligand/receptor。NA 不作为证据。

## 测试记录
本地 Python 3.12.16、pandas 2.2.3、Matplotlib 3.10.8 实际运行 837 interactions × 144 cell-pairs（12 细胞类型），七张 PDF/PNG 输出并逐图预览。独立测试与输入表核查实际计数、重点组合的原始 mean/p 值一致；固定数据下载与真实结果 GitHub [CI 复验通过](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51612402033)；[7 张独立 PDF/PNG artifact](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51612402033/artifacts/17779255946)（保留7天）。暂未测试原生 CPDB v5 新列、DEG mode、interaction_scores、CellSign、不同日期版本或组间正式比较。后续为同一类型增加 5–7 种可选择风格，并以 v5 作者真实案例补充原生弦图（必须处理 deconvoluted 和明确方向）。


## Stage 3.13.2 | 同一气泡图家族的多种风格

参考 [ktplots 官方 V5 vignette](https://zktuong.github.io/ktplots/articles/vignette_v5.html) 和 [plot_cpdb](https://zktuong.github.io/ktplots/reference/plot_cpdb.html) 的元数据分面、均值/显著性及 score 编码范式；为表格输入提供独立实现，不是直接调用 ktplots。

```bash
python cpdb_dot_styles.py --means means.txt --evidence pvalues.txt --mode statistical --out dot_styles --label "Study and condition"
# V5 DEG mode: binary relevance is NOT a P value
python cpdb_dot_styles.py --means means.tsv --evidence relevant_interactions.tsv --mode deg --score interaction_scores.tsv --out v5_styles --label "Study and condition"
```

两种模式显式分开；原始 interaction ID 对齐。可用 --pairs、--ids 指定，默认按已有结果的资格计数排序，不重新检验。每个样式保存单独 PDF/PNG、source CSV 与 manifest。

| 样式 | 结构与用途 |
|---|---|
| D01 | 仅符合阈值的稀疏气泡矩阵；空白不等于零 |
| D02 | 均值面积、P 强度或二值 relevance 颜色，符合条件描边 |
| D03 | 同一互作在所选 pair 中的 min-max 均值缩放；常数行明确标记 |
| D04 | 按 Partner A 分面；共享颜色、面积编码 |
| D05 | 真实 A/B 与 B/A 顺序的均值比较点图；不等于信号的正逆方向，不等于组间差异 |
| D06 | V5 classification 分面，缺字段跳过、不从旧 annotation_strategy 猜测 |
| D07 | V5 interaction_scores 的 0–100 原生数值色标，面积 mean；缺文件跳过 |

统计模式可显示截断 -log10(P)；DEG mode 使用 relevance 0/1，不以其计算 P。D05 在没有非自身反向组合时跳过；D06/D07 只有对应真实字段才生成。面积有可见性基线，不表示绝对分子数。D03 不得进行跨互作原始均值比较。

测试：本地真实 kidney demo 五个风格全部输出并逐图预览，72 个选中 source 单元逐一核对；独立人工构造的二值/分类/score 模式 7 图的数值与图形输出通过（非真实 V5）。V5 真正来源为固定 [ktplots v5 vignette 数据](https://github.com/zktuong/ktplots/blob/9980daa6495769e6e685b16f15a89a82b7eaddd4/data/cpdb_output_v5.RData)，提取官方演示的 means/relevant_interactions/interaction_scores 数据表；不使用 dummy SCE 做生物学分析。原生 V5 首次 [真实 CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51615398330) 发现 means 2440×94、relevance 419×85，列范围不一致而拒绝；已增加 DEG 模式对有证据记录的 pair 子集支持（不补零），人工子集测试通过，真实 [修订复测](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51615802552) 的 V5 子任务成功：7 图、72 个选中单元原始均值/relevance/score 数值核查通过；9 个无证据的 pair 列保留在 manifest 中且不画；[实际 V5 图形 artifact](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51615802552/artifacts/17779513104) 已下载逐图检查，D06/D07 的真实分类/score 输出通过，仍未验证所有数据集以及 CellSign。相同首次 CI 的真实 statistical 5 图及原生 circlize 2 图子任务成功，且两张弦图本地下载后视觉检查完成。 [7 张真实独立图](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51615398330/artifacts/17780591180)。未测试 CellSign，也未声称是完整作者数据复现。

## Stage 3.13.3 | circlize 弦图

R 独立脚本直接调用 [circlize::chordDiagram](https://jokergoo.github.io/circlize/reference/chordDiagramFromDataFrame.html)；不是自己编写弦图算法。

```bash
Rscript cpdb_chord.R figures/pair_summary.csv dot_styles/dot_source.csv chord_figures
```

H01 全局符合阈值互作数弦图（默认最多 20 个组合）；H02 指定 interaction ID 的原始均值弦图（默认首个符合条件的互作，可传第四个参数）。将 partner A 与 B 分区；边没有方向箭头，不把数据库列序当做配体到受体或生物学通路方向。带明确定义方向和 deconvoluted subunit 表的基因级原生 V5 弦图仍是后续任务。
