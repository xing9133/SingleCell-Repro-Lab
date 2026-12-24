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

H01 全局符合阈值互作数弦图（默认最多 20 个组合）；H02 指定 interaction ID 的原始均值弦图（默认首个符合条件的互作，可传第四个参数）。将 partner A 与 B 分区；边没有方向箭头，不把数据库列序当做配体到受体或生物学通路方向。明确方向的原生 V5 弦图见 Stage 3.13.4；复合物亚基表达的专门图形仍是后续任务。


## Stage 3.13.4 | 多组比较、CellSign 与原生方向

不重复运行通讯。多组输入必须有可比较的数据库、流程及 mean 数值尺度，用户明确确认后才传 `--same-scale`。manifest.csv 三列 group,means,evidence，路径相对于 manifest；两至四组，不将 缺失的记录补零。

```bash
python cpdb_multigroup.py --manifest manifest.csv --mode statistical --same-scale --out group_figures --label "Study groups"
python cpdb_cellsign.py --means means.tsv --cellsign CellSign_active_interactions.tsv --out sign_figures --label "Study condition"
Rscript cpdb_direction_chord.R means.tsv relevant_interactions.tsv direction_figures deg
```

- M01 同尺度分组分面气泡；M02 分组嵌套气泡；M03 资格状态热图；M04 两组 mean 对照散点；M05 重点细胞组合哑铃；M06 共同有记录的互作计数。P/relevance 在各自输入中定义；不进行组间统计检验，不把缺失记录当零，也不将单次推断中拆出的 Experiment 当作独立生物学重复。
- S01 CellSign 原生 0/1/unknown 热图；S02 mean 与 flag 轮廓点图；S03 每细胞组合 flagged/reported；S04 原生 classification 的 flagged/reported。0=有记录未标记，缺失=未知，1=预测性 TF 关联支持，不证明实际受体结合或 TF 活化。
- H03 只对 native directionality 为 Ligand-Receptor 的 qualifying links 绘制方向箭头，宽度为互作计数；H04 指定单个原生 interaction ID 的弦图，宽度为 mean；默认取出现于最多 qualifying cell pairs 的互作。可传第五个参数指定 ID，第六个为 statistical mode alpha。两图默认最多20条边；其他方向类别不画箭头，复合物完整保留，不擅自拆为亚基基因对。

真实结果：ktplots V5 CellSign 2440×94 means、9×85 CellSign（含元数据），四张独立图与72个值核查通过；公开肾免疫 Experiment 原始标签 RCC1 / TxK4，100个共用 cell-pairs，六张图、80个选中数值及共同记录的分母核查通过。两类图均下载逐图视觉检查，[首次真实 CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51618327408)，[10 张独立图](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51618327408/artifacts/17781109278)。原始 RCC1/TxK4 标签不推断其临床含义；不是不同运行或疾病组间的正式统计差异。

另一公开的 [CellPhoneDB Nature Protocols 作者 CaseExample1](https://github.com/ventolab/CellphoneDB/tree/dc8abd15b24e1d48c8862d54e8122603630a68ed/NatureProtocols2024_case_studies/CaseExample1_differentiation/results) 固定 commit dc8abd15b24e1d48c8862d54e8122603630a68ed，直接读取作者输出（means 2516×35、relevance 175×30、CellSign 12×30，均含元数据），没有重分发输入数据。作者案例 CellSign 本地 Python 实跑 4 图，96 个原始值通过独立核查，视觉预览完成。依据[官方 v5 文档](https://cellphonedb.readthedocs.io/en/stable/RESULTS-DOCUMENTATION.html)有明确 ligand–receptor 方向的条目才允许 A 到 B 绘制箭头，图示并不是实际信号流量。原始数据 accession 未在本轮核实；暂不声称复现论文原图。

视觉修订：多组 M02 标题与斜标签留白已修正，真实 [CI 复测成功](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51619056114)，[新版独立图](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51619056114/artifacts/17782100836) 已下载查看。原作者案例首次 [专项 CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51619049952) 的 CellSign 96 值和全部定向 source rows 核对通过、2 个 PDF/PNG 成功生成；H03 排序核验因 R/Python 对大小写混合名称的排序不同而失败。已修正为 radix 排序，并统一 H03/H04 细胞颜色，[最终复测成功](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51619455356)：96 个 CellSign 单元、148 个 native qualifying directional interaction–cell-pair entries（92 个原生 interaction IDs、15 个 cell-pairs）及两张 link table 均通过独立核对。方向弦图已下载逐图查看，H03/H04 使用同一细胞配色。 [作者案例六张独立 PDF/PNG](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51619455356/artifacts/17781542131)（保留7天）。本次真实定向弦图为 DEG mode；statistical mode 尚未实际验收，复合物亚基层面的基因特异弦图也未开发。
