# Stage 3 | 单细胞成熟绘图风格库

项目转向“先有可核查来源，再做可运行脚本，再看图选用”。已有分析对象直接出图，不把每一项分析重新运行，也不把自动生成的原创图形冒充论文作者代码。

- [UMAP 六种布局](UMAP/README.md)：已用真实 PBMC3k 既有坐标生成示例；人工条件仅作图展示。
- DotPlot 7 种、Heatmap 7 种、FeaturePlot/Nebulosa 7 种：均使用公开 PBMC 数据执行过，可核查 [FeaturePlot 运行](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51460071327)。
- [CellChat 六类图库](CellChat/README.md)：36 个候选布局，其中 30 个 CSV 布局已通过人工通讯表的输出及指定数值一致性测试（[CI 证据](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51496453925)）；PBMC3k 实际表达推断和36个布局已完整通过复测（[CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51510270633)）。群为算法聚类、拆分条件与演示谱系为人工标签，非临床分组。
- [Case002 六面板示例](../paper_cases/Case002_CellChat_Figure/README.md)：使用人工通讯表的视觉迭代及源数据测试已通过（[CI 证据](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51497015288)）；弦图标签留白修订已运行并预览，实际 PBMC3k 推断 RDS 复测通过（同上 CI），仍为人工标签演示，不是原论文疾病结果。
- [细胞比例与组成 7 种布局](Composition/README.md)：真实 Haber 2017 小鼠 10 个样本计数表、等效 metadata 及计算检查已通过（[CI 证据](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51506969653)）；视觉精修复测通过。
- [功能富集 7 种布局](Enrichment/README.md)：fgsea 官方 GSE14308 真实排名与 Reactome 基因集的 ORA/GSEA 结果执行与数值检查通过（[CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51508774240)）；视觉精修复测已通过（[CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51509028549)）。该测试不是单细胞表达数据，也未验证全部 GO/KEGG 与 gseaResult 对象版本。
- [拟时序与分化潜能 7 种布局](Trajectory/README.md)：真实 Paul15 数据的 Scanpy DPT/PAGA 与独立的 CytoTRACE2 官方小鼠胰腺评分表通过输出及数值检查（[CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51509989113)）。Monocle2/3 原生对象适配、Seurat RDS 和表型分组模式尚未实测；图边过滤和 GAM 视觉修订复测已通过（[CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51510457484)），GAM 为无约束描述性平滑，低值区可能有轻微负拟合值，默认仍使用真实分箱中位数。
- [SCENIC/pySCENIC 七类图形](pySCENIC/README.md)：真实 E14.5 心脏 AUC 1490 细胞/301 regulon 的 S01–S05、独立人工 S01–S07 和 loom 格式均通过；长标签页脚精修后再次通过，[CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51577581010)，[图形 artifact](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51577581010/artifacts/17763448898)。真实 targets 与疾病样本比较仍待验证。
- [hdWGCNA / 共表达网络七类图形](hdWGCNA/README.md)：独立人工表格 7 图及 kME/ME/TOM 数值测试通过，[实际 Paul15 常规 WGCNA 表格 CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51578330021) 及版式复测均通过：2730 细胞、400 基因、2 个非灰模块；[精修图形 artifact](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51578330021/artifacts/17763883589)。原生 hdWGCNA Seurat 对象适配待实测；TOM 标签进一步修正复测已通过（[CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51578781371)）。
- [代谢与通路评分七类图形](PathwayScores/README.md)：人工 CSV 7 图及均值、阈值比例、相关性、样本差值数值检查通过，真实 PBMC3k 的原生 UCell/AUCell（2638细胞）/GSVA（352细胞子集）各自5个图形 [CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51580608349) 已通过，15张实际图及汇总源表[artifact](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51580608349/artifacts/17765277613)；真实病例/供体分组与 scMetabolism 原生 Seurat 对象待验收。
- [CellPhoneDB 七类绘图](CellPhoneDB/README.md)：真实公开 ktplotspy 肾免疫示例输出 837 interactions × 144 cell-pairs、12 类细胞；本地 7 张图执行、数值校验与视觉预览通过，[CI 复验通过](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51612402033)，[图形 artifact](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51612402033/artifacts/17779255946)。非 CPDB v5 原生新字段验证，不等于新运行通讯推断。新增 D01–D07 气泡/点图风格库：D01–D05 真实公开输出本地执行与源值核查通过；D06/D07 先用人工 schema 测试，随后官方 ktplots V5 DEG/score 表格子任务 7 图与数值检查成功，[实际图](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51615802552/artifacts/17779513104)。两种统计模式明确分开；原生 circlize 两类弦图与公开 V5 DEG/score [专项 CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51615398330)。此扩展风格与既有基础家族数量分开统计。Stage 3.13.4 增加6组间描述图、4 CellSign图、2 native direction 弦图：真实 [多组与CellSign复测](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51619056114)，[CellPhoneDB作者案例最终验证](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51619455356) 均成功；12个独立新增布局已运行并视觉核查，不计入下方此前112个候选的历史统计。 
- [复杂 Figure 组图原型](FigureAssembly/README.md)：两套真实数据现有 PDF 本地组装试验完成，独立矢量文字、尺寸、等比例和重叠拒绝测试通过；缩放后字号仍偏小，非投稿终稿。每种图形目标5–7种真正有区别的成熟布局，不因凑数牺牲准确性。

此前基础统计（不含上述 CellPhoneDB 分支扩展）：112 个候选布局：108 个已使用真实公开数据/公开分析结果执行（其中36个 CellChat 的条件/谱系标签为人工演示）；另2个 SCENIC 与2个代谢通路评分图形仅通过独立人工测试；7个共表达图形的真实验证使用由 Paul15 常规 WGCNA 产生的表格，不等同于 hdWGCNA 原生对象验证。不同验证等级不等于真实疾病复现；视觉审查仍需逐图进行。

- [Bulk RNA-seq 差异表达七种布局](BulkRNAseq/README.md)：Stage 3.14.1 三种引擎各7图、16139基因及人工边界测试均通过 [真实 CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51623241956)；[图形 artifact](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51623241956/artifacts/17782929733)。已查看真实数据输出；长 Ensembl ID 标签需按实际目标基因调整，尚非投稿终稿。

## 每个风格的验收门槛
1. 标注公开论文配套源码或官方工具文档，区分直接调用、原创包装与独立实现。论文未知时不假定其使用了该方法。
2. 检查输入、颜色与图例编码、坐标共享、分组和统计单位、参数可编辑性。
3. 真实公开数据验证、PDF/PNG、source data、会话版本；人工数据仅 smoke test。
4. 人工检查版式，并与实际目标期刊尺寸、数据分布和参考图需求核对。自动生成成功不等于 SCI 发表验收。
5. 用户付费购买的资料只在其本地私有环境检索，公开库禁止复制付费代码、预览及私有索引；公开可见同样不自动意味着可再分发。

## 当前范围（用户更新 2026-12-24）
**暂停自动组图研发；优先独立绘图。** 已有 FigureAssembly 原型保留但不再扩展，不设为默认步骤。选择样式后用 RStudio/Python 按章节运行，输出独立 PDF，再用自己的组图工作流排版。

新增优先级：CellPhoneDB → bulk RNA-seq（DEG、样本 QC、表达、跨数据集）→ pseudobulk → NicheNet/转录调控与多数据集验证。GO/KEGG/GSEA 复用 Enrichment，常规 WGCNA 复用已有共表达基础，避免重复造轮子。空间转录组与 CUT&Tag/ChIP-seq、ATAC-seq 后续按案例开发。详细见 [绘图扩展路线](PLOTTING_ROADMAP.md)。

- [Bulk 样本 QC 与热图](BulkRNAseq/QC_README.md)：Stage 3.14.2 七种独立图、真实 GSE52778 数据和数值校验已通过 [CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/52028371325)，样本标签精修[复测通过](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/52029071168)，[7 幅实际图](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/52029071168/artifacts/17943771126)；已查看修订后箱线图。

- [Bulk 目标基因与跨队列绘图](BulkRNAseq/TARGET_README.md)：Stage 3.14.3 七类独立图形；真实 airway 单队列七图、人工混合队列七图及恒定值三图均经 [CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/52029135138) 通过，[图和源表](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/52029135138/artifacts/17943238153)。真实独立疾病队列尚未验收。
