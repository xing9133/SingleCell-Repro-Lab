# Stage 3 | 单细胞成熟绘图风格库

项目转向“先有可核查来源，再做可运行脚本，再看图选用”。已有分析对象直接出图，不把每一项分析重新运行，也不把自动生成的原创图形冒充论文作者代码。

- [UMAP 六种布局](UMAP/README.md)：已用真实 PBMC3k 既有坐标生成示例；人工条件仅作图展示。
- DotPlot 7 种、Heatmap 7 种、FeaturePlot/Nebulosa 7 种：均使用公开 PBMC 数据执行过，可核查 [FeaturePlot 运行](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51460071327)。
- [CellChat 六类图库](CellChat/README.md)：36 个候选布局，其中 30 个 CSV 布局已通过人工通讯表的输出及指定数值一致性测试（[CI 证据](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51496453925)）；PBMC 真实表达推断已完成过一次（[日志](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51506268509)），原生网络颜色 API 修复后全流程复测进行中。
- [Case002 六面板示例](../paper_cases/Case002_CellChat_Figure/README.md)：使用人工通讯表的视觉迭代及源数据测试已通过（[CI 证据](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51497015288)）；弦图标签留白修订已运行并预览，真实 RDS 待验证。
- [细胞比例与组成 7 种布局](Composition/README.md)：真实 Haber 2017 小鼠 10 个样本计数表、等效 metadata 及计算检查已通过（[CI 证据](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51506969653)）；视觉精修复测通过。
- [功能富集 7 种布局](Enrichment/README.md)：fgsea 官方 GSE14308 真实排名与 Reactome 基因集的 ORA/GSEA 结果执行与数值检查通过（[CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51508774240)）；视觉精修复测已通过（[CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51509028549)）。该测试不是单细胞表达数据，也未验证全部 GO/KEGG 与 gseaResult 对象版本。
- [拟时序与分化潜能 7 种布局](Trajectory/README.md)：真实 Paul15 数据的 Scanpy DPT/PAGA 与独立的 CytoTRACE2 官方小鼠胰腺评分表通过输出及数值检查（[CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51509989113)）。Monocle2/3 原生对象适配、Seurat RDS 和表型分组模式尚未实测；图边过滤和 GAM 视觉修订复测已通过（[CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51510457484)），GAM 为无约束描述性平滑，低值区可能有轻微负拟合值，默认仍使用真实分箱中位数。
- 后续：pySCENIC、hdWGCNA、代谢图及组图。每种图形目标5–7种真正有区别的成熟布局，不因凑数牺牲准确性。

目前 84 个候选布局：27 个已用真实公开表达数据或公开 PBMC 对象绘制，7 个使用真实公开样本计数表验证，7 个使用公开转录组排名与真实富集结果验证，7 个使用真实 DPT/PAGA 或公开 CytoTRACE2 预测结果验证，30 个仅通过人工 CSV 计算/绘图测试，6 个 CellChat 原生网络待完整执行验收。两个级别不可相加当作真实生物学结果；视觉审查仍需逐图进行。

## 每个风格的验收门槛
1. 标注公开论文配套源码或官方工具文档，区分直接调用、原创包装与独立实现。论文未知时不假定其使用了该方法。
2. 检查输入、颜色与图例编码、坐标共享、分组和统计单位、参数可编辑性。
3. 真实公开数据验证、PDF/PNG、source data、会话版本；人工数据仅 smoke test。
4. 人工检查版式，并与实际目标期刊尺寸、数据分布和参考图需求核对。自动生成成功不等于 SCI 发表验收。
5. 用户付费购买的资料只在其本地私有环境检索，公开库禁止复制付费代码、预览及私有索引；公开可见同样不自动意味着可再分发。

## 当前范围
单细胞可视化复用优先；首批结构可运行，不构建全自动分析、复杂框架或 GUI。选择样式之后用 RStudio/Python 按章节运行，输出独立 PDF，再用自己的组图工作流排版。
