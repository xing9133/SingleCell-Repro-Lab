# Stage 3.10 | hdWGCNA / 共表达网络可视化

复用已经计算的模块、kME、eigengene、TOM 和 soft-power 诊断。正式绘图不重新推断共表达网络、不选择统计参数，也不生成不存在的 TOM 边。七种是不同类别的首个候选布局，不是每类七个风格。

## 使用方式

1. 如已完成 hdWGCNA，使用原有 R 环境，打开 [export_hdwgcna.R](export_hdwgcna.R)，手动修改对象路径、wgcna_name、ME/hME 选项、元数据列、是否导出 TOM。此适配为官方接口包装，尚未对真实原生对象/Seurat V4/V5 分别运行测试。无需重跑 hdWGCNA；TOM 很大，默认不加载；保留明确的基因名索引。
2. 已有表格则直接按下述 CSV 结构准备目录。不需要安装 Seurat/hdWGCNA。Python 环境：numpy、pandas、matplotlib。运行：

```bash
python hdwgcna_gallery.py --input hdwgcna_tables --out hdwgcna_figures --modules blue turquoise --top 8 --tom-min 0.05
```

实际 module 名称从自己的数据选择；不要照搬示例。展示门槛仅用于图形，不改变推断结果。不使用自动统计调参。新输出目录必须为空。原始模块颜色保留，图形 PDF 可在 AI 等工具中编辑，嵌入图散点为栅格。

| CSV | 必需列 | 说明 |
|---|---|---|
| modules.csv | gene,module,color,kME | 每基因一行，kME 必须为所属模块的有符号相关值 |
| eigengenes.csv | cell_id,实际模块名... | 同一 ME 或 hME 矩阵，细胞行；不混合两种值 |
| metadata.csv（可选） | cell_id；可选 celltype,x,y,sample,condition | 逐细胞 ID 严格匹配；缺坐标/细胞类型则跳过相应图 |
| soft_power.csv（可选） | power,signed_R2,mean_k | 已计算诊断值；不推荐任何 power |
| edges.csv（可选） | gene1,gene2,TOM | 真正已有 TOM，0–1；只画选定 hub 内部边 |

| 编号 | 内容 | 科学口径 |
|---|---|---|
| W01 | 软阈值双诊断 | signed scale-free fit、mean connectivity；辅助用户选参 |
| W02 | 模块基因数量 | 不包括 grey 未分配模块 |
| W03 | hub gene 排名 | 正向排序 signed kME，不按绝对值 |
| W04 | ME 相关性矩阵 | 细胞水平描述性 Pearson r，不是独立样本检验 |
| W05 | ME 坐标分面 | 使用已有嵌入坐标，共享对称 ME 色标，最多前4模块 |
| W06 | ME 细胞类型均值热图 | 保留原始 ME 单位，非细胞级显著性检验 |
| W07 | 模块内 hub TOM 网络 | 真实 TOM 边，阈值仅展示；无方向、不代表因果 |
 
若真实样本及条件齐备，额外导出每样本、条件、细胞类型的 ME 均值表，不生成细胞伪重复 p 值。若模块很多，建议 --modules 选择本次展示的模块，保留完整原始输入数据。

## 依据与验证

- Morabito et al., 2023, Cell Reports Methods 3:100498, DOI [10.1016/j.crmeth.2023.100498](https://doi.org/10.1016/j.crmeth.2023.100498)；官方 [基础教程](https://smorabit.github.io/hdWGCNA/articles/basic_tutorial.html) 与 [网络可视化](https://smorabit.github.io/hdWGCNA/articles/network_visualizations.html)。
- 官方源码固定 [099a331b2d93e39b349f381905d422bfd11f97b2](https://github.com/smorabit/hdWGCNA/tree/099a331b2d93e39b349f381905d422bfd11f97b2)，核对 GetModules、GetMEs、GetPowerTable、GetTOM 文档与基础教程中的模块列名。图形为独立实现，不复制原论文图。
- 工程测试人工数据：7 个图形、signed kME 排序、ME 相关性与分组均值、TOM 筛选与样本均值在本地已通过。
- 真实表格验证（通过）：scanpy.datasets.paul15() 的公开 Paul et al. 2015 数据，采用固定小规模常规 WGCNA（不是 hdWGCNA/metacell 流程）生成实际模块、ME 和 TOM，使用原有细胞注释与计算的 UMAP，不伪造 sample/disease。此验证不能替代原生 hdWGCNA 运行或论文复现。实际运行 2730 细胞、400 基因、2 非灰模块；7 PDF/PNG 均通过（[首次](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51578220546)，[布局修订复测](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51578330021/artifacts/17763883589)），TOM 标签进一步修订 [CI](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51578781371)。固定 power 6 只为工程测试，实际 signed scale-free fit 较低，不是分析推荐。原始数据不提交仓库。Paul15 数据 accession/再分发许可尚未独立核实；不上传逐细胞源表。
- 正式输入自有数据留在本地；付费或私有文件从未提交。

## 仍待原生对象验收
模块基因树状图需要原始网络 dendrogram（不能从模块分类或 ME 相关性重构冒充）。在已有 hdWGCNA 对象中可使用官方 PlotDendrogram；多 block 对象需要分别确认。此次没有将该图计入7个布局，也没有验证真实 hdWGCNA 对象的 TOM 索引或 ME/hME 适配。
