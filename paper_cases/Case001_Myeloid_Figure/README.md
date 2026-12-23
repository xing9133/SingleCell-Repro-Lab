# Case 001｜髓系细胞异质性（整张 Figure）

参考 Wang et al., J Transl Med 2026, Fig.2: [doi:10.1186/s12967-026-08239-2](https://doi.org/10.1186/s12967-026-08239-2)。这是原创迁移工作流，不是原图临摹、作者代码或原论文结果复现。

## 怎么使用（一个主脚本）
[Figure2_Analysis_and_Plot.R](Figure2_Analysis_and_Plot.R) 可在 RStudio 按章节执行。已有对象直接开始；不自动重新 QC、分群或注释。V5 环境测试，V4 分支仍需单独实跑。不要为绘图升级原分析环境。

1. 在项目根目录准备 data/case001；把已有的髓系细胞 Seurat 对象保存为 seurat.rds（RNA 标准化 data、UMAP、细胞 ID、已确认亚群）。只保存一个对象。
2. 在对象中设置三列：figure_cluster（亚群）、figure_group（疾病组/时间）、figure_sample（真正独立样本/供体），例如 sce$figure_cluster <- sce$celltype。样本不能由细胞随机拆分而成。
3. 按照 [genes.example.csv](genes.example.csv) 准备 genes.csv，指定各亚群 marker、功能类别、拟时序趋势基因；必须在 RNA assay 中存在。示例是小鼠基因符号，不能照抄到其他物种/疾病。
4. 修改主脚本 target_cluster、group_order、cluster_order、focus_clusters 等。时间点必须手动指定真实顺序。
5. 执行 A–F；F_DE.csv 输出后，根据实际基因 ID 和物种用 clusterProfiler 对 Up/Down 分别富集，再准备 pathways.csv。按原文有 KEGG，但此处不自动联网下载动态数据库。G 需要清楚的背景基因集、数据库版本与方向。
6. 正式 I–L：准备已有 CytoTRACE2 输出 cytotrace2.csv 和已经选根、排序的 Monocle3 对象 monocle3.rds。用户可用自己的代码完成计算。无需自动重跑；根选择及分区由研究者审核。
7. 从 G 继续直到组图保存。最终导出独立 A–L PDF、整图矢量 PDF、源数据和参数/环境。正面板 CI 测试不代表科学结果正确。

## 输入表
- genes.csv: gene,marker_cluster,functional_set,trend。每基因一行，marker_cluster/functional_set 不适用留空，trend TRUE/FALSE。
- pathways.csv: pathway,direction,p_adj,gene。每行一个通路成员；direction 必须对应 F_DE 的 Up/Down；p_adj 为调整后概率 (0,1]。使用与 F 相同的阈值及基因符号；不将全部通路背景基因写成富集命中基因。没有富集结果不可编造。
- cytotrace2.csv: cell_id,score（0–1 的绝对 CytoTRACE2_Score，不是 relative score 或 potency 分类）。
- monocle3.rds: 已完成 learn_graph 和 order_cells 的真实 cds；J 直接调用 plot_cells；K/L 仅展示可达细胞，J_pseudotime_all.csv 保留不可达的细胞。

## 从已有结果导出
```r
# 已完成的 CytoTRACE2 结果 ct_result（以细胞 ID 为行名）
write.csv(data.frame(cell_id = rownames(ct_result),
                     score = ct_result$CytoTRACE2_Score),
          "data/case001/cytotrace2.csv", row.names = FALSE)
# 已完成真实根选择的 Monocle3 对象
saveRDS(cds, "data/case001/monocle3.rds")
```

富集结果可从 clusterProfiler enrichKEGG 对象的 as.data.frame() 取得 ID、Description、p.adjust、geneID。注意 geneID 通常为斜杠分隔的 Entrez ID；须使用适合物种的注释映射回 F 的基因符号，保留真实多对多映射策略及数据库版本。逐方向导出对应基因，不得混用 Up/Down。正式案例可在用户自己的 clusterProfiler 环境执行该转换。

## 各 Panel 的实现及与原文差异
| Panel | 此实现 |
|---|---|
| A | 已注释 UMAP |
| B | 基因表达加权二维 Gaussian 核密度（自有实现，非原作者确认算法） |
| C | 分组二维相对密度，同一 UMAP |
| D | 独立样本比例点 + 样本均值，分母为纳入髓系细胞 |
| E | 固定随机抽样的单细胞 marker 热图，按基因 z |
| F | 目标 vs 其他亚群 Wilcoxon、log2FC 与检出差值（百分点），探索性 |
| G | 富集通路-命中基因成员关系小簇网络（非调控网络） |
| H | 组均值按基因 z 的分块表达热图，不冒充通路活性评分 |
| I | 已计算绝对 CytoTRACE2 score，分组分布 |
| J | 正式使用 monocle3::plot_cells |
| K | 拟时序概率密度，不是原始细胞计数 |
| L | 表达与轨迹描述性 LOESS 趋势，不作因果推断 |

## 测试边界
独立 CI 使用 PBMC3k 真实对象计算 A/B/E/F/H；C/D 使用人为分组用于验证渲染和样本比例计算；G 测试通路表、I 测试分数、J–L 测试伪时间均为明确标注的人工夹具，**不是真实疾病分析、真实 KEGG、CytoTRACE2 或 Monocle3 运算结果**。所有测试 PDF 有醒目标记。正式模式默认不使用测试夹具。CI 将检查 12 个子图、整图及源数据一致性；人工视觉验收需下载检查 PDF。

## 布局调试记录
首次 CI 运行 51361677034 已实际生成12张独立子图，但组合图因 patchwork 嵌套布局格数不足失败。现改用单个 A–L 字符矩阵布局，便于手动调整；C 密度图改为透明背景，F 去除标签图例，测试标识改用 ASCII。修复后等待重新验收。见 [首次测试](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51361677034)。

## 视觉修订 V2
首次通过 PDF 渲染不代表视觉验收。根据参考图重排为右侧 E 纵向热图、上方 A/B、左中 C/D/F/G/H、下方 I/J/K/L 的紧凑布局；统一亚群色板、B 表达加权密度、C 组内细胞密度、D 群色分面及比例标签、E 右侧基因标签与底部图例、F 标注及分数轴、G 实际通路-基因成员小簇、K 竖向密度。正式结果的形状不能人为调整以取得原文相同趋势。图形风格仍需实际渲染后人工比较；不承诺像素相同。先前 CI 与本次修订分别记录。
