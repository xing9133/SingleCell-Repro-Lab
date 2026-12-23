# Case002 | CellChat 定向通讯六面板
参考 [Wang et al., J Transl Med 2026, Fig.5](https://doi.org/10.1186/s12967-026-08239-2) 的原创绘图方案。不是论文作者源码、原始 Figure 复制或真实 SCI 结果复现。

## 使用方法：一份主脚本
[Figure5_CellChat_Visualization.R](Figure5_CellChat_Visualization.R)
在 RStudio 按 A–F 章节执行，只绘图，不重新推断通讯。默认使用两个已完成、未合并的 CellChat RDS（同一组/条件，粒度分别为亚群和大类细胞），输入目录 data/case002：
- subtypes_cellchat.rds（例如 c01–c33）
- lineages_cellchat.rds（例如 MG & MDM、Astrocyte、Neuron）
- 两个对象必须使用一致的物种、数据库版本、筛选标准和分析条件。大类网络须单独推断；不得将亚群概率相加冒充大类推断。
- 修改 focal、chosen_pathways、chosen_pairs、subtype_order、major_order、max_pairs_per_pathway。chosen_pairs 使用 CellChat interaction_name（不要自行拆多亚基受体）。NULL 按排序选择展示，仅为绘图便捷，不代表生物学重要性。

不想加载 CellChat 时，在原环境分别导出：
```r
write.csv(CellChat::subsetCommunication(sub_object, slot.name="net", thresh=0.05),
          "data/case002/subtype_interactions.csv", row.names=FALSE)
write.csv(CellChat::subsetCommunication(major_object, slot.name="net", thresh=0.05),
          "data/case002/lineage_interactions.csv", row.names=FALSE)
write.csv(data.frame(group=levels(sub_object@idents)),
          "data/case002/subtype_groups.csv", row.names=FALSE)
write.csv(data.frame(group=levels(major_object@idents)),
          "data/case002/lineage_groups.csv", row.names=FALSE)
```
随后把 input_mode 改为 "csv"。表至少含 source,target,interaction_name,pathway_name,prob,pval；同一粒度、同一来源、目标和 LR 组合不能重复；保存完整 group 列（无显著边的亚群也保留）。CSV 导出的 P 值阈值需不严于绘图阈值，否则无法恢复被过滤边。默认示例 focus=c05，按实际结果修改。CSV 模式不依赖 Seurat 或 CellChat 安装版本。

## 计算口径（具体与原图算法的差异）
| Panel | 输入/编码 |
|---|---|
| A | 显著 LR 边 probability 按发送/接收端求和，点面积为两方向边数，自分泌计两个端点 |
| B | 大类独立推断的数量与概率求和；第三个网络保留焦点所有入边/出边，箭头表示方向，外圈仅标明存在自分泌，绝对自分泌强度见 source data |
| C | 每条通路按发送/接收组概率求和，两个方向共享每行最大值归一化，保留绝对值；不是 CellChat 内部 centrality 的直接复刻 |
| D | 焦点发送/接收分别按通路、LR 求和，除以该方向该通路全部显著 LR 概率总和，再选择 top N 显示；原论文具体分母未核实 |
| E | circlize 矢量弦图，每个 LR 单独画，默认仅焦点相关边；弦宽代表 probability，箭头为方向；不同 LR 图的绝对弦宽不可直接跨图比较 |
| F | 同一焦点分别作为发送者和接收者，统一 probability 色阶；固定点大小，空白表示无保留边，自分泌在两个方向各显示一次 |

原文 C 的通路类别注释尚未实现，D 的原始贡献定义未获源码；此处是明确计算口径的原创实现。不要将 CellChat 推断概率当作真实分泌量或因果证据。不同组比较需独立构建网络、明确细胞组成/样本结构及统计单位；当前专注单组整图，非疾病差异显著性分析。

输出：A–F 独立 PDF（B 3张子网络，E 选定 LR 多张弦图），组合 PDF，source data，运行参数及会话版本。布局 design 可直接手动编辑。大量亚群/通路时建议手动选取关注通路并放大 PDF。

## 验收边界
CI 只用**显式人工通讯表**测试绘图计算、源数据一致性及 PDF，不进行真实 CellChat 推断。所有测试图带醒目标识，禁止论文使用。真实 RDS 读取和 V1/V2 CellChat 兼容分别待验收。
