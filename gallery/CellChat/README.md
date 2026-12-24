# CellChat — 先采用官方原生图形

[CellChat_native_gallery.R](CellChat_native_gallery.R) 提供一个平铺式脚本，从单个已完成的 CellChat V2 对象读取，不重新推断通讯。六类图形对应 Case002 A–F，目的在于用成熟官方函数替代自行编写的相似但口径不确定的版本。此文件介绍官方原生入口；扩展图库已达到六类共36个候选布局（6个原生、30个基于导出通讯表）。

| 类别 | 官方函数/来源 | 输出 |
|---|---|---|
| C01 | [netAnalysis_signalingRole_scatter](https://github.com/jinworks/CellChat/blob/main/man/netAnalysis_signalingRole_scatter.Rd) | 全局发送/接收散点 |
| C02 | [官方教程](https://github.com/jinworks/CellChat/blob/main/tutorial/CellChat-vignette.Rmd) / netVisual_circle | 数量、强度圆图 |
| C03 | [netAnalysis_signalingRole_heatmap](https://github.com/jinworks/CellChat/blob/main/man/netAnalysis_signalingRole_heatmap.Rd) | 方向配对相对强度热图 |
| C04 | [官方教程](https://github.com/jinworks/CellChat/blob/main/tutorial/CellChat-vignette.Rmd) / netAnalysis_contribution | LR 贡献图 |
| C05 | [netVisual_aggregate](https://github.com/jinworks/CellChat/blob/main/man/netVisual_aggregate.Rd) | 通路弦图 |
| C06 | [netVisual_bubble](https://github.com/jinworks/CellChat/blob/main/man/netVisual_bubble.Rd) | 焦点发送、接收气泡图 |

官方函数链接已检查；CellChat V2 的 PBMC3k 实际表达推断与六类图库复测已完成（[CI 51510270633](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51510270633)，[图形 artifact](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51510270633/artifacts/17736853941)）。细胞群为算法聚类，条件拆分和演示谱系为人工构造，不能解释为真实病例/疾病差异。已有 V1、V2 或合并 CellChat 对象应分开验收，不自动升级或自行改 slot。配色、布局和通路按真实结果调整。颜色（尤其 bubble 的 probability）跨独立图可不共享绝对尺度；若需比较，应明确统一标度或使用可验证的源数据作图。未检测到相互作用时不要造点或填充值。

已覆盖的扩展布局方向：多组配体-受体气泡矩阵、发送/接收镜像气泡、特定 LR 弦图、多通路贡献分面、带注释的方向强度热图。每类的5–7种候选需逐一检查公开来源、科学编码、现有预览及实跑，不用仅改变颜色凑数量。
