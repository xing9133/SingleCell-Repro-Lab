# Stage 3.8 | 拟时序及分化潜能可视化
两个独立绘图脚本。不重新聚类、选择根、拟时序、拟合 principal graph、筛差异基因或运行 CytoTRACE2。不要将两条分支各自的 pseudotime 或不同运行的相对评分当成同一把尺。

- [Pseudotime_gallery.R](Pseudotime_gallery.R)：6 种图；R 4.3，ggplot2、ggridges、scales。
- [CytoTRACE2_gallery.R](CytoTRACE2_gallery.R)：已有预测评分的分布；CSV 或原环境 Seurat RDS。分组使用独立细胞表型；没有表型则展示全体。禁止从预测类别反推表型。

## 输入
`trajectory_cells.csv`：cell_id、celltype、pseudotime、x、y。同一已确定行系及同一降维坐标；NA/Inf 保留并在总图中灰显，其余图仅用有限拟时序细胞。不要把未到达的细胞伪造为 0。
`trajectory_expression.csv`：cell_id + 指定基因各一列，已有同尺度表达值（如 log-normalized RNA）；只导出需要的基因，不转整个表达矩阵为 dense。
`graph`：可选，真实图边 x,y,xend,yend，须与 metadata 同一个降维坐标。没有边就不画，不能根据视觉猜出轨迹。可设置 graph_weight_col 与 graph_min_weight 仅过滤已有权重边，完整及显示的边均导出。PAGA 抽象边与 Monocle principal graph 必须分别注明。

## 已有对象如何转换
Monocle2（在原分析环境运行；不重跑 DDRTree）：
```r
pd <- Biobase::pData(cds)
xy <- t(monocle::reducedDimS(cds))
stopifnot(ncol(xy)==2, setequal(rownames(xy),rownames(pd)))
xy <- xy[rownames(pd),,drop=FALSE]
m <- data.frame(cell_id=rownames(pd), celltype=pd$celltype,
                pseudotime=pd$Pseudotime, x=xy[,1], y=xy[,2])
write.csv(m,"data/trajectory_cells.csv",row.names=FALSE)
# celltype 改成实际注释列，embedding_label 使用 DDRTree 等实际坐标名称
# 原生带轨迹边的图：monocle::plot_cell_trajectory(cds, color_by="Pseudotime")
```
Monocle3（在原分析环境运行）：
```r
pd <- as.data.frame(SummarizedExperiment::colData(cds))
xy <- SingleCellExperiment::reducedDim(cds,"UMAP")
pt <- monocle3::pseudotime(cds)
stopifnot(setequal(rownames(xy),rownames(pd)),
          setequal(names(pt),rownames(pd)))
xy <- xy[rownames(pd),,drop=FALSE]
m <- data.frame(cell_id=rownames(pd),celltype=pd$celltype,
                pseudotime=pt[rownames(pd)],x=xy[,1],y=xy[,2])
write.csv(m,"data/trajectory_cells.csv",row.names=FALSE)
# 原生带 principal graph 的图：monocle3::plot_cells(cds,color_cells_by="pseudotime")
```
若原分析使用 Seurat 已归一化 RNA 矩阵，选择同一批细胞和关注基因：
```r
# V4: GetAssayData(obj,assay="RNA",slot="data")
# V5: GetAssayData(obj,assay="RNA",layer="data")（多层对象需用户先确定目标层）
norm <- SeuratObject::GetAssayData(obj,assay="RNA",layer="data")
genes <- c("Gata1","Mpo")
stopifnot(all(genes %in% rownames(norm)),all(m$cell_id %in% colnames(norm)))
small <- as.data.frame(t(as.matrix(norm[genes,m$cell_id,drop=FALSE])))
write.csv(data.frame(cell_id=rownames(small),small,check.names=FALSE),
          "data/trajectory_expression.csv",row.names=FALSE)
```
以上适配例程尚未使用实际 Monocle2/Monocle3 或 V4/V5 RDS 验收，需按对象结构核对。主脚本通过 CSV 数据格式绘图，不声称原生图的测试已经通过。保留原始 graph 对象可直接用官方原生绘图方法输出轨迹边，避免猜测节点坐标。

## 图形
| ID | 视觉编码 |
|---|---|
| T01 | 原嵌入色阶拟时序、可选真实图边；未排序细胞灰色 |
| T02 | 同坐标的亚群分面，灰背景为全部细胞 |
| T03 | 有限拟时序的亚群小提琴/箱线/中位数；小或恒定组保留点 |
| T04 | 同一拟时序尺度山脊密度图；小或恒定组不做 KDE |
| T05 | 指定基因单细胞表达散点，等宽拟时序箱的真实中位数线；可选描述性 GAM（trend_mode="gam"，导出拟合值） |
| T06 | 指定基因分箱平均表达行内 Z-score，缺箱、恒定基因灰色 |
| T07 | 已有 CytoTRACE2 评分分布；最终绝对分数显示官方潜能分界 |

T05/T06 为描述性图形（GAM 仅用于趋势展示，不输出显著性），不是 tradeSeq、BEAM 或 DEG 检验。不从伪时间趋势声称因果、实际时间或真实细胞谱系转分化。CytoTRACE2 是预测潜能，不是实验鉴定的命运；Relative 不跨运行比较。

## 真实数据测试及参考
- [Monocle3 官方轨迹教程](https://cole-trapnell-lab.github.io/monocle3/docs/trajectories/)
- [Slingshot 官方教程](https://www.bioconductor.org/packages/release/bioc/vignettes/slingshot/inst/doc/vignette.html)
- [Scanpy Paul15 数据](https://scanpy.readthedocs.io/en/1.10.x/generated/scanpy.datasets.paul15.html)；CI 使用官方数据自带根索引，推断 DPT、PAGA，测试 T01–T06。不是 Monocle 方法复刻。
- [CytoTRACE2 官方输出](https://github.com/digitalcytometry/cytotrace2#cytotrace-2-outputs)；T07 使用官方小鼠胰腺示例预测 CSV [固定版本](https://github.com/digitalcytometry/cytotrace2/blob/33b9c6bbb0f8591ae7c5f7799e19d6ce5fec9789/Vignette1_CytoTRACE2_results.csv)，此表无独立细胞表型，仅测试全体评分分布，不编造表型。
- 两份独立数据不能拼为同一生物学结果主图。测试数据在 CI 动态下载，无付费或私有数据提交。所有输出为 PDF、300 dpi PNG 和对应 source data，[首轮测试成功](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51509989113)，7 张 PDF/PNG 均生成且原始评分、基因值、分箱和 Z-score 检查通过。下载查看所有图后调整图边权重过滤、山脊范围、GAM 曲线选项，[复测见 Actions](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51510457484)。
