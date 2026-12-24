# Stage 3.7 | 功能富集可视化图库

先在原环境完成 ORA（例如 enrichGO、enrichKEGG、ReactomePA）和 GSEA，再选择已有结果绘图。默认不联网、不重新计算富集、不改变阈值和原调整 P 值。

## 调用方式
- [ORA_gallery.R](ORA_gallery.R)：R 4.3，ggplot2、scales、ggrepel。6 个独立面板。
- [GSEA_curve.R](GSEA_curve.R)：fgsea、patchwork；或原分析环境 enrichplot + gseaResult。1 个多通路曲线面板。
- 修改脚本开头的输入路径、对比、方向、top_n、指定 ID、颜色和版式即可。

## ORA 输入
标准 CSV 列为 contrast,direction,ID,Description,Count,GeneRatio,p.adjust,geneID。GeneRatio 是原结果的分数格式，例如 8/120，geneID 是斜线分隔的命中基因，Count 必须等于唯一命中基因数。对每个 contrast/direction/ID 不允许重复。同一文件使用同一数据库版本、物种和 ID 类型；GO 的不同 ontology 或不同数据库建议分别输出。不要将 GSEA 结果直接伪装为 ORA。

已有 clusterProfiler ORA 对象（例如 ego_up）可在原环境这样导出：

```r
d <- as.data.frame(ego_up)
d$contrast <- "Disease_vs_Control"
d$direction <- "Up"
write.csv(d[, c("contrast","direction","ID","Description","Count",
                "GeneRatio","p.adjust","geneID")],
          "data/ora_results.csv", row.names=FALSE)
```

多组结果逐个添加真实 contrast/direction 后 rbind。方向仅代表原来选取的基因列表，不能从 ORA 的 P 值推出方向。未提供单独 Up/Down 结果时设置 direction=All、primary_direction="All"；E07 跳过。合并不同结果时不要重新做 BH 或填充缺失项为零。报告原始背景基因集、显著性筛选标准、数据库与分析版本。

## 七种布局
| ID | 图形 | 编码与边界 |
|---|---|---|
| E01 | ORA 气泡 | GeneRatio × term，面积=Count，颜色=-log10(p.adjust) |
| E02 | 分组富集条形 | 每组 top N，条长=-log10(p.adjust) |
| E03 | 对比富集热图 | 显示各组 top term 并集，灰色=原表未报告 |
| E04 | 命中基因相似性网络 | 边=命中基因 Jaccard；并非完整基因集相似性、GO 语义或相互作用 |
| E05 | 基因–通路关联网络 | 命中成员关系；默认限制展示基因数，完整及显示边分别导出；无因果或 PPI 含义 |
| E06 | 多通路 GSEA 运行曲线 | 原始排名、原权重与原 NES/调整 P 值；不重新置换 |
| E07 | Up/Down 双向 ORA | 符号仅代表基因列表方向，不是 NES 或通路活性 |

q_floor 只用于绘图变换（原始 p.adjust 原样导出），top_n 与网络阈值仅控制展示，不改变计算。缺失的 term 不代表不显著或为零。

## GSEA 输入
fgsea 路径需原分析的完整排名、基因集、结果对象及参数，且必须 scoreType="std"；保持原始降序与同分顺序。
```r
saveRDS(list(stats=geneRanks, pathways=pathways, results=fgseaRes,
             gseaParam=1, scoreType="std"), "data/gsea_plot_input.rds")
# gseaParam 必须与原分析一致，不应为了绘图改变。
```
若已有 clusterProfiler gseaResult，直接 saveRDS(gsea_object, ...) 并将 input_mode 改为 "clusterProfiler"。此分支使用 enrichplot::gseaplot2；实际原对象兼容尚未执行验证，不称为已通过。

## 参考与测试
- [Biomedical Knowledge Mining Toolkit：富集汇总图](https://yulab-smu.top/biomedical-knowledge-mining-book/enrichplot-summary.html)
- [多条件富集图](https://yulab-smu.top/biomedical-knowledge-mining-book/comparecluster-visualization.html)
- [fgsea 官方教程](https://bioconductor.org/packages/release/bioc/vignettes/fgsea/inst/doc/fgsea-tutorial.html)
- 测试使用 fgsea 官方自带的 GSE14308 Th1/naive 实验排名与小鼠 Reactome 基因集，ORA 输入以固定 top/bottom 200 排名为演示（不是以差异显著性筛选的 DEGs）；真正的 fgsea/fora 数值，非模拟。CI 仅负责测试计算，用户脚本不执行分析。
- [首次完整验证成功](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51508774240)：7 个 PDF/PNG、原 P 值、GeneRatio、Jaccard、NES/padj 一致性检查通过。实际查看 7 张图后进一步调整网络图白底、通路名称换行、网络阈值及双向图对称坐标，并提交 [复测](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51509028549)。
- 独立绘图实现，不是发表论文 Figure 逐像素复刻。测试在 GitHub Actions；GO/KEGG、clusterProfiler 对象兼容以及用户自己的单细胞结果需进一步验收。
