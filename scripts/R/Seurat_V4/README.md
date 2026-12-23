# Seurat V4 基础流程（Stage 2.1 初版）

适用于 10x 已调用细胞的 Gene Expression UMI counts，单次或多次独立捕获。暂不支持多重样本混合后拆分的输入、原始空液滴矩阵或已归一化表达矩阵。每行 sample sheet 代表一次独立 capture；sample_id 表示生物学样本，condition 表示分组。

参考：[Seurat v4.3 PBMC 教程](https://satijalab.org/seurat/archive/v4.3/pbmc3k_tutorial)、[scDblFinder v1.16 / Bioconductor 3.18](https://bioconductor.org/packages/3.18/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html)。代码为原生函数组成的原创教学脚本，不是某论文完整复现。

## 本地使用（RStudio）
1. 将工作目录设置为仓库根目录。在 data/ 下放置真实数据和 samples.csv（参考 samples.example.csv），确认输入为 filtered gene expression counts。
2. 依次打开下面脚本，分段执行。首次运行前先检查 00；不自动安装、升级任何包。
3. 02 先看质控图再修改参数；03 查看每个 capture 双细胞统计后，04 手动确认。04 默认 review，不自动删除。
4. 05 默认使用经过人工确认的 03_singlets.rds。确实不需要双细胞分析时（例如原作者已经处理），可显式改输入为 02_qc.rds 并记录原因。不要重复过滤。
5. 05 的 PCA elbow 图用于手动选择 dims，resolution 根据 marker 和稳定性决定。06 的 marker 是聚类探索，不是独立样本疾病差异分析。

| 脚本 | 输出 |
|---|---|
| 00_Check_Environment.R | 实际包版本 |
| 01_Import.R | 01_raw.rds |
| 02_QC.R | 02_qc.rds、QC 图、逐细胞/批次表 |
| 03_Doublet_Detect.R | 03_doublet_annotated.rds、评分、批次比例、图 |
| 04_Doublet_Filter.R | 03_singlets.rds、去除明细（确认后） |
| 05_Clustering.R | 04_clustered.rds、PCA/UMAP、坐标 |
| 06_Markers.R | marker CSV、DotPlot、版本 |

所有输出在 results/v4/。示范阈值不是通用推荐。不同捕获批次、物种、组织、测序深度必须手动评估阈值。单细胞的疾病间统计需额外样本级建模；多批次整合、细胞注释及亚群分析后续专项完善。

### 双细胞注意
scDblFinder 使用原始非负整数 counts，按 capture_id 分批，不能按疾病组混合。默认 dbr=NULL 依据标准 10x 预期模型，仅适用于合适的平台。若知道上样/回收及化学版本，手动设 dbr；不明确时将估算作为假设。空滴和明显低质量细胞先处理，但避免用过严的高 UMI 阈值提前清除全部候选 doublet。模型不能完美识别同型双细胞；不能凭预测直接认定真实双细胞，也不要为了预期结果修改阈值。02 若已严格过滤，预计双细胞率可能受影响。

测试状态：待真实数据运行。版本目标 Seurat 4.x、SeuratObject 4.x；scDblFinder 1.16.x 为计划测试版本，不表示已验证。
