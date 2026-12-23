# Seurat V4 基础分析（单脚本）

**正式科研脚本：[Seurat_V4_Basic_Workflow.R](Seurat_V4_Basic_Workflow.R)**。按章节在 RStudio 选中运行，不需要反复切换文件；最终只保存一个 results/v4/seurat_final.rds。

## 使用方式
1. 工作目录设为仓库根目录；复制 samples.example.csv 为 data/samples.csv，修改数据路径、capture_id、sample_id、condition。每行代表一次独立 10x 捕获。输入为已调用细胞的原始 Gene Expression counts，不是空液滴或归一化矩阵。
2. 打开唯一分析脚本，从 0 环境检查开始分章节运行，所有可调参数就在对应章节。安装与分析分开，不会自动升级软件。
3. 第 2 节先运行 QC 图，再按物种/数据分布调整参数；线粒体基因前缀需核对。多捕获阈值不同可手动设置并记录。第 3 节按 capture 预测双细胞并导出评分和比例。
4. 查看结果后，第 4 节将 confirm_remove 改为 TRUE 再运行。默认不自动去除。保持原始输入，不把 doublet 预测当真实标签。
5. 第 5 节查看 PCA elbow 后手动选择 dims、resolution 等。第 6 节 marker 属于探索性聚类注释，不是疾病差异推断。完整执行至末尾生成最终 RDS。

默认保留：QC/双细胞/UMAP/marker 的 PDF、CSV，参数与实际版本，最终 Seurat RDS。没有自动生成中间 RDS。需要中途暂停时由用户手动在相应章节结束后保存 checkpoint，重新加载后按同一章节继续；内存中的其他小变量（如统计计数）也要保存或重新计算。不要把已经去除双细胞的数据重复运行去除步骤。

脚本合并主要减少磁盘占用和反复读取，对算法本身峰值 RAM 的影响仍需测量。合并后及时释放重复的 counts、SCE、对象列表等临时数据；保留原始 counts 以供后续分析。

目前不支持混合捕获解复用后输入，也未自动集成 Harmony、细胞类型注释或疾病组差异。第三轮 CI [通过 L2 自动验收](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51348841212)，修复方案为在 CI 独立库中重编译 SeuratObject 4.1.4 并预检 Graph。完整记录见 [验收报告](../../../tests/seurat_v4/VALIDATION.md)。用户本地如出现相同错误，应先备份/隔离环境，再参考 [SeuratObject issue #166](https://github.com/satijalab/seurat-object/issues/166) 使用对应版本重编译，不应在科研脚本中自动安装。

参考：[Seurat v4.3 PBMC 教程](https://satijalab.org/seurat/archive/v4.3/pbmc3k_tutorial)、[scDblFinder Bioconductor 3.18 vignette](https://bioconductor.org/packages/3.18/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html)。
