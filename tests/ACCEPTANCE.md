# 测试与验收契约

## 分级
- L0：静态检查（语法、路径、必要注释、来源、输入输出契约）
- L1：小型 smoke test（允许合成数据，明确仅用于程序正确性）
- L2：公开真实数据端到端执行（安装、导入、QC、聚类、marker、实际图表）
- L3：作者原始数据/代码/参数与原论文 Panel 对照复现
- L4：另一数据集流程迁移（参数重新选择，保持科学问题和方法可解释）

不能用 L0/L1 代替 L2，更不能把 L2 说成 L3。不同版本不要求数值完全相同，若有差异应报告来源；相同方法与环境下根据预先界定的指标检查复现。没有样本级重复的数据不宣称疾病差异推断有效。

## Stage 2/3 验收清单
1. 使用经授权的公开小型真实数据（记录来源、物种、样本、校验值）；必要时注明下采样策略。
2. 记录 R/Python 和包版本、操作系统、seed、阈值、运行时间、资源占用及警告。
3. QC 前后按样本细胞数，细胞/基因 ID 唯一，meta 与矩阵一致；输入和保留细胞数核对。
4. 降维坐标、聚类标签、marker 表和中间对象可读取且非空，来源可追溯。marker 发现与生物学注释区分。
5. 生成 QC、降维、marker 等图与数据，人工查看是否合理，而非只判定文件存在。
6. GitHub Actions 只运行公开测试数据，限制时间和内存，上传经检查的不含敏感信息的产物；不得提交私有 RDS、H5AD 或令牌。
7. 测试失败保留日志并明确标注。实际运行链接及 commit 必须在报告中列出。

Stage 2.1：新增双细胞检测验收：每细胞有非缺失评分/分类，capture 统计可核对；确认后保留集与 singlet 集一致。PBMC3k 测试不验证双细胞真实标签或跨样本泛化。当前结果须查看实际 Actions；不能提前宣称通过。

Stage 2.1 单脚本验收额外要求：新运行默认只产生一个最终 RDS；核对 QC 和 doublet CSV、最终对象以及汇总表一致性。首轮 CI 环境安装成功、下载成功，在 Seurat 加载时因 ggplot2 3.4.4 低于依赖要求失败；调整 ggplot2/patchwork 后复测。

第二轮 [run 51347091466](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51347091466)：R 4.3.3，Seurat 4.3.0.1，SeuratObject 4.1.4，Matrix 1.6-5，scDblFinder 1.16.0。原始 2700 cells；QC 2698；预测 doublet 96，singlet 2602；PCA 完成；FindNeighbors 的 Graph S4 mMatrix superclass 报错。尚未通过 L2。按 [上游讨论](https://github.com/satijalab/seurat-object/issues/166) 在 CI 独立库重编译 SeuratObject 4.1.4 并检查 Graph 后复测。

第三轮 V4 [run 51348841212](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51348841212) 成功，L2 自动验收通过，完整结果见 [VALIDATION](seurat_v4/VALIDATION.md)；视觉审阅及真实多样本验证仍待完成。V5 独立测试同一公开 PBMC3k 并增加 Assay5 counts/data 层检查及 L1 合成 multi-layer 对齐测试，分别记录，不能宣称已完成真实多样本验证。
