# 参考源码候选索引

状态（2026-12-23）：下列仓库已核对公开存在；前三项读取了作者 README，SCENIC protocol 也读取了 README。未运行、未完成源文件/依赖/许可证的逐项核查。仅链接，不复制外部源码。进入案例前锁定具体 commit、核实数据与许可。

## 论文案例
| 参考仓库 | 作者提供的入口 | 用途 / 局限 |
|---|---|---|
| [HuMicA](https://github.com/RicardoMartins-Ferreira/HuMicA) | [论文](https://doi.org/10.1038/s41467-025-56124-1)；[分析网站](https://ricardomartins-ferreira.github.io/HuMicA/)；[对象](https://zenodo.org/records/14697727) | 人脑免疫细胞跨病种图谱；90,716 cells/nuclei，完整对象对免费 CI 可能偏大 |
| [Hayes_2022](https://github.com/lindsaynhayes/Hayes_2022) | [单细胞脚本（gh-pages）](https://github.com/lindsaynhayes/Hayes_2022/blob/gh-pages/SingleCell/10x_analysis_pub.r) | 作者 README 将单细胞分析映射到 Fig 1/4、Ext Data 5；其余许多 panel 为 bulk 或实验，不可混同 |
| [hdWGCNA_paper](https://github.com/smorabit/hdWGCNA_paper) | 作者 README 说明以 Figure 分 Rmd，并提供公共数据处理脚本 | 专项网络分析与逐图结构参考；含 HPC 路径，实际论文版本与运行条件需核实 |

## 官方方法与工具
| 来源 | 参考用途 |
|---|---|
| [Seurat](https://github.com/satijalab/seurat) | R 基础分析，按实际版本查文档 |
| [Scanpy](https://github.com/scverse/scanpy) | Python 基础分析与稀疏表达数据 |
| [Single-cell best practices](https://github.com/theislab/single-cell-best-practices) | QC、统计及方法决策规范 |
| [SCENICprotocol](https://github.com/aertslab/SCENICprotocol) | [Nature Protocols](https://doi.org/10.1038/s41596-020-0336-2)，作者提供 PBMC、癌症及小鼠脑 notebook；旧 Nextflow 流程不直接照搬 |

## 入库规则
候选 → 源码与许可核对 → 固定 commit/数据 accession/版本 → 小规模执行 → 真实数据验证 → 论文对照。记录失败与限制；不得将 README 可读视为可复现。选首个论文案例前检查数据下载体积、依赖及原图面板的实际数据可用性。

## Stage 2.1 基础方法参考
- [Seurat v4.3 PBMC3k 教程](https://satijalab.org/seurat/archive/v4.3/pbmc3k_tutorial)
- [scDblFinder Bioconductor 3.18 vignette](https://bioconductor.org/packages/3.18/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html)：按 capture 分批检测及预计比例；独立检测与人工决定过滤。
