# Stage 2.1：PBMC3k L2 自动验收通过

- 实际运行：[GitHub Actions run 51348841212](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51348841212)，commit `4142380e059198b145552aaa2b59a8813ac3a983`，2026-12-23。
- 数据：公开 10x PBMC3k filtered gene-barcode matrix，单捕获。来源见 run_pbmc3k.sh；数据哈希与实际版本在 Actions artifact。
- 环境：Ubuntu 22.04、R 4.3.3、Seurat 4.3.0.1、SeuratObject 4.1.4（针对 Matrix 重编译）、Matrix 1.6-5、scDblFinder 1.16.0、ggplot2 3.5.2、patchwork 1.3.0。
- 汇总（实际运行日志 / test_report.csv）：

| 指标 | 值 |
|---|---:|
| 原始细胞 | 2700 |
| QC 后 | 2698 |
| 预测双细胞 | 96 |
| 保留 | 2602 |
| cluster | 8 |
| marker 结果行数 | 2836 |

QC、doublet ID 对齐与去除清单、最终对象重读、UMAP 有限坐标、marker 列和行数、七份 PDF 非空、唯一最终 RDS 的自动断言全部通过。28 个文件打包为[公开运行产物](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51348841212/artifacts/17668657797)（GitHub 有保留期限）；RDS 在 CI 中被读取验证但未上传。尚未逐图视觉审阅、验证真实 multi-capture、Windows、峰值内存或 L3 论文原图复现。预测双细胞不是真实标签；marker 非疾病推断。
