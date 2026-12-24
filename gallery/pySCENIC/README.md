# Stage 3.9 | SCENIC / pySCENIC 可视化

单个 Python 脚本 [scenic_gallery.py](scenic_gallery.py)，复用已经得到的 AUC，不再运行 GRNBoost2、cisTarget 或 AUCell。输出 PDF + PNG + 作图源数据；用户自行指定目标细胞、regulon、主题与尺寸。这里是七种不同分析图，不是每种图均有七套风格。

## 本地使用
在已有 Python 环境中按需安装 numpy、pandas、scipy、matplotlib；读取 loom 额外需要 h5py。不要覆盖已有 pySCENIC 环境，建议独立绘图环境。

```bash
python scenic_gallery.py --auc scenic_auc.csv --metadata metadata.csv --out scenic_figures --focus Microglia --regulons "Fosl1(+)" "Spi1(+)" "Irf8(+)"
```

也支持 `--auc scenic.loom`（正式结构化 RegulonsAUC/CellID；如有 Regulons/Gene 则提取 membership），或使用 `--edges edges.csv`。regulon 名称以实际文件为准，示例不是预设目标。CSV AUC：首列 cell_id，其他为原始 AUC，细胞行、regulon 列；metadata 同样有 cell_id 和 celltype；可选 x/y（既有坐标）、sample（真实生物学重复）、condition；edges 为 regulon,target 两列。严格按 ID 对齐。缺少 optional 输入则明确跳过对应图；不猜测细胞类型、坐标、样本或 targets。输出必须是新空目录。--embedding-label 可注明坐标来源。--label 用于演示或来源标注。

| 编号 | 图形 | 实际编码 |
|---|---|---|
| S01 | 活性热图 | 细胞类型平均 AUC 的行 z-score，色标 ±2，常数为灰色 |
| S02 | RSS 排名 | pySCENIC 连续 AUC 的 Jensen–Shannon distance，1-distance；全零为 NA |
| S03 | 活性坐标分面 | 已有坐标，多个 regulon 共享绝对 AUC 颜色尺度 |
| S04 | 活性点阵 | 点面积为平均 AUC，不是阳性比例；颜色行 z-score |
| S05 | 活性相关热图 | 细胞层面 Pearson r，平均链接层次排序，常数排除 |
| S06 | TF/regulon–target membership | 预测成员关系，每个已选 regulon 显示前10个按名称排序的 targets，而不是最强结合；完整表本地保存 |
| S07 | 分组样本点图 | 按指定细胞类型先求每个真实样本平均 AUC；不做细胞级显著性检验 |

## 公开来源与验收
- pySCENIC 官方 [RSS 源码（固定 commit）](https://github.com/aertslab/pySCENIC/blob/06bafba412792f6efa5a552a23bb221cc3bdea1b/src/pyscenic/rss.py)，公式来源 DOI [10.1016/j.celrep.2018.10.045](https://doi.org/10.1016/j.celrep.2018.10.045)。本脚本独立实现公式，非复制作者绘图。
- [scFunctions SCENIC 教程及 E14.5 胚胎心脏数据（固定 commit）](https://github.com/FloWuenne/scFunctions/blob/07c34da4db10d63d8123b21685d8974f98740948/Tutorials/process_SCENIC.md)：数据路径 example_data/regulonAUC_subset.Rds 和 metadata_sub.Rds，作者注明 Wuennemann et al. 数据。教程的示例 RSS 使用二值 regulon；本脚本连续 AUC RSS 严格按 pySCENIC 公式，不期待数值一致。论文 DOI、原始 accession 和数据再分发许可尚未独立确认；不提交原始文件。 
- 公开数据测试仅 S01–S05，验证用 AUC 空间 UMAP，不是 RNA 表达 UMAP。真实 disease condition / membership 缺失，S06–S07 用独立人工 fixture 验证，绝不作为生物学结果；loom 内部结构仅人工格式测试。
- 本地 Python 运行人工 CSV：7 图 PDF/PNG，RSS、均值、相关、样本聚合检查通过；视觉 montage 已检查。真实公开 E14.5 AUC（1490 细胞、301 regulon）S01–S05 和独立人工 CSV/loom 复测通过（[CI 51577201594](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51577201594)）；长标签与页脚重叠修复后再次通过并检查（[CI 51577581010](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51577581010)，[artifact](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51577581010/artifacts/17763448898)）。真实 loom 和用户数据未验证。没有用付费资料或私有索引。
