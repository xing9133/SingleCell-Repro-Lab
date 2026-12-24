# Stage 3.13 | CellPhoneDB 绘图（首批 7 类）

不重复执行通讯推断，不要求读入完整单细胞矩阵。使用 statistical_analysis 的原生 means、pvalues 表（CSV/TSV），按 interaction ID 对齐。不是 CellChat communication probability；不是 DEG mode 的 relevant_interactions 文件。

## 参考与公开数据
- 官方 [CellPhoneDB v5 protocol](https://doi.org/10.1038/s41596-024-01137-1)；[官方输出定义](https://cellphonedb.readthedocs.io/en/stable/RESULTS-DOCUMENTATION.html)；[ktplots heatmap](https://zktuong.github.io/ktplots/reference/plot_cpdb_heatmap.html)；[ktplotspy tutorial](https://ktplotspy.readthedocs.io/en/stable/notebooks/tutorial.html)。
- 固定公开示例 [ktplotspy commit fa19d6016bcba7799d9aceaf8fb329aff1af6421](https://github.com/zktuong/ktplotspy/tree/fa19d6016bcba7799d9aceaf8fb329aff1af6421/data/out)，源文件 means.txt、pvalues.txt。源仓库 MIT 代码许可；示例为 Stewart et al. 2019 肾免疫图谱演示，原始 accession 未核实，数据不重新上传。直接下载公开文件用于验证，非自行从 counts 推断，也未核实生成示例的 CPDB 具体版本。
- 图形为对官方热图/气泡图范式的独立可读实现；排名、双列网络、覆盖数等为本项目基于原始输出开发的描述图。未将其称为原作者实际图或直接调用 ktplots。

## 独立运行
Python 3.10+；numpy、pandas、matplotlib。安装环境与本脚本分开。

```bash
python cellphonedb_gallery.py --means means.txt --pvalues pvalues.txt --out figures --label "Study and condition" --alpha 0.05
```

可加入 --celltypes "B cell" "CD4T cell" "NK cell"、--pair "B cell|CD4T cell"、--interactions 后接原始 ID、--top-pairs 8、--top-interactions 12。处理原生非日期/带日期文件名均可，传实际路径即可。默认按显著组合数选择显示条目；用于探索而不是选择显著结果来支持预设假说。

## 7 类独立图
- C01 细胞组合显著互作数热图；无对称合并。
- C02 气泡矩阵：颜色是原始 mean，大小是截断显示的 -log10(p)，红圈为显著且 mean>0。
- C03 显著互作均值热图，其余灰色。
- C04 细胞组合互作计数排序条形图。
- C05 Partner A / Partner B 双列网络；边宽与显著互作数相关，只绘最大15个非零组合；A/B 不一定是发送/接收方向。
- C06 重点组合 mean 与 permutation p 散点；p=0 或小于显示下限均截断，仅显示。
- C07 互作在所选细胞组合中的覆盖数棒棒糖图（不是 condition 差异）。

每张图单独保存 PDF/300 dpi PNG，附绘图源表、实际选择、阈值与输入 SHA256。默认 p<0.05 且 mean>0；CellPhoneDB 输出为置换检验 p 值，不能当作调整后 p 值或疾病差异检验；均值不等于通讯概率，预测不等于实验证实。保留原始复合物名称，绝不将 A/B 默认标为 ligand/receptor。NA 不作为证据。

## 测试记录
本地 Python 3.12.16、pandas 2.2.3、Matplotlib 3.10.8 实际运行 837 interactions × 144 cell-pairs（12 细胞类型），七张 PDF/PNG 输出并逐图预览。独立测试与输入表核查实际计数、重点组合的原始 mean/p 值一致；固定数据下载与真实结果 GitHub [CI 复验通过](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51612402033)；[7 张独立 PDF/PNG artifact](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51612402033/artifacts/17779255946)（保留7天）。暂未测试原生 CPDB v5 新列、DEG mode、interaction_scores、CellSign、不同日期版本或组间正式比较。后续为同一类型增加 5–7 种可选择风格，并以 v5 作者真实案例补充原生弦图（必须处理 deconvoluted 和明确方向）。
