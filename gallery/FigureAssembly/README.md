# Stage 3.12.1 | 矢量 PDF 复杂 Figure 组图原型

目的：已有分析结果生成的 PDF，按照明确物理尺寸手动布局；不重新跑分析、不裁掉图例、不重画数据、不将矢量 PDF 栅格化。并非新建 GUI 或取代 image-layout；需要手动精修时仍可使用 Illustrator 或 image-layout。

## 使用

Python 3.11+，独立环境安装 pypdf、reportlab。将本地 PDF 放在一个目录（每个仅一页），编辑示例 JSON 中的 page_mm、panel 文件名、rect_mm=[左,上,宽,高]（毫米）、panel label。每个 panel 自带顶部标签留白。图按完整 CropBox 等比例缩放、顶对齐，保留已有色标、注释及文字；若源 PDF 自身包含栅格图层，该图层仍为栅格。

```bash
python assemble_figure.py --layout pbmc_pathway_example.json --input-dir my_pdf_panels --out my_figure
```

输出 Figure_Combined.pdf 和 assembly_manifest.json（来源文件名、SHA256、物理尺寸和缩放比例）。源码无法判断每个输入的生物学可比性：必须人为确认同数据、同统计口径、共享色标/分组配色，不能将不同来源混作同一实验。重复标签、越界、panel 框重叠、非 PDF、多页输入会报错。

## 首批实际布局模板

- [pbmc_pathway_example.json](pbmc_pathway_example.json)：使用 Stage 3.11 [CI artifact](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51580608349/artifacts/17765277613) 中的 ucell/ 五张 PDF，展示同一 PBMC3k UCell 数据的热图、相关、气泡矩阵、UMAP、分布。
- [paul15_example.json](paul15_example.json)：使用 Stage 3.10 [CI artifact](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51578330021/artifacts/17763883589) 中 public/ 七张 PDF，实际 Paul15 常规 WGCNA；不误称原生 hdWGCNA。

两个本地真实组图已渲染检查，源 PDF 文字可提取，数值不改动。独立 synthetic vector fixture 的来源文字、页宽、等比例和重叠拒绝检查通过。实际排版仅为原型：190×285 mm 的 PDF 文字审查发现 UCell 示例最小/中位可提取文本约 3.29/4.33 pt，Paul15 约 2.63/5.07 pt（包括页脚）。子图缩小后部分正文也偏小，不能作为投稿终稿。下一步优先按最终实际面板尺寸重绘子图并统一字号（目标期刊为准），而非靠拼图时缩放或放大位图。manifest 缩放警告为经验提醒，不能代替真正字体与期刊规范验收。


## Stage 3.12.2 | 按最终物理尺寸重绘（不是缩放）

新版脚本仅需要现成 pathway score 表和现成 UMAP/分群表，不需要 Seurat 对象或重新运行 UCell。固定 190 × 280 mm；A–E 五个 panel，字号按最终 PDF 设置：正文、轴标签 8 pt，面板标题 9 pt，面板字母 11 pt，数据来源注记 7 pt。该数值为项目内部可读性验收目标，投稿时应核对目标期刊规格。

```bash
python render_pathway_figure.py --scores scores.csv --metadata metadata.csv --out final_figure --method UCell --label "Dataset and study context"
python audit_figure_pdf.py final_figure/Figure_Combined.pdf --out final_figure/typography_audit.json
```

Python 环境：numpy、pandas、matplotlib、PyMuPDF（仅 PDF 审查）。输入 score CSV: cell_id + 六列 pathway；meta CSV: cell_id,celltype,x,y。2–8 个细胞类型。可用 --pathways 指定六个准确原始列名、--short-labels 指定六个唯一短标签、--group-labels 提供 celltype,label CSV。默认前四条用于 D/E；显示缩写映射自动保存，不改变原始分组。更大分群数或不同目标期刊尺寸需改版式而非缩字。

- A 平均得分行 z；B 细胞-level Spearman；C 与 A 同色标、气泡面积为严格高于全数据中位数的细胞比例（不是激活率）；D 使用现成 UMAP，四条 pathway 共用同方法的原始得分色标；E 单细胞分布，独立 y 轴。常数 z/相关为 NA，不补造数值。
- 输出矢量 PDF（仅 D 点云栅格化 600 dpi，文字和其余图层仍为矢量）、300 dpi PNG、汇总 source data、缩写表及输入 SHA256。
- 本地 synthetic 测试包含乱序 cell_id、负值、常数 pathway、缺失 ID 拒绝、均值及比例核验；PDF 190×280 mm，121 段可提取文字，最小/中位 7/8 pt，无越界文字。新版本真实 PBMC3k UCell 自动验收见 [Actions](https://github.com/xing9133/SingleCell-Repro-Lab/actions/workflows/gallery-pathways.yml)，以实际 CI 结论及人工视觉检查为准。
- PDF 审查只验证可提取文字、字号、页面大小、文字边界；不自动证明无重叠、不保证期刊接受，不应将示例的单细胞描述统计解释为疾病比较。
