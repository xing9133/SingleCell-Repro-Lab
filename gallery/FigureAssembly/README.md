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
