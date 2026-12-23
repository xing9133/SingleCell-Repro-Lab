# SingleCell-Repro-Lab

面向临床及基础医学科研人员的单细胞论文分析和复杂 Figure 可视化复现脚本库。

**目标：让研究者看得懂、改得动、跑得通、查得到结果来源。** 本项目不追求全自动论文生成，也不代替科研判断。

## 使用方式
1. 在 [参考源码索引](references/REPOSITORY_INDEX.md) 中寻找论文配套代码或官方教程。
2. 选择与参考论文及本地环境相符的 R 或 Python 流程。
3. 在 RStudio、Jupyter 或终端中分段运行；按数据分布手动调整参数。
4. 检查输出、保存中间对象及实际环境版本。不要因结果不符合假说而调参。
5. 每个论文案例以 Figure/Panel 为单位记录输入、分析方法、输出和差异。

当前状态：**V4 和 V5 PBMC3k L2 自动验收均已通过。** 两版均为一份带中文章节的主脚本，默认仅一个最终 RDS。

## 重点：论文可视化专题库
已经完成常规分析时，直接使用现有分析对象或导出表格，按论文 Figure/Panel 学习和绘制复杂图形。优先查作者源码与官方绘图方法，避免重复计算。

- [专题 01：Marker Atlas 多注释双热图、气泡矩阵、组合图](scripts/R/Visualization/README.md)（[真实 PBMC3k CI 已通过](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51359321651)）

## Stage 3：成熟绘图风格库

- [绘图风格总目录](gallery/README.md)：用可靠公开来源与实际预览替代盲式整图复现。
- [UMAP 六种布局](gallery/UMAP/README.md)：已有 2,602 个 PBMC3k 细胞坐标实跑，分组标签为人工演示；六种图已人工查看。
- [CellChat 官方原生图入口](gallery/CellChat/README.md)：六类图的原生 API 草案，待 R 环境实跑。

## 目录
- [AGENTS.md](AGENTS.md)：Codex 工作约束
- [CODING_STANDARD.md](CODING_STANDARD.md)：R/Python 科研脚本规范
- [references/](references/REPOSITORY_INDEX.md)：原始论文与工具候选参考
- [scripts/](scripts/README.md)：正式脚本；[Seurat V4](scripts/R/Seurat_V4/README.md)、[Seurat V5](scripts/R/Seurat_V5/README.md)
- [paper_cases/](paper_cases/CASE_TEMPLATE.md)：逐图复现记录模板
- [environments/](environments/README.md)：多版本环境策略
- [tests/](tests/ACCEPTANCE.md)：真实数据验收规范
- [ROADMAP.md](ROADMAP.md)：阶段及完成条件

## 范围和原则
R 与 Python 平等支持；优先沿用论文作者实际使用的方法，结合计算资源选择 Seurat、Scanpy 或专项工具。本地手动调参是正常流程，不设计自动寻优、GUI 或 EXE。

本项目的原创代码适用 MIT License。第三方代码、数据、模型及数据库须另行审查许可证和使用条件。公开仓库禁止上传患者信息、未发表科研数据、候选机制或凭据；.gitignore 仅是辅助措施，不等于隐私保护。

- [逐张 Figure 复现卡](paper_cases/FIGURE_VISUALIZATION_TEMPLATE.md)

## 整张论文 Figure 案例
- [Case001：髓系细胞 Figure 2 A–L](paper_cases/Case001_Myeloid_Figure/README.md) — 一份脚本、12 张子图、整图与 source data；[真实 PBMC3k 表达 + 明确人工渲染夹具 CI 已通过](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51362677896)。参见 [验收记录](paper_cases/Case001_VALIDATION.md)。

- [Case002：CellChat Figure 5 A–F 定向通讯](paper_cases/Case002_CellChat_Figure/README.md) — 已添加源码与人工通讯渲染 CI，结果待验收；正式 RDS 及疾病数据迁移待验证。

Case001 视觉 V2：[渲染验收通过](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51367044383)；已人工查看整图，结构更接近参考，仍有差异，见 [视觉验收记录](paper_cases/Case001_VISUAL_REVIEW.md)。
