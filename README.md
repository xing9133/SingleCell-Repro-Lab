# SingleCell-Repro-Lab

面向临床及基础医学科研人员的单细胞论文分析复现与标准化脚本库。

**目标：让研究者看得懂、改得动、跑得通、查得到结果来源。** 本项目不追求全自动论文生成，也不代替科研判断。

## 使用方式
1. 在 [参考源码索引](references/REPOSITORY_INDEX.md) 中寻找论文配套代码或官方教程。
2. 选择与参考论文及本地环境相符的 R 或 Python 流程。
3. 在 RStudio、Jupyter 或终端中分段运行；按数据分布手动调整参数。
4. 检查输出、保存中间对象及实际环境版本。不要因结果不符合假说而调参。
5. 每个论文案例以 Figure/Panel 为单位记录输入、分析方法、输出和差异。

当前状态：**Stage 2.1 V4 PBMC3k L2 自动验收已通过；Stage 2.2 V5 初版及独立测试已建立，待实跑。** 两版均为一份带中文章节的主脚本，默认仅一个最终 RDS。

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
