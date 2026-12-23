# 环境管理

R/Seurat V4、R/Seurat V5、Python/Scanpy 和未来专项环境各自隔离；不自动升级用户已有环境。
- R 记录 R 解释器、系统依赖、sessionInfo()、包来源与实际版本；可使用独立 renv.lock，注意 renv 本身不锁定 R 解释器。
- Python 记录解释器、操作系统、pip/conda 依赖锁和关键数据库版本。
- 正式脚本与安装脚本分离，用户可在现有兼容环境执行。
- 数据交换须核对 counts 与 normalized layer、细胞与基因标识、metadata 及稀疏性；不盲目跨版本加载对象。
- GitHub Actions 独立测试环境不得以 Linux 测试通过推断 Windows 一定兼容。

当前未生成依赖锁文件：待真实测试选定兼容组合后记录，避免虚构已测试版本。
