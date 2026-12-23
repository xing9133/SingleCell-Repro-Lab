# N01–N06 网络图
使用已完成推断的单条件 CellChat V2 RDS。修改 Network_gallery.R 顶部 input、focal、pathway、out。无需重新推断或安装软件。
N01 计数、N02 强度，量纲不同；N03/N04 与 N02 共用最大边权及节点大小。N05/N06 为指定通路，不能与全局边宽直接比较。无边或通路不存在时跳过对应图，不补造通讯。自环保留。输出 PDF、PNG、原始矩阵和通路表。
参考 https://github.com/jinworks/CellChat 及 https://github.com/jinworks/CellChat/blob/main/tutorial/CellChat-vignette.Rmd
验收计划：官方公开数据真实推断对象，核对矩阵、发送/接收掩码、缺失通路及零边，逐张检查弦图与层级图。当前未运行，不标记通过。单条件结果不能替代多条件独立推断。付费资料未上传。
