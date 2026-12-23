# CellChat 原生六类图：仅用已完成的单组 CellChat 对象。
# 官方 V2 当前教程： https://github.com/jinworks/CellChat/blob/main/tutorial/CellChat-vignette.Rmd
# 本脚本是独立的原生 API 调用示例，尚未在本地 R 环境实跑。
# 不是 6 种同类图形，也不是原论文源码。V1 与合并对象暂不支持。
library(CellChat)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)

# 1. 参数：修改为你的真实数据。先运行到 pathways / groups 查看可用名称。
input_file <- "data/cellchat.rds"
output_dir <- "results/cellchat_native"
pathway <- "CCL"
focal <- "Microglia"
pathways_heatmap <- NULL # NULL 为全部通路；过多时填写选定的通路
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
cc <- readRDS(input_file)
stopifnot(inherits(cc, "CellChat"), is.factor(cc@idents))
groups <- levels(cc@idents)
pathways <- cc@netP$pathways
print(groups)
print(pathways)
stopifnot(focal %in% groups, pathway %in% pathways,
          !is.null(cc@net$count), !is.null(cc@net$weight),
          identical(rownames(cc@net$count), colnames(cc@net$count)),
          identical(rownames(cc@net$count), groups))
if (length(cc@netP$centr) == 0) {
  stop("对象未保存 centrality。请在原分析环境完成 netAnalysis_computeCentrality 后再保存。")
}
if (!is.null(pathways_heatmap)) stopifnot(all(pathways_heatmap %in% pathways))
group_size <- as.numeric(table(cc@idents)[groups])

# 2. 全局发送/接收散点。使用 CellChat 自己的 centrality 定义。
p <- netAnalysis_signalingRole_scatter(cc, label.size=3)
ggsave(file.path(output_dir, "C01_signaling_roles.pdf"), p, width=6, height=5)

# 3. 全局数量与强度圆形网络。两张图权重不同，不能跨图比较边宽。
pdf(file.path(output_dir, "C02_circle_count.pdf"), width=7, height=7)
netVisual_circle(cc@net$count, vertex.weight=group_size, weight.scale=TRUE,
                 label.edge=FALSE, title.name="Number of interactions")
dev.off()
pdf(file.path(output_dir, "C02_circle_weight.pdf"), width=7, height=7)
netVisual_circle(cc@net$weight, vertex.weight=group_size, weight.scale=TRUE,
                 label.edge=FALSE, title.name="Interaction strength")
dev.off()

# 4. 通路级发送与接收热图。相对强度行缩放，非原始 probability。
h_out <- netAnalysis_signalingRole_heatmap(cc, signaling=pathways_heatmap,
                                           pattern="outgoing", color.heatmap="BuGn")
h_in <- netAnalysis_signalingRole_heatmap(cc, signaling=pathways_heatmap,
                                          pattern="incoming", color.heatmap="BuGn")
pdf(file.path(output_dir, "C03_signaling_heatmaps.pdf"), width=14, height=8)
ComplexHeatmap::draw(h_out + h_in, merge_legends=TRUE)
dev.off()

# 5. 指定通路的 LR 贡献图。这里是 CellChat 原生定义。
p <- netAnalysis_contribution(cc, signaling=pathway)
ggsave(file.path(output_dir, "C04_LR_contribution.pdf"), p, width=6, height=5)

# 6. 指定通路的弦图。方向与边宽由官方函数编码。
pdf(file.path(output_dir, "C05_pathway_chord.pdf"), width=8, height=8)
circlize::circos.clear()
netVisual_aggregate(cc, signaling=pathway, layout="chord")
circlize::circos.clear()
dev.off()

# 7. 焦点发送 / 接收 LR 气泡图。没有显著相互作用的方向，请跳过对应章节。
# 原生 bubble 按每张图映射颜色，不可直接比较两张图的绝对颜色。
p_out <- netVisual_bubble(cc, sources.use=focal, signaling=pathway,
                          remove.isolate=TRUE)
ggsave(file.path(output_dir, "C06_outgoing_bubble.pdf"), p_out, width=9, height=5)
p_in <- netVisual_bubble(cc, targets.use=focal, signaling=pathway,
                         remove.isolate=TRUE)
ggsave(file.path(output_dir, "C06_incoming_bubble.pdf"), p_in, width=9, height=5)

# 8. 保留原生网络矩阵及 LR 源数据。RDS 不重复保存。
write.csv(cc@net$count, file.path(output_dir, "source_count.csv"))
write.csv(cc@net$weight, file.path(output_dir, "source_weight.csv"))
write.csv(subsetCommunication(cc, slot.name="net"),
          file.path(output_dir, "source_LR.csv"), row.names=FALSE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
