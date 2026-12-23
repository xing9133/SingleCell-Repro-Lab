"""已有 UMAP 坐标的六种论文绘图布局；不运行 Seurat/Scanpy。
输入: CSV (cell_id,x,y,cluster,group)，一行一个细胞。
输出: 每种风格 PDF + PNG、统一色板、实际输入数据、版本记录。
参考公开 Seurat DimPlot、scCustomize 的高亮/分面示例和 SciPy KDE。
本文件是原创 matplotlib 实现，不含第三方付费代码。
"""
from pathlib import Path
import os
import math
import platform
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from scipy import __version__ as scipy_version
from scipy.stats import gaussian_kde

# 1. 手动参数：按自己的数据修改；环境变量仅供 CI / 批处理使用。
input_csv = Path(os.getenv("UMAP_INPUT", "data/umap.csv"))
out = Path(os.getenv("UMAP_OUTPUT", "results/umap_gallery"))
focus = os.getenv("UMAP_FOCUS", "0")  # 更换为你的细胞群名称
point_size = 5                        # matplotlib 面积，单位 pt²
font_size = 9
dpi = 300
density_bandwidth = "scott"
# 正式数据保持空白。测试时填写数据来源及人工分组说明。
test_label = os.getenv("UMAP_TEST_LABEL", "")
# 按实际分群顺序修改，None 使用元数据第一次出现的顺序。
cluster_order = None
group_order = None
palette = ["#3977A7", "#E58B3B", "#429B76", "#9A6BB2", "#D35D6E",
           "#70A9BB", "#B8A14A", "#806B56", "#BA80A2", "#647886",
           "#A6BD63", "#5D57A2", "#C85E35", "#389D9A", "#D1A0CB",
           "#A48B26", "#7D9BC7", "#A84C72", "#ACA593", "#246B64"]
out.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": font_size, "font.family": "DejaVu Sans",
                     "pdf.fonttype": 42, "axes.spines.top": False,
                     "axes.spines.right": False})

# 2. 读取、检查并固定坐标和色板。所有图共享同一批细胞和坐标范围。
d = pd.read_csv(input_csv, dtype={"cell_id": str, "cluster": str, "group": str})
required = ["cell_id", "x", "y", "cluster", "group"]
if not set(required).issubset(d.columns):
    raise ValueError(f"需要列: {required}")
d = d[required].copy()
if d.empty or d.isna().any().any() or d.cell_id.duplicated().any():
    raise ValueError("输入有空值、重复细胞 ID 或没有细胞")
d[["x", "y"]] = d[["x", "y"]].apply(pd.to_numeric, errors="raise")
if not np.isfinite(d[["x", "y"]].to_numpy()).all():
    raise ValueError("坐标必须为有限数值")
clusters = list(d.cluster.unique()) if cluster_order is None else cluster_order
groups = list(d.group.unique()) if group_order is None else group_order
if set(clusters) != set(d.cluster) or len(clusters) != len(set(clusters)):
    raise ValueError("cluster_order 必须一次列出所有群")
if set(groups) != set(d.group) or len(groups) != len(set(groups)):
    raise ValueError("group_order 必须一次列出所有组")
if focus not in clusters:
    raise ValueError(f"focus 不存在。可用分群: {clusters}")
if len(clusters) > len(palette):
    raise ValueError("请扩充 palette，每个细胞群须有唯一颜色")
colors = dict(zip(clusters, palette))
xmin, xmax = d.x.min(), d.x.max()
ymin, ymax = d.y.min(), d.y.max()
pad = 0.08 * max(xmax - xmin, ymax - ymin)
if pad == 0:
    raise ValueError("UMAP 坐标没有跨度")
xlim = (xmin - pad, xmax + pad)
ylim = (ymin - pad, ymax + pad)

# 统一的坐标和保存函数；下方六种图各自独立、可逐段修改。
def format_axes(ax):
    ax.set(xlim=xlim, ylim=ylim, xlabel="UMAP 1", ylabel="UMAP 2", aspect="equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines[["left", "bottom"]].set_linewidth(0.7)

def save(fig, name):
    if test_label:
        fig.suptitle(test_label, fontsize=8, color="#A33C3C")
    fig.savefig(out / f"{name}.pdf", bbox_inches="tight", dpi=dpi)
    fig.savefig(out / f"{name}.png", bbox_inches="tight", dpi=dpi)
    plt.close(fig)

# 3. U01 经典分类散点：颜色代表细胞群，右图例。
fig, ax = plt.subplots(figsize=(5.5, 4.3), layout="constrained")
for c in clusters:
    s = d[d.cluster == c]
    ax.scatter(s.x, s.y, s=point_size, color=colors[c], label=c, linewidths=0, rasterized=True)
format_axes(ax)
ax.legend(title="Cluster", loc="center left", bbox_to_anchor=(1, .5),
          frameon=False, markerscale=2, ncol=1)
save(fig, "U01_classic")

# 4. U02 群内标签：同样的细胞和颜色；标签位于群坐标中位数。
fig, ax = plt.subplots(figsize=(5.0, 4.3), layout="constrained")
ax.scatter(d.x, d.y, c=d.cluster.map(colors), s=point_size, linewidths=0, rasterized=True)
for c in clusters:
    s = d[d.cluster == c]
    ax.text(s.x.median(), s.y.median(), c, ha="center", va="center",
            weight="bold", fontsize=font_size,
            path_effects=[pe.withStroke(linewidth=2.5, foreground="white")])
format_axes(ax)
save(fig, "U02_direct_labels")

# 5. U03 按 condition 分面，共享色板和坐标；不重新计算 UMAP。
ncol = min(3, len(groups))
nrow = math.ceil(len(groups) / ncol)
fig, axes = plt.subplots(nrow, ncol, figsize=(3.5*ncol + 1.0, 3.2*nrow),
                         squeeze=False, layout="constrained")
for g, ax in zip(groups, axes.flat):
    s = d[d.group == g]
    for c in clusters:
        t = s[s.cluster == c]
        ax.scatter(t.x, t.y, s=point_size, color=colors[c], label=c,
                   linewidths=0, rasterized=True)
    ax.set_title(f"{g}  (n={len(s):,})")
    format_axes(ax)
for ax in list(axes.flat)[len(groups):]:
    ax.set_visible(False)
axes.flat[len(groups)-1].legend(title="Cluster", frameon=False,
        loc="center left", bbox_to_anchor=(1, .5), markerscale=2)
save(fig, "U03_condition_facets")

# 6. U04 焦点群高亮：灰色表示全部其他群，不表示表达阴性。
fig, ax = plt.subplots(figsize=(5.5, 4.3), layout="constrained")
other = d[d.cluster != focus]
s = d[d.cluster == focus]
ax.scatter(other.x, other.y, s=point_size, color="#D2D5DA", linewidths=0,
           rasterized=True, label="Other clusters")
ax.scatter(s.x, s.y, s=point_size*1.25, color=colors[focus], linewidths=0,
           rasterized=True, label=f"{focus} (n={len(s):,})")
format_axes(ax)
ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1,.5), markerscale=2)
save(fig, "U04_focus")

# 7. U05 一群一面板：灰色背景为所有其他群，同一范围便于比较空间位置。
ncol = min(3, len(clusters))
nrow = math.ceil(len(clusters) / ncol)
fig, axes = plt.subplots(nrow, ncol, figsize=(3.1*ncol, 2.8*nrow),
                         squeeze=False, layout="constrained")
for c, ax in zip(clusters, axes.flat):
    other = d[d.cluster != c]
    s = d[d.cluster == c]
    ax.scatter(other.x, other.y, s=point_size*.7, color="#DFE1E4", linewidths=0, rasterized=True)
    ax.scatter(s.x, s.y, s=point_size, color=colors[c], linewidths=0, rasterized=True)
    ax.set_title(f"{c}  (n={len(s):,})", color=colors[c], weight="bold")
    format_axes(ax)
for ax in list(axes.flat)[len(clusters):]:
    ax.set_visible(False)
save(fig, "U05_cluster_facets")

# 8. U06 群密度轮廓 + 实际散点：轮廓为群内 KDE 峰值的 20、50、80%。
# 属于描述性图，不是统计显著性、群边界或真实组织密度。
# 不用 KDE 替换任何原始点；稀疏/共线群只展示散点，并记录未计算原因。
fig, ax = plt.subplots(figsize=(5.8, 4.6), layout="constrained")
gx, gy = np.meshgrid(np.linspace(*xlim, 100), np.linspace(*ylim, 100))
grid = np.vstack([gx.ravel(), gy.ravel()])
density_status = []
for c in clusters:
    s = d[d.cluster == c]
    ax.scatter(s.x, s.y, s=point_size*.55, color=colors[c], alpha=.35,
               linewidths=0, rasterized=True, label=c)
    xy = s[["x", "y"]].to_numpy().T
    if len(s) < 10 or np.linalg.matrix_rank(xy - xy.mean(axis=1, keepdims=True)) < 2:
        density_status.append((c, len(s), "skipped: <10 cells or rank deficient"))
        continue
    z = gaussian_kde(xy, bw_method=density_bandwidth)(grid).reshape(gx.shape)
    ax.contour(gx, gy, z/z.max(), levels=[.2,.5,.8], colors=[colors[c]], linewidths=.7)
    density_status.append((c, len(s), "plotted"))
format_axes(ax)
ax.set_title("Within-cluster density contours")
ax.legend(title="Cluster", loc="center left", bbox_to_anchor=(1,.5),
          frameon=False, markerscale=2)
save(fig, "U06_density_contours")

# 9. 记录 source data、每群颜色和版本。无需另存大型 RDS/H5AD。
d.to_csv(out / "source_cells.csv", index=False)
pd.DataFrame({"cluster": clusters, "color": [colors[c] for c in clusters]}).to_csv(out / "palette.csv", index=False)
pd.DataFrame(density_status, columns=["cluster","n_cells","status"]).to_csv(out / "density_status.csv", index=False)
(out / "versions.txt").write_text(
    f"Python {platform.python_version()}\nmatplotlib {matplotlib.__version__}\n"
    f"pandas {pd.__version__}\nnumpy {np.__version__}\nscipy {scipy_version}\n"
    f"point_size={point_size}; focus={focus}; density_bandwidth={density_bandwidth}; "
    f"dpi={dpi}; test_label={test_label}\n", encoding="utf-8")
print("6 styles exported:", out)
