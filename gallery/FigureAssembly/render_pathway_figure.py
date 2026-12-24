"""按最终纸面尺寸绘制已有 pathway score，不重新计算单细胞分析。"""
import argparse
import hashlib
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--scores", required=True)
p.add_argument("--metadata", required=True)
p.add_argument("--out", required=True)
p.add_argument("--method", required=True)
p.add_argument("--label", required=True, help="数据来源和实验范围")
p.add_argument("--pathways", nargs=6, help="六个准确列名，默认前六列")
p.add_argument("--short-labels", nargs=6, help="六个显示缩写，顺序与 pathway 一致")
p.add_argument("--group-labels", help="可选 CSV: celltype,label; 必须覆盖全部分群")
args = p.parse_args()
out = Path(args.out)
out.mkdir(parents=True, exist_ok=True)

# 1. 输入检查：细胞 ID 必须完全一致。
scores = pd.read_csv(args.scores, dtype={"cell_id": str})
meta = pd.read_csv(args.metadata, dtype={"cell_id": str})
for table in (scores, meta):
    if "cell_id" not in table or table.cell_id.isna().any() or table.cell_id.duplicated().any():
        raise ValueError("cell_id 缺失或重复")
scores = scores.set_index("cell_id")
meta = meta.set_index("cell_id")
if set(scores.index) != set(meta.index) or not {"celltype", "x", "y"} <= set(meta.columns):
    raise ValueError("需要完全匹配的 cell_id 和 celltype,x,y")
meta = meta.loc[scores.index]
paths = args.pathways or list(scores.columns[:6])
if len(paths) != 6 or len(set(paths)) != 6 or not set(paths) <= set(scores.columns):
    raise ValueError("此固定版式需要六个不同 pathway")
scores = scores[paths].apply(pd.to_numeric, errors="raise")
xy = meta[["x", "y"]].apply(pd.to_numeric, errors="raise")
if not np.isfinite(scores.to_numpy()).all() or not np.isfinite(xy.to_numpy()).all() or meta.celltype.isna().any():
    raise ValueError("有缺失或非有限值")
groups = sorted(meta.celltype.astype(str).unique())
if not 2 <= len(groups) <= 8:
    raise ValueError("此固定版式支持 2–8 个分群，请先明确选择研究范围")
meta["celltype"] = meta.celltype.astype(str)
# 缩写只改变显示，不改变分析数据或分组。
path_alias = {
    "Glycolysis / Gluconeogenesis": "Glycolysis/GNG",
    "Citrate cycle (TCA cycle)": "TCA cycle",
    "Pentose phosphate pathway": "PPP",
    "Oxidative phosphorylation": "OXPHOS",
    "Fatty acid degradation": "FA degradation",
    "Steroid biosynthesis": "Steroid biosyn.",
}
group_alias = {
    "CD14+ Monocytes": "CD14+ Mono.",
    "FCGR3A+ Monocytes": "FCGR3A+ Mono.",
    "CD4 T cells": "CD4 T cells",
    "CD8 T cells": "CD8 T cells",
    "Dendritic cells": "DC",
    "Megakaryocytes": "Mega.",
}
pl = args.short_labels or [path_alias.get(x, x) for x in paths]
gl = [group_alias.get(x, x) for x in groups]
if args.group_labels:
    mapping = pd.read_csv(args.group_labels)
    if mapping.celltype.duplicated().any() or set(mapping.celltype) != set(groups):
        raise ValueError("分群显示映射需完整且唯一")
    gl = mapping.set_index("celltype").loc[groups, "label"].tolist()
for labels in (pl, gl):
    if any(not isinstance(x, str) or len(x) > 15 or not x.strip() for x in labels) or len(set(labels)) != len(labels):
        raise ValueError("请提供不重复、最长15字符的简短显示名")
pd.DataFrame({"pathway": paths, "label": pl}).to_csv(out/"pathway_labels.csv", index=False)
pd.DataFrame({"celltype": groups, "label": gl}).to_csv(out/"celltype_labels.csv", index=False)

# 2. 仅计算描述性绘图摘要：与单图 gallery 同口径。
means = scores.groupby(meta.celltype).mean().T[groups]
sd = means.std(axis=1, ddof=0)
z = means.sub(means.mean(axis=1), axis=0).div(sd.replace(0, np.nan), axis=0)
threshold = scores.median()
fraction = scores.gt(threshold, axis=1).groupby(meta.celltype).mean().T[groups]
corr = scores.corr(method="spearman")
means.to_csv(out/"celltype_mean_scores.csv")
z.to_csv(out/"celltype_mean_z.csv")
fraction.to_csv(out/"fraction_above_median.csv")
threshold.rename("threshold").to_csv(out/"dot_thresholds.csv")
corr.to_csv(out/"pathway_spearman.csv")
meta.celltype.value_counts().reindex(groups).rename("n_cells").to_csv(out/"celltype_counts.csv")

# 3. 直接按毫米指定组图位置，无 PDF 缩放。底部为 y=0。
W, H = 190, 280
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8,
                     "axes.titlesize": 9, "axes.labelsize": 8,
                     "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "legend.fontsize": 8, "pdf.fonttype": 42,
                     "axes.linewidth": .55, "xtick.major.width": .55,
                     "ytick.major.width": .55, "savefig.dpi": 600})
fig = plt.figure(figsize=(W/25.4, H/25.4), facecolor="white")
def panel(x, y, w, h):
    return fig.add_axes([x/W, y/H, w/W, h/H])
def heading(letter, title, x, y):
    fig.text(x/W, y/H, letter, fontsize=11, weight="bold", va="top")
    fig.text((x+6)/W, y/H, title, fontsize=9, weight="bold", va="top")
def grid_ticks(ax, xlabels, ylabels):
    ax.set_xticks(range(len(xlabels)), xlabels, rotation=55, ha="right", rotation_mode="anchor")
    ax.set_yticks(range(len(ylabels)), ylabels)
    ax.tick_params(length=0, pad=2)
    for s in ax.spines.values():
        s.set_visible(False)

# A. 分群平均分相对 z-score；每条 pathway 独立标准化。
heading("A", "Mean pathway scores", 4, 276)
ax = panel(34, 225, 52, 44)
lim = max(1., float(np.nanmax(np.abs(z.to_numpy()))) if z.notna().any().any() else 1.)
z_cmap = plt.get_cmap("RdBu_r").copy()
z_cmap.set_bad("#dddddd")
im = ax.imshow(z, cmap=z_cmap, norm=TwoSlopeNorm(vmin=-lim, vcenter=0, vmax=lim), aspect="auto")
grid_ticks(ax, gl, pl)
cb = fig.colorbar(im, cax=panel(88, 231, 2.3, 32), ticks=[-lim, 0, lim], format="%.1f")
cb.ax.set_title("z", fontsize=8)

# B. 细胞层级 Spearman 相关（常数 pathway 为 NA 灰色）。
heading("B", "Score correlations", 99, 276)
ax = panel(132, 225, 44, 44)
cmap = plt.get_cmap("RdBu_r").copy()
cmap.set_bad("#dddddd")
im = ax.imshow(corr, cmap=cmap, vmin=-1, vmax=1, aspect="equal")
grid_ticks(ax, pl, pl)
fig.colorbar(im, cax=panel(179, 231, 2.3, 32), ticks=[-1, 0, 1]).ax.set_title("rho", fontsize=8)

# C. 气泡颜色为 A 的 z；大小为严格高于全数据中位数的细胞比例。
heading("C", "Relative score and above-median fraction", 4, 202)
ax = panel(34, 151, 125, 43)
for i in range(6):
    ax.scatter(np.arange(len(groups)), np.repeat(i, len(groups)),
               s=100*fraction.iloc[i].to_numpy(), c=z.iloc[i].to_numpy(),
               cmap=z_cmap, vmin=-lim, vmax=lim, plotnonfinite=True, linewidths=.35, edgecolors="#555555")
ax.set_xlim(-.5, len(groups)-.5)
ax.set_ylim(5.5, -.5)
grid_ticks(ax, gl, pl)
ax.set_axisbelow(True)
ax.grid(color="#e3e3e3", linewidth=.4)
handles = [ax.scatter([], [], s=100*v, facecolors="white", edgecolors="#555555", linewidths=.6)
           for v in (.25, .5, 1.)]
legend_ax = panel(162, 151, 25, 43)
legend_ax.axis("off")
legend_ax.legend(handles, ["25%", "50%", "100%"], title="Fraction",
                 loc="upper left", frameon=False, fontsize=8, title_fontsize=8,
                 labelspacing=.8, borderaxespad=0)

# D. 前四条 pathway 映射到已有 UMAP；同一方法、共同绝对色标。
heading("D", "Existing embedding | shared score scale", 4, 128)
shown = paths[:4]
lo, hi = float(scores[shown].min().min()), float(scores[shown].max().max())
if hi == lo:
    # 常数分数没有梯度；仍保留合法色标范围。
    lo, hi = lo-.5, hi+.5
for i, name in enumerate(shown):
    ax = panel(6+42*i, 81, 38, 38)
    order = np.argsort(scores[name].to_numpy(), kind="stable")
    im = ax.scatter(xy.x.to_numpy()[order], xy.y.to_numpy()[order],
                    c=scores[name].to_numpy()[order], s=1.5, cmap="viridis",
                    vmin=lo, vmax=hi, linewidths=0, rasterized=True)
    ax.set_aspect("equal", adjustable="box")
    ax.set_title(pl[i], pad=2)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    if i == 0:
        ax.set_xlabel("UMAP 1", labelpad=1)
        ax.set_ylabel("UMAP 2", labelpad=1)
fig.colorbar(im, cax=panel(174, 86, 2.3, 29), ticks=[lo, (lo+hi)/2, hi], format="%.2g")

# E. 同四条 pathway 分布；每个小面板独立 y 轴，细胞不是生物学重复。
heading("E", "Cell-level score distributions (descriptive)", 4, 73)
colors = ["#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377", "#BBBBBB", "#886633"]
for i, name in enumerate(shown):
    ax = panel(15+44*i, 32, 36, 31)
    for j, group in enumerate(groups):
        v = scores.loc[meta.celltype == group, name].to_numpy()
        if len(v)>1 and np.ptp(v)>0:
            parts = ax.violinplot(v, positions=[j], widths=.80, showextrema=False)
            for body in parts["bodies"]:
                body.set_facecolor(colors[j]); body.set_edgecolor(colors[j]); body.set_alpha(.80)
        ax.plot([j-.18, j+.18], [np.median(v)]*2, color="#333333", lw=.7)
    ax.set_xlim(-.55, len(groups)-.45)
    ax.set_xticks(range(len(groups)), gl, rotation=90, ha="center")
    ax.tick_params(axis="x", length=0, pad=2)
    ax.tick_params(axis="y", length=2, pad=2)
    ax.yaxis.set_major_locator(plt.MaxNLocator(3))
    ax.set_title(pl[i], pad=2)
    ax.spines[["top", "right"]].set_visible(False)
    if i==0:
        ax.set_ylabel(f"{args.method} score")

fig.text(4/W, 3/H, args.label+" | "+args.method+" | descriptive; no inference", fontsize=7)
fig.savefig(out/"Figure_Combined.pdf", dpi=600)
fig.savefig(out/"Figure_Combined.png", dpi=300)
plt.close(fig)
manifest = {"page_mm": [W, H], "method": args.method, "label": args.label,
            "n_cells": len(scores), "pathways": paths, "celltypes": groups,
            "embedding_scale": [lo, hi], "dot_threshold": "strictly greater than dataset median",
            "scores_sha256": hashlib.sha256(Path(args.scores).read_bytes()).hexdigest(),
            "metadata_sha256": hashlib.sha256(Path(args.metadata).read_bytes()).hexdigest(),
            "notes": "Constant group means: z undefined (gray); constant scores: correlation undefined (gray). No analysis rerun; A-C descriptive summaries; D rasterized points at 600dpi, text vector; E separate y axes."}
(out/"render_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
