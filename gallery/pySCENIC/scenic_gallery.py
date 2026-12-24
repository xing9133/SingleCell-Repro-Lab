"""从已有 SCENIC 活性结果出图，不重新推断 GRN。
输入 AUC：第一列 cell_id，其余列为 regulon。metadata：cell_id, celltype，
可选 x, y (既有坐标), sample, condition。edges：regulon,target。
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.spatial.distance import jensenshannon
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform

# 用户可修改绘图参数；不改变原始 AUC 或统计阈值。
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "pdf.fonttype": 42, "axes.spines.top": False,
                     "axes.spines.right": False})


def loom_auc(path):
    """只读取 loom 注释，不读取整个表达矩阵。标准 pySCENIC structured dtype。"""
    import h5py
    with h5py.File(path, "r") as f:
        a = f["col_attrs/RegulonsAUC"][:]
        ids = f["col_attrs/CellID"].asstr()[:]
        if a.dtype.names is None:
            raise ValueError("RegulonsAUC 不是带名称的结构化数组，请先导出 AUC CSV")
        auc = pd.DataFrame({n: a[n] for n in a.dtype.names}, index=ids)
        edges = None
        if "row_attrs/Regulons" in f and "row_attrs/Gene" in f:
            membership = f["row_attrs/Regulons"][:]
            genes = f["row_attrs/Gene"].asstr()[:]
            if membership.dtype.names:
                edges = pd.DataFrame([(n, g) for n in membership.dtype.names
                                      for g in genes[membership[n] != 0]],
                                     columns=["regulon", "target"])
    auc.index.name = "cell_id"
    return auc, edges


def read_index(path):
    data = pd.read_csv(path, dtype={"cell_id": str})
    if "cell_id" not in data or data.cell_id.isna().any() or data.cell_id.duplicated().any():
        raise ValueError("CSV 必须有唯一且非空的 cell_id")
    return data.set_index("cell_id")


def save(fig, folder, name, label):
    if label:
        fig.canvas.draw()
        # Put the note below the actual tight bounding box, including long tick labels.
        box = fig.get_tightbbox(fig.canvas.get_renderer())
        fig.text(box.x1 / fig.get_figwidth(), (box.y0 - .13) / fig.get_figheight(),
                 label, ha="right", va="top", fontsize=7, color="#555555")
    fig.savefig(folder / (name + ".pdf"), bbox_inches="tight")
    fig.savefig(folder / (name + ".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def row_z(df):
    return df.sub(df.mean(axis=1), axis=0).div(df.std(axis=1, ddof=0).replace(0, np.nan), axis=0)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--auc", required=True)
    p.add_argument("--metadata", required=True)
    p.add_argument("--edges")
    p.add_argument("--out", required=True)
    p.add_argument("--regulons", nargs="+", help="手动选择 regulon，完全匹配列名")
    p.add_argument("--top", type=int, default=12)
    p.add_argument("--focus", help="S02 和 S07 的目标细胞类型；默认第一个")
    p.add_argument("--embedding-label", default="UMAP")
    p.add_argument("--label", default="", help="来源/演示数据说明")
    args = p.parse_args()
    if args.top < 2:
        raise ValueError("--top 至少为 2")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise ValueError("请使用空输出目录，避免混入以前的图")
    edges = None
    if args.auc.endswith(".loom"):
        auc, edges = loom_auc(args.auc)
    else:
        auc = read_index(args.auc)
    if args.edges:
        edges = pd.read_csv(args.edges)
    meta = read_index(args.metadata)
    if not auc.index.is_unique or set(auc.index) != set(meta.index):
        raise ValueError("AUC 与 metadata 细胞 ID 必须完全对应")
    meta = meta.loc[auc.index]
    auc = auc.apply(pd.to_numeric, errors="raise")
    if not np.isfinite(auc.to_numpy()).all() or (auc < 0).any().any() or (auc > 1).any().any():
        raise ValueError("输入必须为有限的原始非负 AUC（0–1），不能是 z-score")
    if "celltype" not in meta or meta.celltype.isna().any() or len(meta.celltype.unique()) < 2:
        raise ValueError("metadata 至少需要两个非空 celltype")
    celltypes = sorted(meta.celltype.unique())
    focus = args.focus or celltypes[0]
    if focus not in celltypes:
        raise ValueError("focus 不在 celltype 中")

    # S01/S02：公开 pySCENIC RSS 公式，使用连续 AUC，不是二值化 RSS。
    rss = pd.DataFrame(index=celltypes, columns=auc.columns, dtype=float)
    for name in auc.columns:
        a = auc[name].to_numpy()
        if a.sum() > 0:
            for ct in celltypes:
                rss.loc[ct, name] = 1 - jensenshannon(a / a.sum(), (meta.celltype == ct).astype(float))
    rss.to_csv(out / "RSS_all.csv")
    if args.regulons:
        selected = args.regulons
        if len(set(selected)) != len(selected) or not set(selected).issubset(auc.columns):
            raise ValueError("regulon 名称不存在或重复")
    else:
        selected = rss.max(axis=0).dropna().nlargest(args.top).index.tolist()
    if len(selected) < 2:
        raise ValueError("至少需要两个可用 regulon")
    means = auc[selected].groupby(meta.celltype).mean().T
    z = row_z(means)
    means.to_csv(out / "celltype_mean_AUC.csv")
    z.to_csv(out / "celltype_z_AUC.csv")
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#e4e4e4")
    fig, ax = plt.subplots(figsize=(max(5, .46 * len(celltypes) + 2), .29 * len(selected) + 2))
    im = ax.imshow(z, cmap=cmap, vmin=-2, vmax=2, aspect="auto")
    ax.set_xticks(range(len(celltypes)), celltypes, rotation=45, ha="right")
    ax.set_yticks(range(len(selected)), selected)
    fig.colorbar(im, ax=ax, label="Row z-score", shrink=.75)
    ax.set_title("Regulon activity by cell type")
    save(fig, out, "S01_activity_heatmap", args.label)

    ranking = rss.loc[focus].dropna().nlargest(args.top).sort_values()
    ranking.rename("RSS").to_csv(out / "RSS_focus.csv")
    fig, ax = plt.subplots(figsize=(5.2, .32 * len(ranking) + 1.4))
    ax.hlines(range(len(ranking)), 0, ranking, color="#9db7c5", lw=1.3)
    ax.scatter(ranking, range(len(ranking)), c="#24688a", s=32, zorder=2)
    ax.set_yticks(range(len(ranking)), ranking.index)
    ax.set_xlim(0, 1.02)
    ax.set_xlabel("Regulon specificity score (RSS)")
    ax.set_title(f"Regulon specificity | {focus}")
    save(fig, out, "S02_RSS_ranking", args.label)

    # S03：只画已有坐标。绘图排序仅提高高 AUC 细胞可见性。
    if {"x", "y"}.issubset(meta.columns):
        if not np.isfinite(meta[["x", "y"]].to_numpy(dtype=float)).all():
            raise ValueError("坐标含缺失或非数值")
        show = selected[:min(4, len(selected))]
        fig, axes = plt.subplots(1, len(show), figsize=(3.2 * len(show), 3.15), squeeze=False)
        vmin, vmax = 0, auc[show].to_numpy().max()
        if vmax <= 0:
            raise ValueError("展示 regulon 的 AUC 均为零")
        for ax, name in zip(axes[0], show):
            order = np.argsort(auc[name].to_numpy())
            im = ax.scatter(meta.x.iloc[order], meta.y.iloc[order], c=auc[name].iloc[order],
                            cmap="magma", vmin=vmin, vmax=vmax, s=5, linewidths=0, rasterized=True)
            ax.set_title(name)
            ax.set_xlabel(args.embedding_label + " 1")
            ax.set_ylabel(args.embedding_label + " 2")
            ax.set_aspect("equal", adjustable="box")
            ax.set_xticks([]); ax.set_yticks([])
        fig.colorbar(im, ax=list(axes[0]), label="AUC (shared scale)", shrink=.55)
        pd.concat([meta[["x", "y"]], auc[show]], axis=1).to_csv(out / "embedding_source.csv")
        save(fig, out, "S03_activity_embedding", args.label)
    else:
        print("SKIP S03: no x/y")

    # S04：点面积=平均原始 AUC；颜色=按 regulon 标准化的平均 AUC。
    x, y = np.meshgrid(np.arange(len(celltypes)), np.arange(len(selected)))
    fig, ax = plt.subplots(figsize=(max(6, .55 * len(celltypes) + 2), .36 * len(selected) + 2))
    scale = 260
    im = ax.scatter(x.ravel(), y.ravel(), s=means.to_numpy().ravel()*scale,
                    c=z.to_numpy().ravel(), cmap=cmap, vmin=-2, vmax=2,
                    plotnonfinite=True, edgecolors="#888888", linewidths=.25)
    ax.set_xticks(range(len(celltypes)), celltypes, rotation=45, ha="right")
    ax.set_yticks(range(len(selected)), selected); ax.invert_yaxis()
    ax.set_xlim(-.6, len(celltypes)-.4); ax.set_ylim(len(selected)-.5, -.5)
    ax.grid(color="#eeeeee", zorder=0); ax.set_axisbelow(True)
    fig.colorbar(im, ax=ax, label="Row z-score", shrink=.65)
    for val in [.1, .3, .6]:
        ax.scatter([], [], s=val*scale, color="#999999", label=f"{val:.1f}")
    ax.legend(title="Mean AUC", frameon=False, loc="upper left", bbox_to_anchor=(0, -.19), ncol=3)
    ax.set_title("Regulon activity dot matrix")
    save(fig, out, "S04_activity_dotmatrix", args.label)

    # S05：细胞层面的 Pearson AUC 相关（描述性，不是因果调控）。
    variable = [n for n in selected if auc[n].std() > 0]
    if len(variable) >= 2:
        corr = auc[variable].corr()
        distance = np.clip(1 - corr.to_numpy(), 0, 2)
        distance = (distance + distance.T) / 2
        np.fill_diagonal(distance, 0)
        order = leaves_list(linkage(squareform(distance), method="average"))
        corr = corr.iloc[order, order]
        corr.to_csv(out / "AUC_correlations.csv")
        fig, ax = plt.subplots(figsize=(.39 * len(variable) + 2, .39 * len(variable) + 2))
        im = ax.imshow(corr, cmap="RdBu_r", vmin=-1, vmax=1)
        ax.set_xticks(range(len(variable)), corr.columns, rotation=90)
        ax.set_yticks(range(len(variable)), corr.index)
        fig.colorbar(im, ax=ax, label="Pearson r", shrink=.75)
        ax.set_title("Regulon activity correlation")
        save(fig, out, "S05_activity_correlation", args.label)
    else:
        print("SKIP S05: fewer than two variable regulons")

    # S06：仅使用真实给定的预测 membership，不从相关性生成边。
    if edges is not None:
        if not {"regulon", "target"}.issubset(edges.columns) or edges[["regulon","target"]].isna().any().any():
            raise ValueError("edges 需要 regulon,target 且不能为空")
        edges = edges[["regulon", "target"]].drop_duplicates()
        if not set(edges.regulon).issubset(auc.columns):
            raise ValueError("edges 的 regulon ID 与 AUC 不一致")
        shown = edges[edges.regulon.isin(selected[:3])].sort_values(["regulon","target"]).groupby("regulon").head(10)
        edges.to_csv(out / "membership_all.csv", index=False)
        if not shown.empty:
            shown.to_csv(out / "membership_display.csv", index=False)
            left, right = sorted(shown.regulon.unique()), sorted(shown.target.unique())
            yl = dict(zip(left, np.linspace(.9, .1, len(left))))
            yr = dict(zip(right, np.linspace(.97, .03, len(right))))
            fig, ax = plt.subplots(figsize=(7, max(3.2, .23 * len(right))))
            for row in shown.itertuples(index=False):
                ax.plot([0, 1], [yl[row.regulon], yr[row.target]], c="#95a8b4", alpha=.55, lw=.8)
            for n in left:
                ax.scatter(0, yl[n], c="#b04a59", s=65, zorder=3); ax.text(-.04, yl[n], n, ha="right", va="center")
            for n in right:
                ax.scatter(1, yr[n], c="#397b9c", s=23, zorder=3); ax.text(1.04, yr[n], n, va="center")
            ax.set_xlim(-.75, 1.6); ax.set_ylim(-.04, 1.04); ax.axis("off")
            ax.set_title("Predicted regulon–target membership\nDisplay: first 10 alphabetical targets per regulon")
            save(fig, out, "S06_target_membership", args.label)
        else:
            print("SKIP S06: no selected memberships")
    else:
        print("SKIP S06: no membership input")

    # S07：先按生物学样本聚合，再画样本点；不做细胞级显著性检验。
    if {"sample", "condition"}.issubset(meta.columns):
        if meta[["sample","condition"]].isna().any().any() or meta.groupby("sample").condition.nunique().max() != 1:
            raise ValueError("每个 sample 必须唯一对应一个 condition")
        subset = meta.celltype == focus
        s = pd.concat([meta.loc[subset, ["sample","condition"]], auc.loc[subset, selected]], axis=1)
        s = s.groupby(["condition","sample"])[selected].mean().reset_index()
        s.to_csv(out / "sample_mean_AUC.csv", index=False)
        groups = list(s.condition.unique())
        if len(groups) >= 2:
            fig, axes = plt.subplots(1, min(4,len(selected)), figsize=(3 * min(4,len(selected)), 3.1), squeeze=False)
            for ax, name in zip(axes[0], selected[:4]):
                for i, g in enumerate(groups):
                    vals = s.loc[s.condition == g, name].to_numpy()
                    ax.scatter(i + np.linspace(-.1,.1,len(vals)), vals, s=26, color=plt.get_cmap("tab10")(i%10), alpha=.85)
                    ax.hlines(vals.mean(), i-.22, i+.22, color="#242424", lw=1.5)
                ax.set_xticks(range(len(groups)), groups, rotation=30, ha="right")
                ax.set_title(name); ax.set_ylabel("Sample mean AUC")
            fig.suptitle(f"{focus} | biological sample means (descriptive)", y=1.02)
            fig.tight_layout()
            save(fig, out, "S07_sample_activity", args.label)
        else:
            print("SKIP S07: only one condition in focus")
    else:
        print("SKIP S07: no sample/condition")
    (out / "run_parameters.txt").write_text(str(vars(args)) + "\nSelected: " + str(selected), encoding="utf-8")


if __name__ == "__main__":
    main()
