"""CellPhoneDB statistical_analysis 结果绘图；不重新推断通讯。
依赖 pandas/numpy/matplotlib；每张图单独输出，方便在本地调整参数。
"""
import argparse
import json
from pathlib import Path
import hashlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--means", required=True)
p.add_argument("--pvalues", required=True)
p.add_argument("--out", required=True)
p.add_argument("--label", required=True, help="真实数据来源/实验范围")
p.add_argument("--alpha", type=float, default=.05)
p.add_argument("--sep", default="|", help="CellPhoneDB 细胞组合名分隔符")
p.add_argument("--celltypes", nargs="+", help="完整细胞类型名（默认全部）")
p.add_argument("--pair", help="重点细胞组合，如 B cell|CD4T cell")
p.add_argument("--interactions", nargs="+", help="指定 id_cp_interaction（默认按显著组合数排序）")
p.add_argument("--top-pairs", type=int, default=8)
p.add_argument("--top-interactions", type=int, default=12)
p.add_argument("--p-floor", type=float, default=.001, help="仅用于 -log10(p) 显示下限，非 p 值校正")
a = p.parse_args()
if not 0 < a.alpha < 1 or not 0 < a.p_floor < a.alpha or not a.sep:
    raise ValueError("alpha、p-floor 或分隔符有误")
if not 1 <= a.top_pairs <= 16 or not 1 <= a.top_interactions <= 24:
    raise ValueError("top-pairs 1–16；top-interactions 1–24")
out = Path(a.out)
out.mkdir(parents=True, exist_ok=True)

# 1. 原生统计结果表。用 ID 对齐，不能按行号拼接。
m = pd.read_csv(a.means, sep=None, engine="python", dtype={"id_cp_interaction":str})
v = pd.read_csv(a.pvalues, sep=None, engine="python", dtype={"id_cp_interaction":str})
for t in (m, v):
    if not {"id_cp_interaction","interacting_pair"} <= set(t) or t.id_cp_interaction.isna().any() or t.id_cp_interaction.duplicated().any():
        raise ValueError("需要唯一且非空 id_cp_interaction 和 interacting_pair")
m = m.set_index("id_cp_interaction")
v = v.set_index("id_cp_interaction")
pairs = [c for c in m.columns if len(c.split(a.sep))==2]
if not pairs or set(pairs) != {c for c in v.columns if len(c.split(a.sep))==2} or set(m.index)!=set(v.index):
    raise ValueError("means/pvalues 的互作 ID 和细胞组合必须匹配")
v = v.loc[m.index]
if not m.interacting_pair.equals(v.interacting_pair):
    raise ValueError("互作名称不一致")
labels = m.interacting_pair.fillna("").astype(str)
if (labels=="").any():
    raise ValueError("互作名称缺失")
# 同名不同 ID 不合并，显示后缀也可审查。
labels = labels.where(~labels.duplicated(keep=False), labels+" ["+labels.index+"]")
types = sorted({x for c in pairs for x in c.split(a.sep)})
if a.celltypes:
    if len(a.celltypes)!=len(set(a.celltypes)) or not set(a.celltypes)<=set(types):
        raise ValueError("celltypes 必须准确匹配且唯一")
    types = a.celltypes
if not 2<=len(types)<=25:
    raise ValueError("为保证可读性请选择 2–25 类细胞")
pairs = [c for c in pairs if set(c.split(a.sep))<=set(types)]
mean = m[pairs].apply(pd.to_numeric,errors="raise")
pv = v[pairs].apply(pd.to_numeric,errors="raise")
# CPDB 中 NA 可能表示缺失；不将缺失当成不显著或零。
if np.isinf(mean).any().any() or np.isinf(pv).any().any() or (mean<0).any().any() or ((pv<0)|(pv>1)).any().any():
    raise ValueError("均值须非负，p 值须在 [0,1]；不允许无穷值")
if (pv.notna() & mean.isna()).any().any():
    raise ValueError("存在 p 值但均值缺失")
sig = pv.lt(a.alpha) & mean.gt(0)  # 严格 p<alpha，且均值>0
valid = pv.notna() & mean.notna()
counts = sig.sum().where(valid.any())
rank = counts.dropna().sort_values(ascending=False,kind="stable")
if rank.empty or rank.iloc[0]==0:
    raise ValueError("所选范围没有满足 p 阈值且均值>0 的互作")
focus = a.pair or rank.index[0]
if focus not in pairs or not valid[focus].any():
    raise ValueError("重点组合不存在或没有有效值")
top_pairs = list(rank[rank>0].head(a.top_pairs).index)
if focus not in top_pairs:
    top_pairs = [focus]+top_pairs[:a.top_pairs-1]
row_counts = sig[top_pairs].sum(axis=1)
ids = a.interactions or row_counts[row_counts>0].sort_values(ascending=False,kind="stable").head(a.top_interactions).index.tolist()
if not ids or len(ids)>24 or len(set(ids))!=len(ids) or not set(ids)<=set(m.index):
    raise ValueError("请选择 1–24 个唯一有效 interaction ID")
# 2. 输出用于画图的源表。A/B 指数据库 partner 顺序，不强行当作生物学发送/接收。
count_matrix = pd.DataFrame(np.nan,index=types,columns=types)
for pair in pairs:
    first, second = pair.split(a.sep)
    count_matrix.loc[first,second] = counts[pair]
count_matrix.to_csv(out/"count_matrix.csv", index_label="partner_A_cell")
pd.DataFrame({"n_significant":counts,"n_available":valid.sum()}).to_csv(out/"pair_summary.csv",index_label="cell_pair")
selected = pd.concat({"mean":mean.loc[ids,top_pairs],"pvalue":pv.loc[ids,top_pairs],"significant":sig.loc[ids,top_pairs]},axis=1)
selected.insert(0,("annotation","interaction"),labels.loc[ids])
selected.to_csv(out/"selected_interactions.csv")
pd.DataFrame({"interaction":labels,"mean":mean[focus],"pvalue":pv[focus],"significant":sig[focus]}).to_csv(out/"focus_pair_source.csv")
pd.DataFrame({"interaction":labels,"n_significant_pairs":row_counts}).to_csv(out/"interaction_rank_source.csv")
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.titlesize":11,
                     "axes.labelsize":9,"pdf.fonttype":42,"axes.spines.top":False,
                     "axes.spines.right":False})
# 保存独立图；说明严格阈值、数据来源，防止把图解释为实验验证。
def save(fig, name):
    fig.text(.01,.012,f"{a.label} | p < {a.alpha:g}, mean > 0; descriptive predictions",
             fontsize=8,ha="left")
    fig.tight_layout(rect=(0,.045,1,1))
    fig.savefig(out/(name+".pdf"),dpi=300,bbox_inches="tight")
    fig.savefig(out/(name+".png"),dpi=300,bbox_inches="tight")
    plt.close(fig)

# C01. 全部细胞组合的显著互作数；保持未测试 NA 与 zero 区别。
fig, ax = plt.subplots(figsize=(max(5.4,.44*len(types)+2.3),max(4.8,.40*len(types)+2)))
cmap = plt.get_cmap("YlGnBu").copy(); cmap.set_bad("#dddddd")
im=ax.imshow(count_matrix,cmap=cmap,aspect="equal",vmin=0)
ax.set_xticks(range(len(types)),types,rotation=55,ha="right")
ax.set_yticks(range(len(types)),types)
ax.set(xlabel="Partner B cell type",ylabel="Partner A cell type",title="Significant interaction counts")
if len(types)<=15:
    for i in range(len(types)):
        for j in range(len(types)):
            val=count_matrix.iloc[i,j]
            if np.isfinite(val):
                ax.text(j,i,str(int(val)),ha="center",va="center",fontsize=7,
                        color="white" if val>.6*np.nanmax(count_matrix.to_numpy()) else "#172b37")
fig.colorbar(im,ax=ax,shrink=.75,label="Count")
save(fig,"C01_pair_count_heatmap")

# C02. 成熟气泡矩阵范式：颜色原始均值，点面积 -log10(p)，空心外环代表显著。
fig,ax=plt.subplots(figsize=(max(6.5,.85*len(top_pairs)+3),max(4.5,.31*len(ids)+2.3)))
vals=mean.loc[ids,top_pairs]
pp=pv.loc[ids,top_pairs]
yy,xx=np.indices(vals.shape)
mask=np.isfinite(vals)&np.isfinite(pp)
size=12+65*(-np.log10(pp.clip(lower=a.p_floor)))/(-np.log10(a.p_floor))
im=ax.scatter(xx[mask],yy[mask],c=vals.to_numpy()[mask],s=size.to_numpy()[mask],cmap="viridis",edgecolors="none")
hit=sig.loc[ids,top_pairs].to_numpy()
ax.scatter(xx[hit],yy[hit],s=size.to_numpy()[hit]+15,facecolors="none",edgecolors="#d1495b",linewidths=.75)
ax.set_xticks(range(len(top_pairs)),top_pairs,rotation=50,ha="right")
ax.set_yticks(range(len(ids)),labels.loc[ids])
ax.invert_yaxis();ax.set_axisbelow(True);ax.grid(color="#e7e7e7",linewidth=.5)
ax.set_title("Interaction means and permutation P values")
fig.colorbar(im,ax=ax,shrink=.7,label="CPDB mean")
handles=[ax.scatter([],[],s=12+65*(-np.log10(x))/(-np.log10(a.p_floor)),color="#777777") for x in [1,a.alpha,a.p_floor]]
handles.append(ax.scatter([],[],s=55,facecolors="none",edgecolors="#d1495b"))
ax.legend(handles,["p = 1",f"p = {a.alpha:g}",f"p ≤ {a.p_floor:g}","Significant"],loc="upper left",bbox_to_anchor=(1.0,-.02),frameon=False,fontsize=8)
save(fig,"C02_interaction_dotplot")

# C03. 显著均值热图，非显著留灰；不把灰色填作零。
fig,ax=plt.subplots(figsize=(max(6,.8*len(top_pairs)+3),max(4.4,.31*len(ids)+2.4)))
visible=mean.loc[ids,top_pairs].where(sig.loc[ids,top_pairs])
cmap=plt.get_cmap("magma").copy();cmap.set_bad("#e7e7e7")
im=ax.imshow(visible,cmap=cmap,aspect="auto",vmin=0)
ax.set_xticks(range(len(top_pairs)),top_pairs,rotation=50,ha="right")
ax.set_yticks(range(len(ids)),labels.loc[ids])
ax.set_title("Significant interaction means (gray: not shown)")
fig.colorbar(im,ax=ax,shrink=.75,label="CPDB mean")
save(fig,"C03_significant_mean_heatmap")

# C04. 最多 15 个 cell-pair 的排名，保持原始组合顺序。
fig,ax=plt.subplots(figsize=(7,max(4,.30*min(15,len(rank))+1.8)))
s=rank.head(15).sort_values()
ax.barh(s.index,s,color="#397b9b")
for i,val in enumerate(s): ax.text(val,i,f" {int(val)}",va="center",fontsize=8)
ax.set(xlabel="Significant interactions",title="Top cell-type combinations")
ax.set_xlim(0,max(s)*1.18)
save(fig,"C04_pair_count_rank")

# C05. partner A/B 双列网络，不暗示 ligand->receptor 方向。只画前 15 条非零边。
edges=rank[rank>0].head(15)
left=[t for t in types if any(c.split(a.sep)[0]==t for c in edges.index)]
right=[t for t in types if any(c.split(a.sep)[1]==t for c in edges.index)]
fig,ax=plt.subplots(figsize=(7, max(4,.45*max(len(left),len(right))+1.6)))
yl=dict(zip(left,np.linspace(.1,.9,len(left)) if len(left)>1 else [.5]))
yr=dict(zip(right,np.linspace(.1,.9,len(right)) if len(right)>1 else [.5]))
for c,n in edges.items():
    x,y=c.split(a.sep)
    ax.plot([.25,.75],[yl[x],yr[y]],color="#4477aa",alpha=.45,lw=.5+5*n/edges.max(),solid_capstyle="round")
for x,yy,ha in [(.25,yl,"right"),(.75,yr,"left")]:
    for lab,y in yy.items():
        ax.scatter(x,y,s=34,color="#244d70",zorder=3)
        ax.text(x+(-.025 if ha=="right" else .025),y,lab,ha=ha,va="center")
ax.text(.25,.98,"Partner A",ha="center",weight="bold")
ax.text(.75,.98,"Partner B",ha="center",weight="bold")
ax.set(xlim=(0,1),ylim=(0,1),title="Top pair network | edge width: count")
ax.axis("off")
save(fig,"C05_partner_network")

# C06. 重点组合中均值与 permutation P 的关系；零 P 仅显示截断。
fig,ax=plt.subplots(figsize=(6.3,4.5))
x=mean[focus];y=-np.log10(pv[focus].clip(lower=a.p_floor))
ax.scatter(x,y,s=10,c=np.where(sig[focus],"#b94453","#aab4bb"),alpha=.65,linewidths=0)
ax.axhline(-np.log10(a.alpha),color="#555555",ls="--",lw=.8)
ax.set(xlabel="CPDB mean",ylabel=f"-log10(p), floor={a.p_floor:g}",title=focus)
ax.text(.99,.04,"Zero/low P capped for display",transform=ax.transAxes,ha="right",fontsize=8)
save(fig,"C06_focus_mean_pvalue")

# C07. 在所选组合中的互作覆盖数，点位置表示计数；非 condition 差异。
fig,ax=plt.subplots(figsize=(6,max(4,.30*len(ids)+1.7)))
s=row_counts.loc[ids].sort_values()
ax.hlines(range(len(s)),0,s,color="#a6bbc9",lw=1.4)
ax.scatter(s,range(len(s)),s=44,color="#315c85",zorder=3)
ax.set_yticks(range(len(s)),labels.loc[s.index])
ax.set_xticks(range(len(top_pairs)+1));ax.set_xlim(-.3,len(top_pairs)+.5)
ax.set(xlabel="Number of selected pairs passing threshold",title="Interaction coverage across selected pairs")
save(fig,"C07_interaction_coverage")

manifest={"label":a.label,"method":"CellPhoneDB statistical_analysis (precomputed; not DEG mode)",
          "alpha":a.alpha,"p_floor_display_only":a.p_floor,"celltypes":types,"n_interactions":len(m),
          "n_pair_columns":len(pairs),"selected_pairs":top_pairs,"focus_pair":focus,"selected_ids":ids,
          "means_sha256":hashlib.sha256(Path(a.means).read_bytes()).hexdigest(),
          "pvalues_sha256":hashlib.sha256(Path(a.pvalues).read_bytes()).hexdigest(),
          "limitations":"Unadjusted permutation p unless supplied otherwise; partner order not necessarily signal flow; no disease comparison or causality."}
(out/"manifest.json").write_text(json.dumps(manifest,indent=2,ensure_ascii=False),encoding="utf-8")
