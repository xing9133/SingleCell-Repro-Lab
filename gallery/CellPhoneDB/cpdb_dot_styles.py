"""CellPhoneDB 气泡图风格库：直接读取已有输出，不运行通讯分析。
模式 statistical: pvalues；模式 deg: relevant_interactions (0/1)，不当作 P 值。
"""
import argparse
from pathlib import Path
import hashlib
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--means", required=True)
p.add_argument("--evidence", required=True, help="pvalues 或 relevant_interactions 文件")
p.add_argument("--mode", required=True, choices=["statistical", "deg"])
p.add_argument("--out", required=True)
p.add_argument("--label", required=True)
p.add_argument("--alpha", type=float, default=.05)
p.add_argument("--p-floor", type=float, default=.001)
p.add_argument("--pairs", nargs="+", help="原始 ordered pair，默认最高匹配数的6个")
p.add_argument("--ids", nargs="+", help="原始 interaction ID，默认按匹配组合数选12个")
p.add_argument("--score", help="V5 interaction_scores 表；可选")
p.add_argument("--separator", default="|")
a = p.parse_args()
if not 0 < a.p_floor < a.alpha < 1 or not a.separator:
    raise ValueError("Invalid alpha/p-floor/separator")
out=Path(a.out);out.mkdir(parents=True,exist_ok=True)

# 1. 按 ID / 原始 pair 列严格对齐；保留原始名称和元数据。
means=pd.read_csv(a.means,sep=None,engine="python",dtype={"id_cp_interaction":str})
ev=pd.read_csv(a.evidence,sep=None,engine="python",dtype={"id_cp_interaction":str})
for d in (means,ev):
    if not {"id_cp_interaction","interacting_pair"}<=set(d.columns) or d.id_cp_interaction.isna().any() or d.id_cp_interaction.duplicated().any():
        raise ValueError("Expected unique nonmissing id_cp_interaction and interacting_pair")
means=means.set_index("id_cp_interaction")
ev=ev.set_index("id_cp_interaction")
# DEG 模式的原生 relevant_interactions 可能只含相关互作的行；只取有记录的 evidence ID。
if a.mode=="statistical" and set(means.index)!=set(ev.index):
    raise ValueError("Statistical means/evidence IDs must match")
if not set(ev.index)<=set(means.index):
    raise ValueError("Evidence contains unmatched interaction IDs")
means=means.loc[ev.index]
if not means.interacting_pair.equals(ev.interacting_pair):
    raise ValueError("Interaction ID / name mismatch")
mean_pairs=[c for c in means.columns if len(c.split(a.separator))==2]
evidence_pairs=[c for c in ev.columns if len(c.split(a.separator))==2]
if not mean_pairs or not evidence_pairs:
    raise ValueError("No cell-pair columns found; check separator")
if a.mode=="statistical" and set(mean_pairs)!=set(evidence_pairs):
    raise ValueError("Statistical cell-pair columns must match")
if a.mode=="deg" and not set(evidence_pairs)<=set(mean_pairs):
    raise ValueError("DEG evidence has unmatched cell-pair columns: "+str(sorted(set(evidence_pairs)-set(mean_pairs))))
# DEG output can omit cell pairs or IDs; never treat omitted entries as zero.
allpairs=[c for c in mean_pairs if c in evidence_pairs]
m=means[allpairs].apply(pd.to_numeric,errors="raise")
e=ev[allpairs].apply(pd.to_numeric,errors="raise")
if np.isinf(m).any().any() or np.isinf(e).any().any() or (m<0).any().any() or ((e<0)|(e>1)).any().any():
    raise ValueError("Invalid mean or evidence values")
if a.mode=="deg" and not e.stack().isin([0,1]).all():
    raise ValueError("DEG mode requires 0/1 relevant_interactions; never treat P values as binary")
if (e.notna() & m.isna()).any().any():
    raise ValueError("Evidence without mean")
hit=(e.lt(a.alpha) if a.mode=="statistical" else e.eq(1)) & m.gt(0)
rank=hit.sum().sort_values(ascending=False,kind="stable")
pairs=a.pairs or rank[rank>0].head(6).index.tolist()
if not 2<=len(pairs)<=12 or len(set(pairs))!=len(pairs) or not set(pairs)<=set(allpairs):
    raise ValueError("Specify 2–12 unique cell-pair columns with reported data")
ids=a.ids or hit[pairs].sum(axis=1).sort_values(ascending=False,kind="stable").loc[lambda x:x>0].head(12).index.tolist()
if not 1<=len(ids)<=24 or len(set(ids))!=len(ids) or not set(ids)<=set(m.index):
    raise ValueError("Specify 1–24 unique valid interaction IDs")
names=means.interacting_pair.fillna("").astype(str)
if (names.loc[ids]=="").any():raise ValueError("Missing interaction label")
names=names.where(~names.duplicated(keep=False),names+" ["+names.index+"]")
m=m.loc[ids,pairs];e=e.loc[ids,pairs];hit=hit.loc[ids,pairs]
valid=m.notna() & e.notna()
if not hit.any().any():raise ValueError("Selection contains no qualifying interaction")
# 全部风格共用同一底层数据，不按画面美观改变统计阈值。
isstat=a.mode=="statistical"
rule=f"p < {a.alpha:g}, mean > 0" if isstat else "relevant = 1, mean > 0"
strength=-np.log10(e.clip(lower=a.p_floor)) if isstat else e
strength_max=-np.log10(a.p_floor) if isstat else 1
s_e=15+100*strength/strength_max
# DEG 的大小改用 mean，二值只显示轮廓。不要假装 p 证据级别。
rawmax=float(m.max().max());rawmax=max(rawmax,1e-12)
s_m=15+100*m/rawmax
size=s_e if isstat else s_m
yy,xx=np.indices(m.shape)
long=[]
for i,id in enumerate(ids):
    for j,pair in enumerate(pairs):
        long.append({"interaction_id":id,"interaction":names[id],"cell_pair":pair,"mean":m.iloc[i,j],
                     "evidence":e.iloc[i,j],"qualifies":bool(hit.iloc[i,j]),"available":bool(valid.iloc[i,j])})
pd.DataFrame(long).to_csv(out/"dot_source.csv",index=False)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.labelsize":9,
 "axes.titlesize":11,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
w=max(6.8,.79*len(pairs)+3.6);h=max(4.4,.32*len(ids)+2.1)
def save(fig,name):
    fig.text(.01,.012,a.label+" | "+rule+" | descriptive prediction",fontsize=8)
    fig.tight_layout(rect=(0,.045,1,1))
    fig.savefig(out/(name+".pdf"),bbox_inches="tight",dpi=300)
    fig.savefig(out/(name+".png"),bbox_inches="tight",dpi=300)
    plt.close(fig)
def ticks(ax, columns=pairs, rows=ids):
    ax.set_xticks(range(len(columns)),columns,rotation=45,ha="right")
    ax.set_yticks(range(len(rows)),names.loc[rows])
    ax.set_xlim(-.55,len(columns)-.45);ax.set_ylim(len(rows)-.5,-.5)
    ax.grid(color="#e4e7eb",lw=.45);ax.set_axisbelow(True)
def size_legend(ax, use_mean=False):
    vals=[0,.5,1.] if (use_mean or not isstat) else [0,-np.log10(a.alpha)/strength_max,1.]
    labs=[f"{v*rawmax:.2g}" for v in vals] if (use_mean or not isstat) else ["p = 1",f"p = {a.alpha:g}",f"p ≤ {a.p_floor:g}"]
    handles=[ax.scatter([],[],s=15+100*v,color="#777777") for v in vals]
    ax.legend(handles,labs,title="Mean (area)" if (use_mean or not isstat) else "P (area)",frameon=False,
              loc="upper left",bbox_to_anchor=(1.02,.02),fontsize=8)

# D01. 显著/相关互作稀疏气泡矩阵，空白不是 0。
fig,ax=plt.subplots(figsize=(w,h))
mask=hit.to_numpy()
im=ax.scatter(xx[mask],yy[mask],c=m.to_numpy()[mask],s=size.to_numpy()[mask],
              cmap="viridis",vmin=0,vmax=rawmax,lw=0)
ticks(ax);ax.set_title("Qualifying interactions | blank: not shown")
fig.colorbar(im,ax=ax,shrink=.7,label="CPDB mean")
size_legend(ax)
save(fig,"D01_sparse_qualified")

# D02. 全部有记录的条目。均值大小，P 强度颜色；DEG 用二值颜色。
fig,ax=plt.subplots(figsize=(w,h))
mask=valid.to_numpy()
im=ax.scatter(xx[mask],yy[mask],c=strength.to_numpy()[mask],s=s_m.to_numpy()[mask],
              cmap="Blues",vmin=0,vmax=strength_max,lw=.35,edgecolors="#9ca5ac")
ax.scatter(xx[hit.to_numpy()],yy[hit.to_numpy()],s=s_m.to_numpy()[hit.to_numpy()]+15,
           facecolors="none",edgecolors="#b63c47",lw=.8)
ticks(ax);ax.set_title("Reported entries | red ring: qualifies")
cb=fig.colorbar(im,ax=ax,shrink=.7,label=f"-log10(P), capped at {strength_max:g}" if isstat else "Relevant (0/1)")
if not isstat:cb.set_ticks([0,1])
size_legend(ax,True)
save(fig,"D02_mean_area_evidence_color")

# D03. 行内 0–1 缩放，比较同一个互作的组合模式，不比较不同互作绝对均值。
rowmin=m.min(axis=1);rowspan=m.max(axis=1)-rowmin
scaled=m.sub(rowmin,axis=0).div(rowspan.replace(0,np.nan),axis=0)
scaled.to_csv(out/"row_scaled_mean.csv")
fig,ax=plt.subplots(figsize=(w,h))
mask=valid.to_numpy() & scaled.notna().to_numpy()
im=ax.scatter(xx[mask],yy[mask],c=scaled.to_numpy()[mask],s=size.to_numpy()[mask],
              cmap="magma",vmin=0,vmax=1,lw=.35,edgecolors="#777777")
constant=valid.to_numpy() & scaled.isna().to_numpy()
ax.scatter(xx[constant],yy[constant],s=24,marker="x",color="#888888")
ax.scatter(xx[hit.to_numpy()],yy[hit.to_numpy()],s=size.to_numpy()[hit.to_numpy()]+15,
           facecolors="none",edgecolors="#378f87",lw=.8)
ticks(ax);ax.set_title("Within-interaction mean scaling | ×: constant row")
fig.colorbar(im,ax=ax,shrink=.7,label="Row min-max (selected pairs)")
size_legend(ax)
save(fig,"D03_row_scaled")

# D04. Partner A 分组的横向气泡矩阵；不是生物学发送方向。
a_labels=list(dict.fromkeys(x.split(a.separator)[0] for x in pairs))
fig,axes=plt.subplots(1,len(a_labels),figsize=(w+1,h),sharey=True,squeeze=False,
                      gridspec_kw={"width_ratios":[sum(x.split(a.separator)[0]==t for x in pairs) for t in a_labels]})
for ax,t in zip(axes[0],a_labels):
    cols=[c for c in pairs if c.split(a.separator)[0]==t]
    yy2,xx2=np.indices((len(ids),len(cols)));mask=hit[cols].to_numpy()
    im=ax.scatter(xx2[mask],yy2[mask],c=m[cols].to_numpy()[mask],s=size[cols].to_numpy()[mask],
                  cmap="viridis",vmin=0,vmax=rawmax,lw=0)
    ticks(ax,cols);ax.set_xticklabels([c.split(a.separator)[1] for c in cols],rotation=45,ha="right")
    ax.set_title(t,fontsize=9);ax.set_xlabel("Partner B")
fig.suptitle("Qualifying interactions by partner A cell",fontsize=11)
# 手工留出共享色标与大小图例，避免各 facet 重复图例。
fig.subplots_adjust(left=.30,right=.79,bottom=.23,top=.87,wspace=.15)
cax=fig.add_axes([.83,.35,.018,.40]);fig.colorbar(im,cax=cax,label="CPDB mean")
legax=fig.add_axes([.82,.08,.16,.20]);legax.axis("off")
vals=[0,.5,1.]
labs=[f"{v*rawmax:.2g}" for v in vals] if not isstat else ["p = 1",f"p ≤ {a.p_floor:g}"]
if isstat:vals=[0,1.]
handles=[legax.scatter([],[],s=15+100*v,color="#777777") for v in vals]
legax.legend(handles,labs,title="Mean (area)" if not isstat else "P (area)",loc="upper left",frameon=False,fontsize=8)
fig.text(.01,.012,a.label+" | "+rule+" | descriptive prediction",fontsize=8)
fig.savefig(out/"D04_partnerA_facets.pdf",bbox_inches="tight",dpi=300)
fig.savefig(out/"D04_partnerA_facets.png",bbox_inches="tight",dpi=300)
plt.close(fig)

# D05. 反向 partner 顺序比较。真实 A|B 与 B|A，不意味着逆向信号。
# 默认从所选 pair 取首个非自配对且反向存在的组合。
reciprocal=next((c for c in pairs if c.split(a.separator)[0]!=c.split(a.separator)[1]
                 and a.separator.join(c.split(a.separator)[::-1]) in allpairs),None)
if reciprocal is not None:
    reverse=a.separator.join(reciprocal.split(a.separator)[::-1])
    rm=means.loc[ids,[reciprocal,reverse]].apply(pd.to_numeric,errors="raise")
    re=ev.loc[ids,[reciprocal,reverse]].apply(pd.to_numeric,errors="raise")
    rh=(re.lt(a.alpha) if isstat else re.eq(1)) & rm.gt(0)
    pd.concat({"mean":rm,"evidence":re,"qualifies":rh},axis=1).to_csv(out/"reciprocal_source.csv")
    fig,ax=plt.subplots(figsize=(6.5,h))
    maximum=max(float(rm.max().max()),1e-12)
    for j,c in enumerate([reciprocal,reverse]):
        y=np.arange(len(ids))+(-.13 if j==0 else .13)
        ca="#306b9a" if j==0 else "#cf7441"
        s=20+95*rm[c]/maximum
        mask=rm[c].notna()&re[c].notna()
        ax.scatter(rm.loc[mask,c],y[mask],s=s[mask],facecolors=ca,marker="o" if j==0 else "s",alpha=.7,label=c)
        hit2=rh[c]&mask
        ax.scatter(rm.loc[hit2,c],y[hit2],s=s[hit2]+20,marker="o" if j==0 else "s",facecolors="none",edgecolors="#252525",lw=.8)
    ax.set_yticks(range(len(ids)),names.loc[ids]);ax.invert_yaxis()
    ax.set(xlabel="CPDB mean",title="Reciprocal partner order | size: mean; ring: qualifies")
    ax.grid(axis="x",color="#e4e7eb",lw=.45);ax.legend(frameon=False,loc="upper right",fontsize=8)
    save(fig,"D05_reciprocal_mean_dot")
else:print("SKIP D05: no non-self reciprocal pair available")

# D06. 真实 V5 classification 元数据分面；缺字段明确跳过。
if "classification" in means.columns:
    classes=means.loc[ids,"classification"].fillna("Unclassified").astype(str)
    classes=classes.replace("", "Unclassified")
    pd.DataFrame({"classification":classes}).to_csv(out/"classification_source.csv")
    panels=list(dict.fromkeys(classes))
    fig,axes=plt.subplots(len(panels),1,squeeze=False,figsize=(w,h+1.2+.45*len(panels)),
                         gridspec_kw={"height_ratios":[sum(classes==c) for c in panels]})
    for ax,c in zip(axes[:,0],panels):
        row=classes[classes==c].index.tolist()
        y2,x2=np.indices((len(row),len(pairs)));hm=hit.loc[row].to_numpy()
        im=ax.scatter(x2[hm],y2[hm],c=m.loc[row].to_numpy()[hm],s=size.loc[row].to_numpy()[hm],
                      vmin=0,vmax=rawmax,cmap="viridis",lw=0)
        ticks(ax,pairs,row);ax.set_title(c,fontsize=9,loc="left")
        if ax!=axes[-1,0]:ax.set_xticklabels([])
    fig.subplots_adjust(left=.31,right=.79,bottom=.31,top=.94,hspace=.50)
    cax=fig.add_axes([.83,.32,.018,.43]);fig.colorbar(im,cax=cax,label="CPDB mean")
    legax=fig.add_axes([.82,.08,.16,.20]);legax.axis("off")
    vals=[0,.5,1.] if not isstat else [0,1.]
    labs=[f"{v*rawmax:.2g}" for v in vals] if not isstat else ["p = 1",f"p ≤ {a.p_floor:g}"]
    handles=[legax.scatter([],[],s=15+100*v,color="#777777") for v in vals]
    legax.legend(handles,labs,title="Mean (area)" if not isstat else "P (area)",loc="upper left",frameon=False,fontsize=8)
    fig.text(.01,.012,a.label+" | "+rule+" | descriptive prediction",fontsize=8)
    fig.savefig(out/"D06_classification_facets.pdf",bbox_inches="tight",dpi=300)
    fig.savefig(out/"D06_classification_facets.png",bbox_inches="tight",dpi=300)
    plt.close(fig)
else: print("SKIP D06: classification absent (not inferred)")

# D07. 可选 V5 interaction score 独立编码；不当作概率或 p 值。
if a.score:
    score=pd.read_csv(a.score,sep=None,engine="python",dtype={"id_cp_interaction":str})
    if not {"id_cp_interaction","interacting_pair"}<=set(score.columns) or score.id_cp_interaction.isna().any() or score.id_cp_interaction.duplicated().any():
        raise ValueError("Invalid score metadata")
    score=score.set_index("id_cp_interaction")
    if not set(ids)<=set(score.index) or not set(pairs)<=set(score.columns):
        raise ValueError("Score does not cover selected IDs/pairs")
    if not score.loc[ids,"interacting_pair"].equals(means.loc[ids,"interacting_pair"]):
        raise ValueError("Score interaction name mismatch")
    sm=score.loc[ids,pairs].apply(pd.to_numeric,errors="raise")
    if np.isinf(sm).any().any() or ((sm<0)|(sm>100)).any().any():
        raise ValueError("Expected native CPDB score 0–100")
    sm.to_csv(out/"interaction_score_source.csv")
    fig,ax=plt.subplots(figsize=(w,h))
    mask=(valid & sm.notna()).to_numpy()
    im=ax.scatter(xx[mask],yy[mask],c=sm.to_numpy()[mask],s=s_m.to_numpy()[mask],
                  cmap="plasma",vmin=0,vmax=100,lw=.3,edgecolors="#999999")
    hm=(hit & sm.notna()).to_numpy()
    ax.scatter(xx[hm],yy[hm],s=s_m.to_numpy()[hm]+15,facecolors="none",edgecolors="#137b82",lw=.9)
    ticks(ax);ax.set_title("V5 specificity score | teal ring: qualifies")
    fig.colorbar(im,ax=ax,shrink=.7,label="Interaction score (0–100)")
    size_legend(ax,True)
    save(fig,"D07_v5_score")
else:print("SKIP D07: no native interaction_scores file")

manifest={"mode":a.mode,"label":a.label,"alpha":a.alpha if isstat else None,
          "p_floor_display_only":a.p_floor if isstat else None,"rule":rule,"pairs":pairs,"ids":ids,
          "mean_pairs_without_evidence":sorted(set(mean_pairs)-set(evidence_pairs)),
          "means_sha256":hashlib.sha256(Path(a.means).read_bytes()).hexdigest(),
          "evidence_sha256":hashlib.sha256(Path(a.evidence).read_bytes()).hexdigest(),
          "score_sha256":hashlib.sha256(Path(a.score).read_bytes()).hexdigest() if a.score else None,
          "plots":[p.stem for p in sorted(out.glob("D*.pdf"))]}
(out/"dot_manifest.json").write_text(json.dumps(manifest,indent=2,ensure_ascii=False),encoding="utf-8")
