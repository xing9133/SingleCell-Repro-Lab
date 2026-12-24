"""CellPhoneDB V5 CellSign binary evidence visualizations; no TF/causal inference."""
import argparse
from pathlib import Path
import json
import hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.lines import Line2D
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--means",required=True)
p.add_argument("--cellsign",required=True)
p.add_argument("--out",required=True)
p.add_argument("--label",required=True)
p.add_argument("--pairs",nargs="+")
p.add_argument("--ids",nargs="+")
a=p.parse_args()
out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
# 原生 CellSign 可能只包含一部分互作/组合。不得把没有记录的组合补成 0。
m=pd.read_csv(a.means,sep=None,engine="python",dtype={"id_cp_interaction":str})
s=pd.read_csv(a.cellsign,sep=None,engine="python",dtype={"id_cp_interaction":str})
for d in (m,s):
    if not {"id_cp_interaction","interacting_pair"}<=set(d) or d.id_cp_interaction.isna().any() or d.id_cp_interaction.duplicated().any():raise ValueError("Invalid interaction metadata")
m=m.set_index("id_cp_interaction");s=s.set_index("id_cp_interaction")
cols=[c for c in s if c.count("|")==1]
if not cols or not set(cols)<=set(m) or not set(s.index)<=set(m.index):raise ValueError("Unmatched CellSign IDs / pair columns")
if not m.loc[s.index,"interacting_pair"].equals(s.interacting_pair):raise ValueError("Interaction IDs/names mismatch")
score=s[cols].apply(pd.to_numeric,errors="raise")
mean=m.loc[s.index,cols].apply(pd.to_numeric,errors="raise")
if not score.stack().isin([0,1]).all() or np.isinf(mean).any().any() or (mean<0).any().any():raise ValueError("CellSign is binary; mean is nonnegative")
pairs=a.pairs or score.eq(1).sum().sort_values(ascending=False,kind="stable").head(8).index.tolist()
ids=a.ids or score[pairs].eq(1).sum(axis=1).sort_values(ascending=False,kind="stable").head(12).index.tolist()
if not 1<=len(pairs)<=16 or not 1<=len(ids)<=24 or len(set(pairs))!=len(pairs) or len(set(ids))!=len(ids) or not set(pairs)<=set(cols) or not set(ids)<=set(s.index):raise ValueError("Invalid IDs/pairs")
score=score.loc[ids,pairs];mean=mean.loc[ids,pairs]
lab=m.loc[ids,"interacting_pair"].astype(str);lab=lab.where(~lab.duplicated(keep=False),lab+" ["+lab.index+"]")
rows=[]
for i in ids:
    for c in pairs:rows.append([i,lab[i],c,mean.loc[i,c],score.loc[i,c]])
t=pd.DataFrame(rows,columns=["interaction_id","interaction","cell_pair","mean","cellsign"])
t.to_csv(out/"cellsign_source.csv",index=False)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.titlesize":11,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
w=max(6.5,.65*len(pairs)+3);h=max(4.3,.32*len(ids)+2.5)
def save(fig,stem):
    fig.text(.01,.012,a.label+" | CellSign flags downstream TF-linked support; not causal validation",fontsize=8)
    fig.tight_layout(rect=(0,.06,1,1))
    fig.savefig(out/(stem+".pdf"),bbox_inches="tight",dpi=300);fig.savefig(out/(stem+".png"),bbox_inches="tight",dpi=300);plt.close(fig)
def ticks(ax):
    ax.set_xticks(range(len(pairs)),pairs,rotation=45,ha="right");ax.set_yticks(range(len(ids)),lab.loc[ids])
# S01 binary CellSign state matrix. 0 = reported 0; missing = unknown.
fig,ax=plt.subplots(figsize=(w,h))
arr=np.where(score.isna(),-1,score.to_numpy())
cmap=ListedColormap(["#a8adb5","#f1f3f5","#14837c"]);norm=BoundaryNorm([-1.5,-.5,.5,1.5],3)
im=ax.imshow(arr,cmap=cmap,norm=norm,aspect="auto")
ticks(ax);ax.set_title("CellSign reported flags")
cb=fig.colorbar(im,ax=ax,ticks=[-1,0,1],shrink=.7);cb.ax.set_yticklabels(["Unknown","Reported 0","Flagged 1"])
save(fig,"S01_cellsign_heatmap")
# S02 native means, outline for binary hit; unknown flag distinct marker.
fig,ax=plt.subplots(figsize=(w,h))
yy,xx=np.indices(mean.shape);vmax=max(float(mean.max().max()),1e-12)
available=mean.notna().to_numpy()
im=ax.scatter(xx[available],yy[available],c=mean.to_numpy()[available],s=25+90*mean.to_numpy()[available]/vmax,cmap="viridis",vmin=0,vmax=vmax,lw=0)
hit=(score.eq(1)&mean.notna()).to_numpy();unknown=(score.isna()&mean.notna()).to_numpy()
ax.scatter(xx[hit],yy[hit],s=42+90*mean.to_numpy()[hit]/vmax,facecolors="none",edgecolors="#cf4858",lw=1)
ax.scatter(xx[unknown],yy[unknown],marker="x",color="#888888",s=20)
ticks(ax);ax.set_xlim(-.55,len(pairs)-.45);ax.set_ylim(len(ids)-.5,-.5);ax.grid(color="#e4e7eb",lw=.45);ax.set_axisbelow(True);ax.set_title("CPDB mean with CellSign overlay")
fig.colorbar(im,ax=ax,shrink=.7,label="CPDB mean (color and area)")
ax.legend(handles=[Line2D([],[],marker="o",ls="",mfc="none",mec="#cf4858",label="Flagged 1"),Line2D([],[],marker="x",ls="",color="#888888",label="Unknown flag")],frameon=False,loc="upper left",bbox_to_anchor=(1.01,.03),fontsize=8)
save(fig,"S02_mean_cellsign_overlay")
# S03 counts in reported CellSign subset, denominator explicit.
counts=pd.DataFrame({"flagged":score.eq(1).sum(),"reported":score.notna().sum()})
counts.to_csv(out/"cellsign_counts.csv")
fig,ax=plt.subplots(figsize=(6.4,max(4,.35*len(pairs)+1.7)))
c=counts.sort_values("flagged")
ax.barh(c.index,c.flagged,color="#21867b");ax.set_xlim(0,max(1,c.reported.max())*1.22)
for j,(n,d) in enumerate(zip(c.flagged,c.reported)):ax.text(n+.10,j,f"{n}/{d}",va="center",fontsize=8)
ax.set(xlabel="Flagged / reported selected interactions",title="CellSign coverage by cell pair")
save(fig,"S03_flag_coverage")
# S04 classification coverage from native metadata when present, no inferred classes.
if "classification" in m:
    classes=m.loc[ids,"classification"].fillna("Unclassified").replace("","Unclassified")
    c=pd.DataFrame({"classification":classes,"flagged":score.eq(1).sum(axis=1),"reported":score.notna().sum(axis=1)}).groupby("classification")[["flagged","reported"]].sum().sort_values("flagged")
    c.to_csv(out/"cellsign_classification_counts.csv")
    fig,ax=plt.subplots(figsize=(7,max(3.9,.40*len(c)+1.9)))
    ax.barh(c.index,c.reported,color="#e0e4e8",label="Reported");ax.barh(c.index,c.flagged,color="#21867b",label="Flagged")
    ax.set(xlabel="Selected interaction-pair entries",title="CellSign flags by native classification");ax.legend(frameon=False)
    save(fig,"S04_classification_coverage")
(out/"cellsign_manifest.json").write_text(json.dumps({"ids":ids,"pairs":pairs,"means_sha256":hashlib.sha256(Path(a.means).read_bytes()).hexdigest(),"cellsign_sha256":hashlib.sha256(Path(a.cellsign).read_bytes()).hexdigest(),"plots":[p.stem for p in sorted(out.glob("S*.pdf"))],"limitation":"0 is reported not flagged; omitted is unknown; flag is a prediction, not direct receptor or TF activation proof."},indent=2,ensure_ascii=False))
