"""Compare existing group-specific CellPhoneDB outputs descriptively, not a DE test."""
import argparse
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--manifest",required=True,help="CSV group,means,evidence; paths relative to manifest")
p.add_argument("--mode",required=True,choices=["statistical","deg"])
p.add_argument("--same-scale",action="store_true",help="Confirm same CPDB version, gene DB, mean scale, processing and comparison definitions")
p.add_argument("--out",required=True)
p.add_argument("--label",required=True)
p.add_argument("--alpha",type=float,default=.05)
p.add_argument("--pairs",nargs="+")
p.add_argument("--ids",nargs="+")
a=p.parse_args()
if not a.same_scale:raise ValueError("Confirm comparable preprocessing, CPDB database and mean units using --same-scale")
if not 0<a.alpha<1:raise ValueError("Invalid alpha")
out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
mf=Path(a.manifest);groups=pd.read_csv(mf,dtype=str)
if not {"group","means","evidence"}<=set(groups) or groups[["group","means","evidence"]].isna().any().any() or groups.group.duplicated().any() or not 2<=len(groups)<=4:
    raise ValueError("Manifest requires 2–4 unique group,means,evidence entries")
# 1. Read native tables, align by ID and ordered cell-pair. Unknown evidence is not zero.
data={};names={}; hashes={}
for row in groups.itertuples(index=False):
    mp=mf.parent/row.means;ep=mf.parent/row.evidence
    m=pd.read_csv(mp,sep=None,engine="python",dtype={"id_cp_interaction":str})
    e=pd.read_csv(ep,sep=None,engine="python",dtype={"id_cp_interaction":str})
    for t in (m,e):
        if not {"id_cp_interaction","interacting_pair"}<=set(t) or t.id_cp_interaction.isna().any() or t.id_cp_interaction.duplicated().any():
            raise ValueError("Invalid interaction metadata for "+row.group)
    m=m.set_index("id_cp_interaction"); e=e.set_index("id_cp_interaction")
    mc=[c for c in m if c.count("|")==1];ec=[c for c in e if c.count("|")==1]
    if not set(e.index)<=set(m.index) or not set(ec)<=set(mc):raise ValueError("Unmatched evidence")
    if a.mode=="statistical" and (set(e.index)!=set(m.index) or set(ec)!=set(mc)):raise ValueError("Statistical output must match mean dimensions")
    if not e.interacting_pair.equals(m.loc[e.index,"interacting_pair"]):raise ValueError("Interaction ID mismatch")
    mm=m[mc].apply(pd.to_numeric,errors="raise");ee=e[ec].apply(pd.to_numeric,errors="raise")
    if np.isinf(mm).any().any() or np.isinf(ee).any().any() or (mm<0).any().any() or ((ee<0)|(ee>1)).any().any():raise ValueError("Invalid values")
    if a.mode=="deg" and not ee.stack().isin([0,1]).all():raise ValueError("DEG requires binary relevance")
    for id,name in m.interacting_pair.items():
        if pd.isna(name) or (id in names and names[id]!=name):raise ValueError("ID maps to inconsistent name")
        names[id]=name
    data[row.group]=(mm,ee)
    hashes[row.group]={"means":hashlib.sha256(mp.read_bytes()).hexdigest(),"evidence":hashlib.sha256(ep.read_bytes()).hexdigest()}
# 2. Use common mean universe by default; evidence subset remains unknown.
glist=groups.group.tolist()
common_pairs=sorted(set.intersection(*(set(t[0].columns) for t in data.values())))
common_ids=sorted(set.intersection(*(set(t[0].index) for t in data.values())))
if not common_pairs or not common_ids:raise ValueError("No shared interaction/pair universe")
pair_hits=pd.Series(0,index=common_pairs,dtype=int)
for group,(mm,ee) in data.items():
    m=mm.reindex(index=common_ids,columns=common_pairs);e=ee.reindex(index=common_ids,columns=common_pairs)
    hit=(e.lt(a.alpha) if a.mode=="statistical" else e.eq(1))&m.gt(0)
    pair_hits+=hit.sum()
pairs=a.pairs or pair_hits.sort_values(ascending=False,kind="stable").head(4).index.tolist()
if not 1<=len(pairs)<=8 or len(set(pairs))!=len(pairs) or not set(pairs)<=set(common_pairs):raise ValueError("Choose 1–8 common pairs")
id_hits=pd.Series(0,index=common_ids,dtype=int)
for group,(mm,ee) in data.items():
    m=mm.reindex(index=common_ids,columns=pairs);e=ee.reindex(index=common_ids,columns=pairs)
    id_hits+=((e.lt(a.alpha) if a.mode=="statistical" else e.eq(1))&m.gt(0)).sum(axis=1)
ids=a.ids or id_hits[id_hits>0].sort_values(ascending=False,kind="stable").head(10).index.tolist()
if not 1<=len(ids)<=20 or len(set(ids))!=len(ids) or not set(ids)<=set(common_ids):raise ValueError("Choose 1–20 common IDs")
lab=pd.Series({i:names[i] for i in ids})
lab=lab.where(~lab.duplicated(keep=False),lab+" ["+lab.index+"]")
rows=[]
for group,(mm,ee) in data.items():
    m=mm.reindex(index=ids,columns=pairs);e=ee.reindex(index=ids,columns=pairs)
    for i in ids:
        for c in pairs:
            v=m.loc[i,c];ev=e.loc[i,c]
            status="unknown" if pd.isna(v) or pd.isna(ev) else ("qualified" if v>0 and (ev<a.alpha if a.mode=="statistical" else ev==1) else "not qualified")
            rows.append([group,i,lab[i],c,v,ev,status])
t=pd.DataFrame(rows,columns=["group","interaction_id","interaction","cell_pair","mean","evidence","status"])
t.to_csv(out/"comparison_source.csv",index=False)
vmax=max(float(t["mean"].max()),1e-12)
if not t.status.eq("qualified").any():raise ValueError("No qualifying entries in selection")
rule=f"p < {a.alpha:g}, mean > 0" if a.mode=="statistical" else "relevance = 1, mean > 0"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.titlesize":11,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
def save(fig,stem):
    fig.text(.015,.012,a.label+" | "+rule+" | descriptive; no group-level test",fontsize=8)
    fig.tight_layout(rect=(0,.057,1,1))
    fig.savefig(out/(stem+".pdf"),bbox_inches="tight",dpi=300)
    fig.savefig(out/(stem+".png"),bbox_inches="tight",dpi=300)
    plt.close(fig)
# M01: group facets, fixed row order, fixed mean scale and outline for qualification.
fig,axes=plt.subplots(1,len(glist),figsize=(max(8,2.5*len(glist)+.5*len(pairs)*len(glist)),max(4.7,.34*len(ids)+2.8)),sharey=True,squeeze=False)
for ax,g in zip(axes[0],glist):
    x=t[t.group==g];m=x.pivot(index="interaction_id",columns="cell_pair",values="mean").reindex(index=ids,columns=pairs)
    status=x.pivot(index="interaction_id",columns="cell_pair",values="status").reindex(index=ids,columns=pairs)
    yy,xx=np.indices(m.shape);valid=status.ne("unknown").to_numpy();hit=status.eq("qualified").to_numpy()
    im=ax.scatter(xx[valid],yy[valid],c=m.to_numpy()[valid],s=35+75*m.to_numpy()[valid]/vmax,cmap="viridis",vmin=0,vmax=vmax,lw=.25,edgecolors="#777777")
    ax.scatter(xx[hit],yy[hit],s=50+75*m.to_numpy()[hit]/vmax,facecolors="none",edgecolors="#bf4050",lw=.9)
    ax.scatter(xx[~valid],yy[~valid],marker="x",s=16,c="#888888")
    ax.set_xticks(range(len(pairs)),pairs,rotation=50,ha="right");ax.set_yticks(range(len(ids)),lab.loc[ids]);ax.set_ylim(len(ids)-.5,-.5);ax.set_title(g)
    ax.grid(color="#e5e7eb",lw=.5);ax.set_axisbelow(True)
fig.suptitle("Group-specific reported means | red ring: qualifies; ×: unknown",fontsize=11)
fig.subplots_adjust(left=.23,right=.90,bottom=.31,top=.86,wspace=.12)
cax=fig.add_axes([.93,.35,.015,.38]);fig.colorbar(im,cax=cax,label="CPDB mean (color and area)")
fig.text(.01,.013,a.label+" | "+rule+" | descriptive; no group-level test",fontsize=8)
fig.savefig(out/"M01_group_facets.pdf",bbox_inches="tight",dpi=300);fig.savefig(out/"M01_group_facets.png",bbox_inches="tight",dpi=300);plt.close(fig)
# M02: grouped columns, group labels directly beneath pair; shared score scale.
keys=[(c,g) for c in pairs for g in glist]
fig,ax=plt.subplots(figsize=(max(7,.50*len(keys)+3),max(5.7,.33*len(ids)+3.6)))
for j,(c,g) in enumerate(keys):
    v=t[(t.group==g)&(t.cell_pair==c)].set_index("interaction_id").loc[ids]
    valid=v.status.ne("unknown");h=v.status.eq("qualified")
    im=ax.scatter(np.full(valid.sum(),j),np.arange(len(ids))[valid],c=v.loc[valid,"mean"],s=30+85*v.loc[valid,"mean"]/vmax,cmap="YlGnBu",vmin=0,vmax=vmax,lw=0)
    ax.scatter(np.full(h.sum(),j),np.arange(len(ids))[h],s=45+85*v.loc[h,"mean"]/vmax,facecolors="none",edgecolors="#c24655",lw=.9)
    ax.scatter(np.full((~valid).sum(),j),np.arange(len(ids))[~valid],marker="x",s=15,c="#888888")
ax.set_xticks(range(len(keys)),[g for c,g in keys],rotation=45,ha="right");ax.set_yticks(range(len(ids)),lab.loc[ids])
for j,c in enumerate(pairs):
    ax.text(j*len(glist)+(len(glist)-1)/2,1.02,c,transform=ax.get_xaxis_transform(),ha="center",va="bottom",fontsize=8,rotation=25)
    if j:ax.axvline(j*len(glist)-.5,color="#aaa",lw=.65)
ax.set_ylim(len(ids)-.5,-.5)
fig.suptitle("Grouped bubble matrix | ring: qualifies; ×: unknown",fontsize=11,y=.985)
fig.colorbar(im,ax=ax,shrink=.7,label="CPDB mean (color and area)")
fig.text(.015,.012,a.label+" | "+rule+" | descriptive; no group-level test",fontsize=8)
fig.tight_layout(rect=(0,.057,1,.89))
fig.savefig(out/"M02_pair_group_bubbles.pdf",bbox_inches="tight",dpi=300);fig.savefig(out/"M02_pair_group_bubbles.png",bbox_inches="tight",dpi=300);plt.close(fig)
# M03: qualification state heatmap, unknown distinct from not qualified.
matrix=np.array([[{"unknown":0,"not qualified":1,"qualified":2}[t.loc[(t.group==g)&(t.cell_pair==c)&(t.interaction_id==i),"status"].iloc[0]] for c,g in keys] for i in ids])
fig,ax=plt.subplots(figsize=(max(7,.48*len(keys)+3),max(4.5,.31*len(ids)+2.6)))
cmap=ListedColormap(["#b5b5b5","#f2f4f7","#197b72"]);norm=BoundaryNorm([-.5,.5,1.5,2.5],3)
im=ax.imshow(matrix,cmap=cmap,norm=norm,aspect="auto")
ax.set_xticks(range(len(keys)),[c+"\n"+g for c,g in keys],rotation=50,ha="right");ax.set_yticks(range(len(ids)),lab.loc[ids])
ax.set_title("Reported qualification state (not a differential test)")
cb=fig.colorbar(im,ax=ax,ticks=[0,1,2],shrink=.7);cb.ax.set_yticklabels(["Unknown","Not qualified","Qualified"])
save(fig,"M03_qualification_heatmap")
# M04: two-group matched mean scatter; show only reported means with evidence.
if len(glist)==2:
    g1,g2=glist
    m1=t[t.group==g1].set_index(["interaction_id","cell_pair"]);m2=t[t.group==g2].set_index(["interaction_id","cell_pair"])
    ok=m1.status.ne("unknown")&m2.status.ne("unknown")
    fig,ax=plt.subplots(figsize=(6.2,5.5))
    for c,color in zip(pairs,plt.get_cmap("tab10").colors):
        q=ok & (m1.index.get_level_values("cell_pair")==c)
        ax.scatter(m1.loc[q,"mean"],m2.loc[q,"mean"],s=38,color=color,alpha=.75,label=c)
    ax.plot([0,vmax],[0,vmax],ls="--",color="#777",lw=.9);ax.set(xlabel=g1+" mean",ylabel=g2+" mean",title="Matched reported means | identity line",xlim=(-.03*vmax,1.03*vmax),ylim=(-.03*vmax,1.03*vmax));ax.set_aspect("equal",adjustable="box");ax.legend(frameon=False,fontsize=8)
    save(fig,"M04_matched_mean_scatter")
    # M05: selected pair, paired dot/dumbbell (means may differ, no inference).
    c=pairs[0];q=t[t.cell_pair==c].pivot(index="interaction_id",columns="group",values="mean").reindex(ids)
    st=t[t.cell_pair==c].pivot(index="interaction_id",columns="group",values="status").reindex(ids)
    fig,ax=plt.subplots(figsize=(6.6,max(4.4,.34*len(ids)+1.9)))
    for i,id in enumerate(ids):
        if (st.loc[id]!="unknown").all():ax.plot(q.loc[id,glist],[i,i],color="#b7bdc5",lw=1)
    for g,color in zip(glist,["#366c9b","#c96d43"]):
        valid=st[g].ne("unknown");ax.scatter(q.loc[valid,g],np.arange(len(ids))[valid],s=43,c=color,label=g,zorder=3)
    ax.set_yticks(range(len(ids)),lab.loc[ids]);ax.invert_yaxis();ax.set(xlabel="CPDB mean",title=c+" | group-specific means");ax.legend(frameon=False)
    save(fig,"M05_focused_pair_dumbbell")
# M06: count only matched complete-case evidence across groups; denominator explicit.
complete=t.pivot(index=["interaction_id","cell_pair"],columns="group",values="status").ne("unknown").all(axis=1)
counts=[]
for c in pairs:
    keep=[i for i in ids if complete.loc[(i,c)]]
    for g in glist:
        n=int(t[(t.cell_pair==c)&(t.group==g)&t.interaction_id.isin(keep)].status.eq("qualified").sum())
        counts.append([c,g,n,len(keep)])
counts=pd.DataFrame(counts,columns=["cell_pair","group","qualified","common_available"])
counts.to_csv(out/"matched_count_source.csv",index=False)
fig,ax=plt.subplots(figsize=(max(6.5,1.3*len(pairs)+2),4.6))
width=.8/len(glist)
for j,g in enumerate(glist):
    s=counts[counts.group==g].set_index("cell_pair").loc[pairs];x=np.arange(len(pairs))-.4+width*(j+.5)
    ax.bar(x,s.qualified,width*.87,label=g)
    for xx,v,n in zip(x,s.qualified,s.common_available):
        ax.text(xx,v+.12,(f"{v}/{n}" if n else "NA"),ha="center",fontsize=8)
ax.set_xticks(range(len(pairs)),pairs,rotation=40,ha="right");ax.set(ylabel="Qualified / common available",title="Matched selected interaction counts",ylim=(0,max(1,counts.qualified.max())*1.25+1));ax.legend(frameon=False)
save(fig,"M06_complete_case_counts")
(out/"comparison_manifest.json").write_text(json.dumps({"groups":glist,"mode":a.mode,"alpha":a.alpha if a.mode=="statistical" else None,"rule":rule,"pairs":pairs,"ids":ids,"hashes":hashes,"same_scale_confirmed":True,"plots":[p.stem for p in sorted(out.glob("M*.pdf"))],"limitations":"Descriptive only; no between-group hypothesis test; unknown evidence never zero."},indent=2,ensure_ascii=False))
