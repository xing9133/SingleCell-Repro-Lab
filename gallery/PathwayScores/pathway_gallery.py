"""Visualize precomputed pathway scores, one scoring method per run.
No gene set scoring, imputation, differential testing or significance selection.
"""
import argparse
from textwrap import fill
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size":9,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
CATEGORICAL=["#327F9C","#CE7854","#6C9D68","#A47CB3","#C4A245","#4B9F9B"]


def save(fig,out,name,label):
    fig.tight_layout(rect=(0,0,1,.94) if fig.get_suptitle() else None)
    fig.canvas.draw()
    b=fig.get_tightbbox(fig.canvas.get_renderer())
    fig.text(b.x1/fig.get_figwidth(),(b.y0-.12)/fig.get_figheight(),label,
             ha="right",va="top",fontsize=7,color="#555555")
    fig.savefig(out/(name+".pdf"),bbox_inches="tight")
    fig.savefig(out/(name+".png"),dpi=300,bbox_inches="tight")
    plt.close(fig)


def read_ids(path):
    t=pd.read_csv(path,dtype={"cell_id":str})
    if "cell_id" not in t or t.cell_id.isna().any() or t.cell_id.duplicated().any():
        raise ValueError(f"Invalid cell_id: {path}")
    return t.set_index("cell_id")


def row_z(a):
    return a.sub(a.mean(axis=1),axis=0).div(a.std(axis=1,ddof=0).replace(0,np.nan),axis=0)


def heatmap(a,out,name,title,label,colorlabel,limit=None):
    fig,ax=plt.subplots(figsize=(max(5,.48*a.shape[1]+2),max(3,.34*a.shape[0]+1.7)))
    cmap=plt.get_cmap("RdBu_r").copy(); cmap.set_bad("#E0E0E0")
    if limit is None:
        vals=a.to_numpy(dtype=float)
        limit=max(np.max(np.abs(vals[np.isfinite(vals)])),1e-12) if np.isfinite(vals).any() else 1
    im=ax.imshow(a,cmap=cmap,vmin=-limit,vmax=limit,aspect="auto")
    ax.set_xticks(range(a.shape[1]),a.columns,rotation=45,ha="right")
    ax.set_yticks(range(a.shape[0]),a.index)
    ax.set_title(title)
    fig.colorbar(im,ax=ax,label=colorlabel,shrink=.8)
    save(fig,out,name,label)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scores",required=True)
    p.add_argument("--metadata",required=True)
    p.add_argument("--out",required=True)
    p.add_argument("--method",required=True,help="One method and score unit, e.g. UCell; do not mix methods")
    p.add_argument("--pathways",nargs="+",help="Exact score columns; default first 12, not selected by significance")
    p.add_argument("--focus",help="Cell type for sample-level plot")
    p.add_argument("--reference",help="Explicit reference condition for M06")
    p.add_argument("--comparison",help="Explicit comparison condition for M06")
    p.add_argument("--thresholds",help="Optional CSV pathway,threshold for M02; otherwise dataset-wide pathway medians")
    p.add_argument("--embedding-label",default="UMAP")
    p.add_argument("--label",default="")
    args=p.parse_args()
    if bool(args.reference)!=bool(args.comparison) or (args.reference and args.reference==args.comparison):
        raise ValueError("Specify two distinct conditions for M06")
    out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):
        raise ValueError("Choose an empty output directory")
    scores=read_ids(args.scores); meta=read_ids(args.metadata)
    if set(scores.index)!=set(meta.index):
        raise ValueError("Score and metadata cell IDs must match exactly")
    meta=meta.loc[scores.index]
    if "celltype" not in meta or meta.celltype.isna().any():
        raise ValueError("Required celltype labels")
    meta["celltype"]=meta.celltype.astype(str)
    types=sorted(meta.celltype.unique())
    if len(types)<2:
        raise ValueError("At least two cell types are required")
    paths=args.pathways or list(scores.columns[:12])
    if not paths or len(set(paths))!=len(paths) or not set(paths)<=set(scores.columns):
        raise ValueError("Invalid pathway selection")
    scores=scores[paths].apply(pd.to_numeric,errors="raise")
    if not np.isfinite(scores).all().all():
        raise ValueError("Scores must be finite; do not silently impute")
    note=args.method+(" | "+args.label if args.label else "")
    focus=args.focus or types[0]
    if focus not in types: raise ValueError("Unknown focus cell type")

    # M01: row-standardized mean across cell types; retain unscaled source means.
    means=scores.groupby(meta.celltype).mean().T
    z=row_z(means)
    means.to_csv(out/"celltype_mean_scores.csv"); z.to_csv(out/"celltype_mean_z.csv")
    heatmap(z,out,"M01_activity_heatmap","Pathway score by cell type",note,"Row z-score",2)

    # M02: color row z of mean; size proportion strictly above explicitly labeled threshold.
    if args.thresholds:
        t=pd.read_csv(args.thresholds)
        if not {"pathway","threshold"}<=set(t.columns) or t.pathway.duplicated().any():
            raise ValueError("Threshold CSV requires unique pathway,threshold")
        threshold=t.set_index("pathway").threshold.reindex(paths)
        if not np.isfinite(threshold).all(): raise ValueError("Threshold missing or nonfinite")
        threshold_label="Supplied cutoff"
    else:
        threshold=scores.median()
        threshold_label="Dataset median"
    fraction=scores.gt(threshold,axis=1).groupby(meta.celltype).mean().T
    threshold.rename("threshold").to_csv(out/"dot_thresholds.csv")
    fraction.to_csv(out/"fraction_above_threshold.csv")
    xx,yy=np.meshgrid(np.arange(len(types)),np.arange(len(paths)))
    fig,(ax,legax)=plt.subplots(1,2,figsize=(max(7,.56*len(types)+3.4),max(3,.38*len(paths)+1.8)),
                              gridspec_kw={"width_ratios":[max(3,.5*len(types)),1.7]})
    cmap=plt.get_cmap("RdBu_r").copy(); cmap.set_bad("#E0E0E0")
    im=ax.scatter(xx.ravel(),yy.ravel(),s=180*fraction.to_numpy().ravel(),
                  c=z.to_numpy().ravel(),cmap=cmap,vmin=-2,vmax=2,
                  plotnonfinite=True,edgecolors="#AAAAAA",linewidths=.35)
    ax.set_xticks(range(len(types)),types,rotation=45,ha="right")
    ax.set_yticks(range(len(paths)),paths); ax.invert_yaxis()
    ax.set_xlim(-.5,len(types)-.5); ax.set_ylim(len(paths)-.5,-.5)
    ax.set_axisbelow(True); ax.grid(color="#EEEEEE")
    fig.colorbar(im,ax=ax,label="Row z-score",shrink=.7)
    for v in [0,.25,.5,.75,1]:
        legax.scatter([],[],s=180*v,c="#888888",label=f"{v:.0%}",edgecolors="#AAAAAA",linewidths=.35)
    legax.axis("off")
    legax.legend(title=f"Fraction >\n{threshold_label.lower()}",frameon=False,loc="center left",
                  fontsize=8,title_fontsize=8)
    ax.set_title("Pathway score and above-threshold fraction")
    save(fig,out,"M02_activity_dotmatrix",note)

    # M03: existing coordinates, independent raw score scale per pathway.
    if {"x","y"}<=set(meta):
        if not np.isfinite(meta[["x","y"]]).all().all(): raise ValueError("Nonfinite coordinates")
        show=paths[:4]; fig,axes=plt.subplots(1,len(show),figsize=(3.5*len(show),3.4),squeeze=False)
        for ax,name in zip(axes[0],show):
            s=scores[name]; order=np.argsort(s.to_numpy()); vmin,vmax=s.min(),s.max()
            if vmin==vmax: vmin,vmax=vmin-.5,vmax+.5
            im=ax.scatter(meta.x.iloc[order],meta.y.iloc[order],c=s.iloc[order],cmap="viridis",
                          s=6,vmin=vmin,vmax=vmax,linewidths=0,rasterized=True)
            ax.set(title=fill(name,24),xlabel=args.embedding_label+" 1",ylabel=args.embedding_label+" 2",xticks=[],yticks=[],aspect="equal")
            fig.colorbar(im,ax=ax,shrink=.55,label="Score")
        pd.concat([meta[["x","y"]],scores[show]],axis=1).to_csv(out/"embedding_source.csv")
        save(fig,out,"M03_activity_embedding",note+" | separate pathway scales")
    else: print("SKIP M03: no coordinates")

    # M04: descriptive cell distribution, no cell-level p values.
    show=paths[:min(4,len(paths))]
    cols=min(2,len(show)); rows=int(np.ceil(len(show)/cols))
    fig,axes=plt.subplots(rows,cols,figsize=(max(6,.37*len(types)+2.4)*cols,3.5*rows),squeeze=False)
    for ax,name in zip(axes.flat,show):
        for i,ct in enumerate(types):
            v=scores.loc[meta.celltype==ct,name].to_numpy()
            if len(v)>1 and np.ptp(v)>0:
                part=ax.violinplot(v,positions=[i],widths=.83,showextrema=False)
                for b in part["bodies"]: b.set_facecolor(CATEGORICAL[i%len(CATEGORICAL)]); b.set_alpha(.7)
            else: ax.scatter(i,v[0],c=CATEGORICAL[i%len(CATEGORICAL)],s=12)
            ax.hlines(np.median(v),i-.22,i+.22,color="#222222",lw=1.2)
        ax.set_xticks(range(len(types)),types,rotation=45,ha="right"); ax.set(title=fill(name,32),ylabel="Cell score")
    for ax in list(axes.flat)[len(show):]: ax.set_visible(False)
    fig.suptitle("Cell-level score distribution (descriptive)",fontsize=10)
    pd.concat([meta[["celltype"]],scores[show]],axis=1).to_csv(out/"cell_distribution_source.csv")
    save(fig,out,"M04_cell_distributions",note)

    # M05-M06: sample-level means only. Condition-specific specimens must use unique IDs.
    if {"sample","condition"}<=set(meta):
        if meta[["sample","condition"]].isna().any().any():
            raise ValueError("Missing sample/condition")
        meta["condition"]=meta.condition.astype(str); meta["sample"]=meta["sample"].astype(str)
        if meta.groupby("sample").condition.nunique().max()!=1:
            raise ValueError("One sample ID must map to exactly one condition")
        if "donor" in meta:
            if meta.donor.isna().any() or meta.groupby("sample").donor.nunique().max()!=1:
                raise ValueError("One donor per sample")
            design=meta[["sample","condition","donor"]].drop_duplicates()
            if design.groupby(["condition","donor"]).sample.nunique().max()>1:
                raise ValueError("Aggregate technical specimens within donor-condition before use")
        samp=pd.concat([meta[["sample","condition","celltype"]],scores],axis=1).groupby(["sample","condition","celltype"],as_index=False)[paths].mean()
        samp.to_csv(out/"sample_mean_scores.csv",index=False)
        counts=meta.groupby(["sample","condition","celltype"]).size().rename("n_cells")
        counts.to_csv(out/"sample_cell_counts.csv")
        sf=samp[samp.celltype==focus]; groups=sorted(sf.condition.unique())
        if len(groups)>=2:
            fig,axes=plt.subplots(1,len(show),figsize=(3.1*len(show),3.5),squeeze=False)
            for ax,name in zip(axes[0],show):
                for i,g in enumerate(groups):
                    v=sf.loc[sf.condition==g,name].to_numpy()
                    jitter=np.linspace(-.1,.1,len(v)) if len(v)>1 else np.array([0])
                    ax.scatter(i+jitter,v,s=30,color=CATEGORICAL[i%len(CATEGORICAL)],alpha=.9)
                    ax.hlines(v.mean(),i-.23,i+.23,color="#333333",lw=1.3)
                ax.set_xticks(range(len(groups)),[f"{g}\nn={sum(sf.condition==g)}" for g in groups],rotation=20,ha="right")
                ax.set(title=fill(name,24),ylabel="Sample mean score")
            fig.suptitle(f"{focus} | Sample-level descriptive comparison",fontsize=10)
            save(fig,out,"M05_sample_comparison",note)
        else: print("SKIP M05: one condition in focus")
        if args.reference:
            if not {args.reference,args.comparison}<=set(samp.condition):
                raise ValueError("Requested condition not found")
            delta=pd.DataFrame(index=paths,columns=types,dtype=float)
            n=pd.DataFrame(index=types,columns=[args.reference,args.comparison],dtype=int)
            for ct in types:
                sub=samp[samp.celltype==ct]
                a=sub[sub.condition==args.reference]; b=sub[sub.condition==args.comparison]
                n.loc[ct]=[len(a),len(b)]
                if min(len(a),len(b))>=2: delta[ct]=b[paths].mean()-a[paths].mean()
            delta.to_csv(out/"sample_mean_delta.csv"); n.to_csv(out/"delta_sample_counts.csv")
            if delta.notna().any().any():
                heatmap(delta,out,"M06_sample_delta_heatmap",f"{args.comparison} − {args.reference}: sample-level mean difference",
                        note+" | min 2 samples per group; gray=insufficient","Raw score difference")
            else: print("SKIP M06: insufficient samples")
        else: print("SKIP M06: reference/comparison not specified")
    else:
        print("SKIP M05/M06: no sample and condition")

    # M07: Spearman pathway score correlations, cell-level descriptive only.
    variable=[name for name in paths if scores[name].nunique()>1]
    if len(variable)>=2:
        corr=scores[variable].corr(method="spearman")
        corr.to_csv(out/"pathway_spearman.csv")
        heatmap(corr,out,"M07_pathway_correlation","Pathway score correlation (cell-level)",note,"Spearman rho",1)
    else: print("SKIP M07: fewer than two variable pathways")
    (out/"parameters.txt").write_text(str(vars(args))+"\nSelected: "+str(paths),encoding="utf-8")


if __name__=="__main__":
    main()
