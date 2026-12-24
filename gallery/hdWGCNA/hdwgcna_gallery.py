"""Plot existing co-expression results. No WGCNA or hdWGCNA inference.
See README for CSV schemas and native Seurat export.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import is_color_like

plt.rcParams.update({"font.size":9,"pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})


def save(fig, out, name, note):
    fig.tight_layout(rect=(0,0,1,.91) if fig.get_suptitle() else None)
    if note:
        fig.canvas.draw()
        b = fig.get_tightbbox(fig.canvas.get_renderer())
        fig.text(b.x1/fig.get_figwidth(), (b.y0-.12)/fig.get_figheight(), note,
                 ha="right",va="top",fontsize=7,color="#555555")
    fig.savefig(out/(name+".pdf"),bbox_inches="tight")
    fig.savefig(out/(name+".png"),dpi=300,bbox_inches="tight")
    plt.close(fig)


def read_csv(path, columns):
    a = pd.read_csv(path)
    if not set(columns).issubset(a.columns) or a[columns].isna().any().any():
        raise ValueError(f"Missing columns or values: {path}; required {columns}")
    return a


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",required=True,help="Directory containing CSV files")
    p.add_argument("--out",required=True)
    p.add_argument("--modules",nargs="+",help="Optional explicit module names")
    p.add_argument("--top",type=int,default=8,help="Top genes per module")
    p.add_argument("--tom-min",type=float,default=.05,help="Display threshold, not inference")
    p.add_argument("--label",default="")
    args=p.parse_args()
    if args.top<1 or not 0<=args.tom_min<=1:
        raise ValueError("Invalid display parameters")
    inp,out=Path(args.input),Path(args.out)
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):
        raise ValueError("Use a new empty output directory")
    m=read_csv(inp/"modules.csv",["gene","module","color","kME"])
    if m.gene.duplicated().any() or not np.isfinite(m.kME).all() or (m.kME.abs()>1+1e-8).any():
        raise ValueError("Unique gene and finite signed kME in [-1,1] required")
    m=m.loc[~m.module.astype(str).str.lower().isin(["grey","gray","0"])].copy()
    mods=args.modules or sorted(m.module.unique())
    if not mods or len(set(mods))!=len(mods) or not set(mods)<=set(m.module):
        raise ValueError("Invalid module selection")
    m=m[m.module.isin(mods)]
    if (m.groupby("module").color.nunique()!=1).any():
        raise ValueError("Each module needs one color")
    colors=m.groupby("module").color.first().to_dict()
    if not all(is_color_like(c) for c in colors.values()):
        raise ValueError("Use recognized color names or hex values")
    hubs=m.sort_values(["module","kME","gene"],ascending=[True,False,True]).groupby("module",sort=False).head(args.top)
    hubs.to_csv(out/"hub_genes_source.csv",index=False)

    # W01: soft-threshold diagnostics, optional. No automatic power selection.
    if (inp/"soft_power.csv").exists():
        power=read_csv(inp/"soft_power.csv",["power","signed_R2","mean_k"]).sort_values("power")
        if not np.isfinite(power[["power","signed_R2","mean_k"]]).all().all():
            raise ValueError("Nonfinite power diagnostics")
        fig,axes=plt.subplots(1,2,figsize=(7.2,3.3))
        for ax,y,title in zip(axes,["signed_R2","mean_k"],["Signed scale-free fit","Mean connectivity"]):
            ax.plot(power.power,power[y],"-o",color="#387b94",ms=4)
            ax.set(xlabel="Soft-threshold power",ylabel=title)
        power.to_csv(out/"soft_power_source.csv",index=False)
        save(fig,out,"W01_soft_power",args.label)
    else:
        print("SKIP W01: soft_power.csv not supplied")

    # W02: gene count per module.
    counts=m.groupby("module").size().reindex(mods)
    fig,ax=plt.subplots(figsize=(5.1,max(2.6,.35*len(mods)+1.3)))
    y=np.arange(len(mods))
    bars=ax.barh(y,counts,color=[colors[k] for k in mods],edgecolor="#666666",linewidth=.4)
    ax.bar_label(bars,padding=3,fontsize=8)
    ax.set(yticks=y,yticklabels=mods,xlabel="Genes per module",title="Module composition")
    ax.invert_yaxis(); ax.set_xlim(0,counts.max()*1.18)
    counts.rename("n_genes").to_csv(out/"module_counts_source.csv")
    save(fig,out,"W02_module_sizes",args.label)

    # W03: signed eigengene-based connectivity; no ranking by absolute value.
    ncols=min(3,len(mods)); nrows=int(np.ceil(len(mods)/ncols))
    fig,axes=plt.subplots(nrows,ncols,figsize=(4.4*ncols,max(3, .29*args.top+1.4)*nrows),squeeze=False)
    for ax,mod in zip(axes.flat,mods):
        h=hubs[hubs.module==mod].sort_values("kME")
        y=np.arange(len(h))
        ax.hlines(y,0,h.kME,color=colors[mod],lw=1.1)
        ax.scatter(h.kME,y,c=colors[mod],edgecolor="#555555",linewidth=.4,s=28)
        ax.set(yticks=y,yticklabels=h.gene,xlim=(-1.04,1.04),title=mod)
        ax.axvline(0,color="#999999",lw=.6)
        ax.set_xlabel("Signed kME")
    for ax in list(axes.flat)[len(mods):]: ax.set_visible(False)
    save(fig,out,"W03_hub_rank",args.label)

    # W04-W06: same existing eigengene matrix; no recomputation or rescaling by default.
    me=read_csv(inp/"eigengenes.csv",["cell_id"]+mods).set_index("cell_id")[mods]
    if me.index.has_duplicates or not np.isfinite(me).all().all():
        raise ValueError("Unique cell IDs and finite eigengenes required")
    if len(mods)>=2 and (me.std()>0).all():
        corr=me.corr()
        fig,ax=plt.subplots(figsize=(max(4,.45*len(mods)+2),max(3.6,.45*len(mods)+1.5)))
        im=ax.imshow(corr,cmap="RdBu_r",vmin=-1,vmax=1)
        ax.set_xticks(range(len(mods)),mods,rotation=45,ha="right")
        ax.set_yticks(range(len(mods)),mods)
        fig.colorbar(im,ax=ax,label="Pearson r",shrink=.8)
        if len(mods)<=12:
            for i in range(len(mods)):
                for j in range(len(mods)):
                    v=corr.iloc[i,j]
                    ax.text(j,i,f"{v:.2f}",ha="center",va="center",fontsize=8,color="white" if abs(v)>.65 else "#222222")
        ax.set_title("Module eigengene correlations")
        corr.to_csv(out/"ME_correlation_source.csv")
        save(fig,out,"W04_ME_correlation",args.label)
    else:
        print("SKIP W04: need at least two nonconstant eigengenes")

    if (inp/"metadata.csv").exists():
        meta=read_csv(inp/"metadata.csv",["cell_id"]).set_index("cell_id")
        if meta.index.has_duplicates or set(meta.index)!=set(me.index):
            raise ValueError("metadata IDs must match eigengenes exactly")
        meta=meta.loc[me.index]
        if {"x","y"}<=set(meta.columns):
            if not np.isfinite(meta[["x","y"]]).all().all():
                raise ValueError("Nonfinite coordinates")
            show=mods[:min(4,len(mods))]
            vmax=max(me[show].abs().max().max(),1e-12)
            fig,axes=plt.subplots(1,len(show),figsize=(3.2*len(show),3.3),squeeze=False,layout="constrained")
            for ax,mod in zip(axes[0],show):
                ix=np.argsort(me[mod].abs().to_numpy())
                im=ax.scatter(meta.x.iloc[ix],meta.y.iloc[ix],c=me[mod].iloc[ix],cmap="RdBu_r",
                              vmin=-vmax,vmax=vmax,s=5,linewidths=0,rasterized=True)
                ax.set(title=mod,xlabel="Embedding 1",ylabel="Embedding 2",aspect="equal",xticks=[],yticks=[])
            fig.colorbar(im,ax=list(axes[0]),label="Eigengene",shrink=.65)
            # constrained layout is retained; do not call tight_layout on these axes.
            fig.canvas.draw()
            if args.label:
                b=fig.get_tightbbox(fig.canvas.get_renderer())
                fig.text(b.x1/fig.get_figwidth(),(b.y0-.13)/fig.get_figheight(),args.label,ha="right",va="top",fontsize=7)
            fig.savefig(out/"W05_ME_embedding.pdf",bbox_inches="tight")
            fig.savefig(out/"W05_ME_embedding.png",dpi=300,bbox_inches="tight"); plt.close(fig)
            pd.concat([meta[["x","y"]],me[show]],axis=1).to_csv(out/"ME_embedding_source.csv")
        else:
            print("SKIP W05: no coordinates")
        if "celltype" in meta:
            if meta.celltype.isna().any():
                raise ValueError("Missing cell type labels")
            avg=me.groupby(meta.celltype).mean().T
            v=max(avg.abs().max().max(),1e-12)
            fig,ax=plt.subplots(figsize=(max(5,.43*avg.shape[1]+2),max(3,.36*len(mods)+1.5)))
            im=ax.imshow(avg,cmap="RdBu_r",vmin=-v,vmax=v,aspect="auto")
            ax.set_xticks(range(avg.shape[1]),avg.columns,rotation=45,ha="right")
            ax.set_yticks(range(len(mods)),mods)
            ax.set_title("Mean module eigengene by cell type")
            fig.colorbar(im,ax=ax,label="Mean eigengene",shrink=.8)
            avg.to_csv(out/"ME_celltype_mean_source.csv")
            save(fig,out,"W06_ME_celltype_heatmap",args.label)
        else:
            print("SKIP W06: no celltype")
        # Optional sample-level source table; no cell-level inference.
        if {"sample","condition"}<=set(meta.columns):
            if meta[["sample","condition"]].isna().any().any() or meta.groupby("sample").condition.nunique().max()!=1:
                raise ValueError("Invalid sample-to-condition mapping")
            grouping=["sample","condition"]+(["celltype"] if "celltype" in meta else [])
            pd.concat([meta[grouping],me],axis=1).groupby(grouping).mean().to_csv(out/"ME_sample_mean_source.csv")
    else:
        print("SKIP W05/W06: no metadata")

    # W07: TOM graph from supplied edges only; node selection by signed kME.
    if (inp/"edges.csv").exists():
        e=read_csv(inp/"edges.csv",["gene1","gene2","TOM"])
        if not np.isfinite(e.TOM).all() or not e.TOM.between(0,1).all():
            raise ValueError("TOM must be finite and in [0,1]")
        gene_module=m.set_index("gene").module
        nodes=hubs.gene.tolist()
        e=e[e.gene1.isin(nodes)&e.gene2.isin(nodes)&(e.gene1!=e.gene2)].copy()
        e["module1"]=e.gene1.map(gene_module); e["module2"]=e.gene2.map(gene_module)
        e=e[(e.module1==e.module2)&(e.TOM>=args.tom_min)]
        e["pair"]=e.apply(lambda r:"|".join(sorted([r.gene1,r.gene2])),axis=1)
        if e.groupby("pair").TOM.nunique().gt(1).any():
            raise ValueError("Conflicting duplicate TOM edges")
        e=e.drop_duplicates("pair")
        e.to_csv(out/"TOM_display_edges.csv",index=False)
        ncols=min(3,len(mods)); nrows=int(np.ceil(len(mods)/ncols))
        fig,axes=plt.subplots(nrows,ncols,figsize=(3.7*ncols,4*nrows+.5),squeeze=False)
        for ax,mod in zip(axes.flat,mods):
            h=hubs[hubs.module==mod]
            theta=np.linspace(0,2*np.pi,len(h),endpoint=False)
            pos=dict(zip(h.gene,np.column_stack([np.cos(theta),np.sin(theta)])))
            ee=e[e.module1==mod]
            for r in ee.itertuples():
                a,b=pos[r.gene1],pos[r.gene2]
                ax.plot([a[0],b[0]],[a[1],b[1]],color="#64748b",lw=.4+2*r.TOM,alpha=.25+.5*r.TOM,zorder=1)
            for gene,(x,y) in pos.items():
                ax.scatter(x,y,s=65,c=colors[mod],edgecolor="#444444",linewidth=.5,zorder=2)
                ax.text(x*1.14,y*1.14,gene,
                        ha="left" if x>.25 else ("right" if x<-.25 else "center"),
                        va="bottom" if y>.25 else ("top" if y<-.25 else "center"),fontsize=8)
            ax.set(title=f"{mod} | {len(ee)} edges",aspect="equal",xlim=(-1.65,1.65),ylim=(-1.5,1.5)); ax.axis("off")
        for ax in list(axes.flat)[len(mods):]: ax.set_visible(False)
        fig.suptitle(f"Within-module TOM ≥ {args.tom_min:g} | edge width/opacity: TOM",fontsize=10)
        save(fig,out,"W07_TOM_hub_network",args.label)
    else:
        print("SKIP W07: no TOM edges")
    (out/"parameters.txt").write_text(str(vars(args)),encoding="utf-8")


if __name__=="__main__":
    main()
