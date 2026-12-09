"""Publication-style figures of aggregate results; no antibody-level data."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform

root=Path(__file__).resolve().parents[1]; r=root/"results"; out=root/"figures";out.mkdir(exist_ok=True)
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,"axes.titleweight":"normal","pdf.fonttype":42,"savefig.facecolor":"white"})
navy="#19536b";blue="#287d9c";orange="#bc6b23";gray="#8f969a";dark="#303f45"
def save(fig,name):
    fig.savefig(out/(name+".png"),dpi=300,bbox_inches="tight")
    fig.savefig(out/(name+".pdf"),bbox_inches="tight")
    plt.close(fig)
def assay(s):return s.replace("_"," ",1).replace("ACSINS","AC-SINS").replace("CSIBLI","CS-I BLI").replace("SGACSINS","SGAC-SINS").replace("HEP","heparin")
def error(ax,x,y,lo,hi,color):
    # Percentile intervals may not contain the estimate; draw literal bounds.
    ax.hlines(y,lo,hi,color=color,lw=1.5);ax.scatter(x,y,s=21,color=color,zorder=3)

# 1: oriented correlations; clustering on absolute correlation, signed color
d=pd.read_csv(r/"assay_corr_2017.csv",index_col=0)
z=linkage(squareform(np.clip(1-np.abs(d.values),0,2),checks=False),"average")
ix=leaves_list(z);q=d.iloc[ix,ix];names=[assay(s).split(" ",1)[1] for s in q.index]
fig,ax=plt.subplots(figsize=(8.3,7.2),layout="constrained")
im=ax.imshow(q,cmap="RdBu_r",vmin=-1,vmax=1)
ax.set_xticks(range(len(q)),names,rotation=45,ha="right");ax.set_yticks(range(len(q)),names)
for i in range(len(q)):
    for j in range(len(q)):
        val=q.iloc[i,j];ax.text(j,i,f"{val:.2f}",ha="center",va="center",fontsize=8,color="white" if abs(val)>.65 else dark)
fig.colorbar(im,ax=ax,shrink=.72,label="Spearman correlation (larger = less favorable)")
ax.set_title("2017 panel: assay relationships, clustered by |ρ|\n137 antibodies; 12 assays; participation ratio ≈ 4.76",loc="left",pad=14)
save(fig,"01_assay_correlations")

# 2: matched CDR-grouped estimates; uncertainty for ridge only
cv=pd.read_csv(r/"baselines_cv.csv")
d=cv[(cv.scheme=="cdr_cluster") & cv.model.isin(["pI","single_best","ridge","forest"])]
order=d[d.model=="ridge"].sort_values("ens_rho").assay.tolist()
fig,ax=plt.subplots(figsize=(8.8,10.0),layout="constrained")
for model,color,offset,lab in [("pI",orange,-.24,"Fv pI"),("single_best",gray,-.08,"Best single"),("ridge",navy,.08,"Ridge"),("forest",blue,.24,"Forest")]:
    dd=d[d.model==model].set_index("assay").loc[order]; y=np.arange(len(order))+offset
    if model=="ridge":ax.hlines(y,dd.cluster_ci_lo,dd.cluster_ci_hi,color=color,lw=1,alpha=.68)
    ax.scatter(dd.ens_rho,y,color=color,s=24,label=lab,zorder=3)
ax.axvline(0,color="#afb6b8",lw=.9,ls="--");ax.set_yticks(range(len(order)),[f"{assay(s)} (n={int(d[d.assay==s].n.iloc[0])})" for s in order],fontsize=9)
ax.set_xlabel("Spearman ρ of repeat-averaged out-of-fold ranks")
ax.set_title("Sequence-derived predictors under CDR-cluster validation\nRidge: 95% cluster-bootstrap intervals on fixed predictions",loc="left")
ax.legend(ncol=4,loc="lower center",bbox_to_anchor=(.5,-.12),frameon=False)
save(fig,"02_matched_predictors")

# 3 paired random minus grouped
d=pd.read_csv(r/"baselines_cv_contrasts.csv");d=d[d.contrast=="ridge_random_minus_grouped"].sort_values("est")
fig,ax=plt.subplots(figsize=(8,9.1),layout="constrained")
y=np.arange(len(d));error(ax,d.est,y,d.cluster_lo,d.cluster_hi,navy);ax.axvline(0,color="#aeb3b4",ls="--")
ax.set_yticks(y,[assay(s) for s in d.assay],fontsize=9);ax.set_xlabel("Random − CDR-grouped ridge Spearman ρ")
ax.set_title("Grouping by CDR identity: paired contrast\n95% cluster-bootstrap intervals on fixed OOF predictions",loc="left")
save(fig,"03_random_vs_grouped")

# 4 cross-study transfer
d=pd.read_csv(r/"cross_study.csv")
pairs=d[["train","test","n_train","n_test"]].drop_duplicates().reset_index(drop=True)
fig,ax=plt.subplots(figsize=(9.2,5.5),layout="constrained")
for model,color,off,label in [("pI",orange,-.25,"Fv pI"),("single_best",gray,-.08,"Best single"),("ridge",navy,.08,"Ridge"),("forest",blue,.25,"Forest")]:
    dd=pairs.merge(d[d.model==model],on=["train","test","n_train","n_test"])
    y=np.arange(len(pairs))+off
    ax.hlines(y,dd.ci_lo,dd.ci_hi,color=color,lw=1.2);ax.scatter(dd.rho_transfer,y,color=color,s=28,label=label)
ax.axvline(0,color="#aeb3b4",ls="--");ax.set_yticks(range(len(pairs)),[f"{assay(x.train)} → 2024\n({x.n_train} → {x.n_test})" for x in pairs.itertuples()],fontsize=9)
ax.set_xlabel("Spearman ρ in held-out study (95% antibody-bootstrap interval)")
ax.set_title("Transfer to a selected 43-IgG HEL panel\nNominally matched readouts; protocols not harmonized",loc="left")
ax.legend(ncol=4,loc="lower center",bbox_to_anchor=(.5,-.22),frameon=False)
save(fig,"04_cross_study_transfer")
