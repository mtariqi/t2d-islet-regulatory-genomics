#!/usr/bin/env python3
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/figures/make_center_sensitivity_figure.py
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

"""Render the V26 complete-case center sensitivity figure from audited TSVs.
Run from repository root, or pass --root <extracted figure-input archive>.
No model fitting, gene selection, or inference is performed.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, Normalize, LinearSegmentedColormap
from matplotlib.lines import Line2D
from scipy.stats import spearmanr

P = argparse.ArgumentParser(description=__doc__)
P.add_argument("--root", type=Path, default=Path("."))
P.add_argument("--out", type=Path, default=Path("reports/literature/center_figure"))
a = P.parse_args()
root, out = a.root.resolve(), a.out.resolve()
out.mkdir(parents=True, exist_ok=True)
base = root / "results/robustness/GSE221156"
audit = base / "center_final_audit"
manifest = root / "reports/reproducibility/checkpoints/center_sensitivity_verified.sha256"
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
verified, unavailable = [], []
for line in manifest.read_text().splitlines():
    sha, rel = line.split(maxsplit=1)
    path = root / rel.strip()
    if not path.exists():
        unavailable.append(rel.strip())
        continue
    if digest(path) != sha:
        raise ValueError(f"Checkpoint mismatch: {rel}")
    verified.append(rel.strip())
def read(path):
    return pd.read_csv(path, sep="\t")
paths = {
    "center_counts": base / "center_feasibility/primary_center_disease.tsv",
    "design": base / "center_feasibility/center_design_feasibility.tsv",
    "matched": base / "center_sensitivity/signature_stability.tsv",
    "filter": base / "center_sensitivity/filter_audit.tsv",
    "models": audit / "model_validation.tsv",
    "effects": audit / "signature_gene_level_audit.tsv",
    "summary": audit / "signature_effect_summary.tsv",
    "candidates": audit / "potassium_proteasome_candidates.tsv",
    "significant": audit / "potassium_center_significant.tsv",
    "reversals": audit / "direction_reversals.tsv",
    "gate": audit / "center_validation_gate.json",
}
gate = json.loads(paths["gate"].read_text())
assert gate["pass_center_numerical_validation"] and not gate["formal_statistical_equivalence_established"]
c, design, matched, filt, models, effects, summary, candidate, significant, reversals = [
    read(paths[k]) for k in ["center_counts","design","matched","filter","models","effects","summary","candidates","significant","reversals"]
]
model_order = ["Primary","M0_CC","M2_CENTER","M1_CC","M3_CENTER_BMI"]
short = ["Primary","M0","M2","M1","M3"]
methods = ["DESeq2","edgeR"]
sig_order = ["Primary913","Core285","Core279","Potassium5","Proteasome29"]
assert c.groupby("Var2").Freq.sum().to_dict() == {"ND":14,"T2D":12}
assert set(c.Var2)=={"ND","T2D"} and not c.duplicated(["Var1","Var2"]).any()
assert gate["center_complete_case_donors"]==26
assert gate["primary_tested_genes"]==17352 and gate["primary_joint_DEGs"]==913
assert set(models.genes_tested)=={17264}
assert models.set_index("model").joint_FDR05_same_direction.to_dict()==gate["model_joint_DEG_counts"]=={"M0_CC":294,"M1_CC":183,"M2_CENTER":66,"M3_CENTER_BMI":49}
cc = design.set_index("model")
assert all(cc.loc[m,"n_donors"]==26 and cc.loc[m,"full_rank"] for m in model_order[1:])
assert cc.loc["M0","n_ND"]==17 and cc.loc["M0","n_T2D"]==17
assert len(matched)==10 and not matched.duplicated(["baseline","center","signature"]).any()
assert len(candidate)==170 and not candidate.duplicated(["signature","model","gene_id"]).any()
for sig, n in [("Potassium5",5),("Proteasome29",29)]:
    for model in model_order:
        q = candidate.query("signature == @sig and model == @model")
        assert len(q)==n and q.gene_id.is_unique
        assert np.isfinite(q[["DESeq2_log2FC","edgeR_log2FC","DESeq2_FDR_no_independent_filter","edgeR_FDR"]]).all().all()
        assert ((q.DESeq2_FDR_no_independent_filter<.05)&(q.edgeR_FDR<.05)&(np.sign(q.DESeq2_log2FC)==np.sign(q.edgeR_log2FC))).equals(q.joint_FDR05_same_direction)
assert set(significant.gene_symbol)=={"KCNAB2"} and set(significant.model)=={"M2_CENTER","M3_CENTER_BMI"} and len(significant)==2
r = reversals.query("baseline == 'M1_CC' and adjusted == 'M3_CENTER_BMI' and signature == 'Proteasome29'")
assert len(r)==1 and r.iloc[0].gene_symbol=="PSMA3" and r.iloc[0].method=="DESeq2"
source=[]
def collect(panel, df):
    source.append(df.assign(panel=panel))
# A: procurement-center composition including the missing-center category.
donors=c.rename(columns={"Var1":"center","Var2":"group","Freq":"donors"}).copy()
for group in ["ND","T2D"]:
    n=int(cc.loc["M0","n_"+group])-int(donors.query("group == @group").donors.sum())
    donors.loc[len(donors)]=["Missing center",group,n]
collect("A",donors)
collect("B",models)
# C: exact original-vs-adjusted Core279 pairs, separately for each method.
sc=effects.query("baseline == 'Primary' and adjusted in ['M2_CENTER','M3_CENTER_BMI'] and signature == 'Core279'").copy()
sc_stats=[]
for model in ["M2_CENTER","M3_CENTER_BMI"]:
    for method in methods:
        sel=sc.query("adjusted == @model and method == @method")
        assert len(sel)==279 and sel.gene_id.is_unique
        q=sel[sel.finite_both]
        assert len(q)==276 and q.same_direction.all()
        rho=float(spearmanr(q.baseline_log2FC,q.adjusted_log2FC).statistic)
        s=summary.query("baseline == 'Primary' and adjusted == @model and signature == 'Core279' and method == @method").iloc[0]
        assert abs(rho-s.spearman)<1e-10
        sc_stats.append(dict(model=model,method=method,comparable=len(q),spearman=rho))
collect("C",sc)
# D: verify matched summary from gene-level comparisons.
for row in matched.itertuples(index=False):
    two=[]
    for method in methods:
        q=effects.query("baseline == @row.baseline and adjusted == @row.center and signature == @row.signature and method == @method")
        q=q[q.finite_both]
        assert len(q)==row.n_tested
        assert int(q.same_direction.sum())==getattr(row,"same_direction_"+method)
        two.append(q.set_index("gene_id").adjusted_FDR)
    joint=(two[0]<.05)&(two[1]<.05)
    # Sign agreement across methods at the adjusted model, not baseline retention.
    d1=effects.query("baseline == @row.baseline and adjusted == @row.center and signature == @row.signature and method == 'DESeq2'").set_index("gene_id")
    d2=effects.query("baseline == @row.baseline and adjusted == @row.center and signature == @row.signature and method == 'edgeR'").set_index("gene_id")
    joint=joint & (np.sign(d1.adjusted_log2FC.reindex(joint.index))==np.sign(d2.adjusted_log2FC.reindex(joint.index)))
    assert int(joint.sum())==row.center_both_FDR05
collect("D",matched)
for panel,sig in [("E","Potassium5"),("F","Proteasome29")]:
    collect(panel,candidate.query("signature == @sig"))
# Colorblind-compatible palette and static publication layout.
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.5,"axes.labelsize":11,
    "axes.titlesize":13,"axes.spines.top":False,"axes.spines.right":False,
    "axes.edgecolor":"#56616b","xtick.color":"#34414b","ytick.color":"#34414b",
    "text.color":"#16232d","pdf.fonttype":42,"ps.fonttype":42,"savefig.facecolor":"white"})
blue="#0072B2"; orange="#D55E00"; teal="#007F74"; gray="#89939C"; dark="#16232d"
fig=plt.figure(figsize=(14.6,17.4),facecolor="white")
outer=fig.add_gridspec(3,2,height_ratios=[3.0,3.45,6.35],left=.14,right=.965,top=.905,bottom=.074,hspace=.48,wspace=.24)
fig.text(.055,.977,"Sensitivity to procurement-center adjustment",fontsize=23,fontweight="bold",va="top")
fig.text(.055,.947,"GSE221156  •  T2D versus ND  •  Common complete-case universe: 17,264 genes, 26 donors",fontsize=12,color="#485762",va="top")
def title(ax,letter,txt):
    ax.set_title(txt,loc="left",fontweight="bold",pad=13)
    ax.text(-.115,1.05,letter,transform=ax.transAxes,fontsize=16,fontweight="bold",va="bottom",ha="left")
# A
ax=fig.add_subplot(outer[0,0]); title(ax,"A","Donor distribution by procurement center")
centers=["Miami","Scharp-Lacy","Southern California IsletCell Resource Center","UPenn","Wisconsin","Missing center"]
labels=["Miami","Scharp–Lacy","Southern Calif. ICRC","UPenn","Wisconsin","Center unavailable"]
tab=donors.pivot(index="center",columns="group",values="donors").loc[centers]
yy=np.arange(len(centers))
for group,offset,color in [("ND",-.17,blue),("T2D",.17,orange)]:
    bars=ax.barh(yy+offset,tab[group],height=.29,color=color,label=group)
    for i,b in enumerate(bars):
        if i==len(centers)-1: b.set_hatch("////"); b.set_alpha(.5)
        ax.text(b.get_width()+.12,b.get_y()+b.get_height()/2,str(int(b.get_width())),va="center",fontsize=9)
ax.set_yticks(yy,labels); ax.invert_yaxis(); ax.set_xlim(0,8.5);ax.set_xlabel("Donors"); ax.set_xticks(range(0,9,2))
ax.grid(axis="x",alpha=.15); ax.set_axisbelow(True); ax.legend(frameon=False,loc="lower right",ncol=2)
ax.text(0,-.24,"Known center: 14 ND + 12 T2D; missing: 3 ND + 5 T2D.",transform=ax.transAxes,fontsize=9.5)
# B
ax=fig.add_subplot(outer[0,1]); title(ax,"B","Joint differential-expression support")
vals=models.set_index("model").joint_FDR05_same_direction
for xx,model,col in zip([0,1,2.6,3.6],["M0_CC","M2_CENTER","M1_CC","M3_CENTER_BMI"],[gray,teal,gray,teal]):
    v=int(vals[model]); ax.bar(xx,v,width=.69,color=col); ax.text(xx,v+8,str(v),ha="center",fontweight="bold")
ax.set_xticks([0,1,2.6,3.6],["M0\nNo center","M2\n+ Center","M1\n+ BMI","M3\n+ BMI + center"])
ax.set_ylabel("Joint FDR < 0.05 genes");ax.set_ylim(0,345);ax.grid(axis="y",alpha=.18);ax.set_axisbelow(True)
ax.text(.5,-.28,"Same 26 donors and 17,264 genes in all four models.\nFull-cohort primary: 913 joint DE genes (34 donors; separate universe).",ha="center",transform=ax.transAxes,fontsize=9.5)
# C: scatter subpanels with two methods, both plotted at identical axis limits.
cg=outer[1,0].subgridspec(1,2,wspace=.18)
finite=sc[sc.finite_both]
vmin=min(finite.baseline_log2FC.min(),finite.adjusted_log2FC.min());vmax=max(finite.baseline_log2FC.max(),finite.adjusted_log2FC.max())
pad=.05*(vmax-vmin);rng=(vmin-pad,vmax+pad)
for j,(model,label) in enumerate([("M2_CENTER","M2: + center"),("M3_CENTER_BMI","M3: + center + BMI")]):
    ax=fig.add_subplot(cg[0,j]); 
    if j==0:
        ax.text(-.22,1.22,"C",transform=ax.transAxes,fontsize=16,fontweight="bold",va="bottom")
        ax.text(0,1.22,"Core279: full-cohort versus adjusted effects",transform=ax.transAxes,fontsize=13,fontweight="bold",va="bottom")
    ax.set_title(label,fontsize=10.5,pad=8)
    ax.plot(rng,rng,ls="--",lw=.9,color=gray,zorder=0); ax.axvline(0,color="#CBD1D6",lw=.65);ax.axhline(0,color="#CBD1D6",lw=.65)
    for method,color,marker in [("edgeR",orange,"x"),("DESeq2",blue,"o")]:
        q=finite.query("adjusted == @model and method == @method")
        ax.scatter(q.baseline_log2FC,q.adjusted_log2FC,s=13,alpha=.52,marker=marker,color=color,linewidths=.6,label=method,rasterized=False)
    ax.set(xlim=rng,ylim=rng,aspect="equal")
    if j==0: ax.set_ylabel("Adjusted log₂FC")
    else: ax.tick_params(labelleft=False)
    ax.set_xlabel("Primary log₂FC")
    stats={z["method"]:z["spearman"] for z in sc_stats if z["model"]==model}
    ax.text(.04,.96,f"ρ DS = {stats['DESeq2']:.3f}\nρ ER = {stats['edgeR']:.3f}",transform=ax.transAxes,va="top",fontsize=9,bbox=dict(facecolor="white",edgecolor="none",alpha=.88,pad=2))
    if j==0:
        handles=[Line2D([],[],linestyle="",marker="o",markersize=5,color=blue,label="DESeq2"),Line2D([],[],linestyle="",marker="x",markersize=5,color=orange,label="edgeR")]
        ax.legend(handles=handles,frameon=False,loc="lower left",fontsize=8.5)
        ax.text(0,-.29,"276/279 comparable; 276/276 same direction in each method\nand adjusted model.",transform=ax.transAxes,fontsize=9.3,clip_on=False)
# D: compact numeric comparison, denominator explicit; methods shown separately where one reverses.
ax=fig.add_subplot(outer[1,1]); title(ax,"D","Matched-pair stability of frozen signatures");ax.axis("off")
ax.text(.31,.91,"M0 → M2",weight="bold",fontsize=10.5,transform=ax.transAxes)
ax.text(.65,.91,"M1 → M3",weight="bold",fontsize=10.5,transform=ax.transAxes)
# Two rows of headings above five data rows.
xpos=[.01,.36,.49,.69,.79,.92]
ax.text(.01,.79,"Signature\n(available)",fontsize=9,transform=ax.transAxes,weight="bold",va="center")
for xx,lab in [(xpos[1],"Same sign\nDS / ER"),(xpos[2],"Joint\nFDR"),(xpos[3],"Same sign\nDS / ER"),(xpos[5],"Joint\nFDR")]:
    ax.text(xx,.79,lab,transform=ax.transAxes,ha="center",va="center",fontsize=9,weight="bold")
for i,sig in enumerate(sig_order):
    p=matched.query("signature == @sig and center == 'M2_CENTER'").iloc[0];q=matched.query("signature == @sig and center == 'M3_CENTER_BMI'").iloc[0]
    y=.676-i*.128
    if i%2==0: ax.add_patch(plt.Rectangle((0,y-.055),.98,.11,transform=ax.transAxes,facecolor="#F1F4F5",edgecolor="none"))
    n=int(p.n_tested)
    ax.text(.01,y,f"{sig} ({n})",transform=ax.transAxes,va="center",fontsize=8.7,weight="bold" if sig=="Core279" else "normal")
    ax.text(xpos[1],y,f"{p.same_direction_DESeq2} / {p.same_direction_edgeR}",transform=ax.transAxes,ha="center",va="center",fontsize=8.7)
    ax.text(xpos[2],y,str(p.center_both_FDR05),transform=ax.transAxes,ha="center",va="center",fontsize=10)
    ax.text(xpos[3],y,f"{q.same_direction_DESeq2} / {q.same_direction_edgeR}",transform=ax.transAxes,ha="center",va="center",fontsize=8.7,color=orange if q.same_direction_DESeq2!=q.same_direction_edgeR else dark)
    ax.text(xpos[5],y,str(q.center_both_FDR05),transform=ax.transAxes,ha="center",va="center",fontsize=10)
ax.text(0,-.065,"Same sign: counts for DESeq2 / edgeR versus matched baseline.\nJoint FDR: significant in both methods with matching signs in adjusted model.",transform=ax.transAxes,fontsize=9.1,va="top")
# E/F: separate color scales (potassium positive-only, proteasome small signed effects).
def heatmap(ax,sig,letter,heading,cmap,norm):
    ax.text(0,1.09,heading,transform=ax.transAxes,fontsize=13,fontweight="bold",va="bottom")
    ax.text(-.115,1.09,letter,transform=ax.transAxes,fontsize=16,fontweight="bold",va="bottom")
    q=candidate.query("signature == @sig")
    g=q[q.model=="Primary"].sort_values("DESeq2_log2FC",ascending=(sig=="Proteasome29"))
    genes=g.gene_symbol.tolist(); ids=g.gene_id.tolist()
    z=[]; stars=[]
    for model in model_order:
        t=q[q.model==model].set_index("gene_id").loc[ids]
        for method in methods:
            z.append(t["DESeq2_log2FC" if method=="DESeq2" else "edgeR_log2FC"].to_numpy())
            stars.append(t.joint_FDR05_same_direction.to_numpy())
    z=np.array(z).T;stars=np.array(stars).T
    im=ax.imshow(z,aspect="auto",cmap=cmap,norm=norm,interpolation="nearest")
    ax.set_yticks(range(len(genes)),genes,fontsize=9 if sig=="Proteasome29" else 11)
    ax.set_xticks(np.arange(10),["DS","ER"]*5,fontsize=8.5)
    ax.tick_params(length=0)
    for k,name in enumerate(short):
        ax.text(2*k+.5,1.015,name,ha="center",va="bottom",transform=ax.get_xaxis_transform(),fontsize=9,fontweight="bold")
    for xline in [1.5,3.5,5.5,7.5]: ax.axvline(xline,color="white",lw=1.25)
    for yy,xx in zip(*np.where(stars)):
        ax.plot(xx,yy,marker="o",markersize=3.6,markeredgewidth=.5,markeredgecolor="white",markerfacecolor=dark,linestyle="none")
    for spine in ax.spines.values(): spine.set_visible(False)
    return im, genes
# E upper area, explanatory KCNAB2 inset below.
eg=outer[2,0].subgridspec(3,1,height_ratios=[2.5,.35,3.0],hspace=.5)
ax=fig.add_subplot(eg[0]); cmap=LinearSegmentedColormap.from_list("potassium",["#FFF5DD","#E99745","#953C10"])
im,_=heatmap(ax,"Potassium5","E","Potassium-channel signature",cmap,Normalize(0,1.8))
# Move title above the model headers.
ax.texts[0].set_y(1.15); ax.texts[1].set_y(1.15)
cbax=fig.add_subplot(eg[1]); cb=fig.colorbar(im,cax=cbax,orientation="horizontal",ticks=[0,.6,1.2,1.8]);cb.set_label("log₂FC (T2D − ND)")
ax=fig.add_subplot(eg[2]); ax.axis("off")
ax.text(0,.97,"KCNAB2 remains jointly significant",fontsize=13,fontweight="bold",va="top")
ax.text(0,.81,"Center-adjusted model",fontsize=10,weight="bold")
ax.text(.6,.81,"DESeq2 FDR",fontsize=10,ha="center",weight="bold");ax.text(.87,.81,"edgeR FDR",fontsize=10,ha="center",weight="bold")
for idx,(model,lab) in enumerate([("M2_CENTER","M2: center"),("M3_CENTER_BMI","M3: center + BMI")]):
    q=significant.query("model == @model").iloc[0];u=.66-idx*.15
    ax.add_patch(plt.Rectangle((0,u-.045),.99,.115,facecolor="#F0F5F5",edgecolor="none",transform=ax.transAxes))
    ax.text(.02,u,lab,va="center",fontsize=10.5);ax.text(.6,u,f"{q.DESeq2_FDR_no_independent_filter:.4f}",ha="center",va="center",fontsize=10.5);ax.text(.87,u,f"{q.edgeR_FDR:.4f}",ha="center",va="center",fontsize=10.5)
ax.text(0,.28,"All five genes retain positive estimated effects.\nOnly KCNAB2 meets joint FDR < 0.05 in both\ncenter-adjusted models.",fontsize=10.5,va="top",linespacing=1.45)
# F taller heatmap
fg=outer[2,1].subgridspec(2,1,height_ratios=[5.75,.29],hspace=.17)
ax=fig.add_subplot(fg[0]);cmap=LinearSegmentedColormap.from_list("proteasome",["#17659D","#FFFFFF","#CE6A1C"])
im,genes=heatmap(ax,"Proteasome29","F","Proteasome signature",cmap,TwoSlopeNorm(vmin=-.35,vcenter=0,vmax=.35))
ax.texts[0].set_y(1.07);ax.texts[1].set_y(1.07)
idx=genes.index("PSMA3");ax.get_yticklabels()[idx].set_color(orange);ax.get_yticklabels()[idx].set_weight("bold")
cbax=fig.add_subplot(fg[1]);cb=fig.colorbar(im,cax=cbax,orientation="horizontal",ticks=[-.35,-.175,0,.175,.35]);cb.set_label("log₂FC (T2D − ND); different scale from E")
fig.text(.055,.035,"Model key: Primary = full 34-donor model; M0 = complete-case baseline; M1 = baseline + BMI; M2 = baseline + center; M3 = baseline + BMI + center.",fontsize=9.2)
fig.text(.055,.021,"DS, DESeq2; ER, edgeR.  ● Gene meets FDR < 0.05 in both methods with matching signs (both cells marked).  PSMA3 changes sign near zero in M3 (DESeq2).",fontsize=9.2)
fig.savefig(out/"FigureS_center_sensitivity.pdf")
fig.savefig(out/"FigureS_center_sensitivity.png",dpi=300)
fig.savefig(out/"FigureS_center_sensitivity.tiff",dpi=600,pil_kwargs={"compression":"tiff_lzw"})
plt.close(fig)
pd.concat(source,ignore_index=True,sort=False).to_csv(out/"center_figure_source_data.tsv",sep="\t",index=False,na_rep="NA")
validation={"checkpoint_entries_verified":len(verified),"checkpoint_entries_not_in_supplied_root":unavailable,
    "input_sha256":{k:digest(v) for k,v in paths.items()},"donors":{"ND":14,"T2D":12,"missing_center":8},
    "joint_DEG_counts":gate["model_joint_DEG_counts"],"core279_comparisons":sc_stats,
    "core279_same_direction_per_method_per_model":276,"potassium_joint_significant_in_both_center_models":["KCNAB2"],
    "proteasome_joint_significant_center_models":0,"matched_proteasome_sign_reversal":"PSMA3 / DESeq2 / M1 to M3",
    "source_rows":sum(len(x) for x in source),"data_validation_pass":True,"model_refit":False,
    "formal_equivalence_established":False,"coefficient_uncertainty_available":False,"independent_replication_established":False}
(out/"center_figure_validation.json").write_text(json.dumps(validation,indent=2)+"\n")
print(json.dumps(validation,indent=2))
