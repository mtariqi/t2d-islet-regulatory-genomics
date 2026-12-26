# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/figures/make_bandesh_concordance.py
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

import argparse,json,hashlib
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--out',type=Path,default=Path('figures/manuscript'));a=p.parse_args(); a.out.mkdir(parents=True,exist_ok=True)
b=a.root/'results/literature/gene_overlap'; read=lambda n:pd.read_csv(b/(n+'.tsv'),sep='\t')
s=read('bandesh_ensembl_overlap_summary'); names=['Primary913','Core285','Core279','Potassium5','Proteasome29'];s=s.set_index('signature').loc[names].reset_index(); tables={}; checks=[]
for r in s.itertuples():
 d=read(r.signature+'_vs_Bandesh'); x=next(c for c in d if c in ['DESeq2_log2FC','primary_DESeq2_log2FC','discovery_log2FC']);d=d.rename(columns={x:'discovery_effect'});q=d[d.mapping_status=='comparable']; k=int((q.FDR<.05).sum());rho=float(spearmanr(q.discovery_effect,q.logFC).statistic);direction=int((np.sign(q.discovery_effect)==np.sign(q.logFC)).sum());assert d.gene_id.is_unique and len(d)==r.signature_size and len(q)==r.comparable_genes and k==r.observed_overlap and direction==r.same_direction_all_comparable and np.isclose(rho,r.spearman_rho);assert np.isclose(r.expected_overlap,len(q)*r.bandesh_DEGs_in_universe/r.common_universe);tables[r.signature]=d;checks.append(dict(signature=r.signature,comparable=len(q),significant=k,direction=direction,rho=rho))
c=read('Core285_remaining_candidate_audit');q=c[c.mapping_status=='comparable'];bins=[int(((q.FDR>=.05)&(q.FDR<.1)).sum()),int(((q.FDR>=.1)&(q.FDR<.2)).sum()),int((q.FDR>=.2).sum()),int((c.mapping_status!='comparable').sum())];assert len(c)==30 and sum(bins)==30 and len(q)==25; lodo=int(c.strict_LODO_supported.sum());assert lodo==27
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.titleweight':'bold'});fig,axs=plt.subplots(3,2,figsize=(10,11),layout='constrained');blue='#2166ac';orange='#d18b32';gray='#a8adb4';green='#16836c'
def title(ax,t):ax.set_title(t,loc='left',pad=10)
ax=axs[0,0];title(ax,'A  Signature overlap');v=s.observed_overlap.to_numpy();n=s.comparable_genes.to_numpy()-v;u=s.signature_size.to_numpy()-s.comparable_genes.to_numpy();total=s.signature_size.to_numpy();y=np.arange(5)
for z,left,col,lab in [(v,np.zeros(5),blue,'FDR < 0.05'),(n,v,orange,'FDR ≥ 0.05'),(u,v+n,gray,'Unmatched')]:ax.barh(y,100*z/total,left=100*left/total,color=col,label=lab)
ax.set_yticks(y,names);ax.invert_yaxis();ax.set_xlim(0,120);ax.set_xlabel('% of full signature');ax.legend(fontsize=7,loc='lower center',bbox_to_anchor=(.5,-.35),ncol=3,frameon=False)
for i,r in enumerate(s.itertuples()):ax.text(102,i,f'{r.observed_overlap}/{r.comparable_genes}',va='center',fontsize=8)
def scatter(ax,name,label):
 d=tables[name];d=d[d.mapping_status=='comparable'];title(ax,label);lo=min(d.discovery_effect.min(),d.logFC.min(),0);hi=max(d.discovery_effect.max(),d.logFC.max(),0);pad=(hi-lo)*.08;lim=(lo-pad,hi+pad);ax.plot(lim,lim,'--',color='0.6',lw=1);ax.axhline(0,color='0.85',lw=.6);ax.axvline(0,color='0.85',lw=.6)
 for flag,col in [(False,orange),(True,blue)]:
  z=d[(d.FDR<.05)==flag];ax.scatter(z.discovery_effect,z.logFC,s=18,c=col,alpha=.8,edgecolors='none')
 ax.set(xlim=lim,ylim=lim,xlabel='Discovery log₂ fold change',ylabel='Bandesh log₂ fold change');ax.set_aspect('equal',adjustable='box');r=s.set_index('signature').loc[name];ax.text(.04,.96,f'n = {len(d)}; Spearman ρ = {r.spearman_rho:.4f}\n{int(r.same_direction_all_comparable)}/{len(d)} same direction',transform=ax.transAxes,va='top',fontsize=8,bbox=dict(facecolor='white',edgecolor='none',alpha=.9))
scatter(axs[0,1],'Core285','B  Core285 effect concordance');ax=axs[1,0];title(ax,'C  Core285 observed vs expected');r=s.set_index('signature').loc['Core285'];bars=ax.bar(['Expected','Observed'],[r.expected_overlap,r.observed_overlap],color=[gray,blue],width=.55);ax.bar_label(bars,labels=[f'{r.expected_overlap:.2f}',str(r.observed_overlap)],padding=3);ax.set_ylim(0,300);ax.set_ylabel('Overlapping significant genes');ax.text(.05,.94,f'{r.fold_enrichment:.2f}× descriptive enrichment',transform=ax.transAxes,va='top',fontsize=8)
ax=axs[1,1];title(ax,'D  Potassium-channel signature');d=tables['Potassium5'];y=np.arange(len(d));ax.barh(y-.17,d.discovery_effect,height=.3,color=blue,label='Discovery');ax.barh(y+.17,d.logFC,height=.3,color=green,label='Bandesh');ax.set_yticks(y,d.gene_symbol);ax.invert_yaxis();ax.set_xlabel('log₂ fold change');ax.legend(frameon=False,fontsize=8);ax.set_xlim(0,max(d.discovery_effect.max(),d.logFC.max())*1.35)
scatter(axs[2,0],'Proteasome29','E  Proteasome effect concordance');ax=axs[2,1];title(ax,'F  Remaining Core285 candidates');labels=['0.05 ≤ FDR < 0.10','0.10 ≤ FDR < 0.20','FDR ≥ 0.20','Unmatched ID'];bars=ax.barh(np.arange(4),bins,color=[orange,orange,orange,gray]);ax.set_yticks(np.arange(4),labels);ax.invert_yaxis();ax.bar_label(bars,padding=3);ax.set_xlim(0,max(bins)*1.3);ax.set_xlabel('Genes');ax.text(.98,.05,f'{lodo}/30 strict LODO support',transform=ax.transAxes,ha='right',fontsize=8)
fig.suptitle('Analytical concordance with published beta-cell differential expression\nShared discovery dataset; not independent replication',fontsize=13,fontweight='bold');stem=a.out/'FigureS_Bandesh_concordance';fig.savefig(stem.with_suffix('.pdf'));fig.savefig(stem.with_suffix('.png'),dpi=300);fig.savefig(stem.with_suffix('.tiff'),dpi=600,pil_kwargs={'compression':'tiff_lzw'});plt.close(fig)
pd.concat([d.assign(signature=k) for k,d in tables.items()],ignore_index=True).merge(c[['gene_id','strict_LODO_supported']],on='gene_id',how='left').to_csv(a.out/'bandesh_figure_source_data.tsv',sep='\t',index=False)
report=dict(signature_checks=checks,candidate_FDR_bins=bins,strict_LODO_supported=lodo,shared_dataset=True,independent_replication=False,pass_numerical_checks=True);(a.out/'bandesh_figure_validation.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
