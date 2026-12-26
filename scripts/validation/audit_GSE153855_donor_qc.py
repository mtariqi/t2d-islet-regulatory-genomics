#!/usr/bin/env python3
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/validation/audit_GSE153855_donor_qc.py
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

"""Descriptive donor QC; no donor exclusion or sex assignment."""
import gzip, json, re
from pathlib import Path
import numpy as np
import pandas as pd

base = Path('data/raw/validation/GSE153855')
reports = Path('reports/reproducibility')
out = reports / 'GSE153855_donor_qc'
out.mkdir(parents=True, exist_ok=True)
gate = json.loads((reports/'GSE153855_source_validation_gate.json').read_text())
assert gate['pass_source_validation'] is True
ann = pd.read_csv(reports/'GSE153855_annotation_concordance.tsv', sep='\t')
n = len(ann)
assert n == 3383 and ann.Donor.nunique() == 11
assert ann.combined_column_1based.tolist() == list(range(1,n+1))
assert ann.matched_donor.eq(ann.Donor).all() and ann.CellType.eq('Beta').sum() == 555
assert ann.groupby('Donor').Disease.nunique().eq(1).all()
markers = ['INS','IAPP','GCG','SST','XIST','RPS4Y1','KDM5D','DDX3Y','UTY']
counts = {g:np.zeros(n) for g in markers}
rows = {g:[] for g in markers}
lib = np.zeros(n); detected = np.zeros(n,dtype=np.int64)
nrows = 0
with gzip.open(base/'GSE153855_Expression_counts_HQ_allsamples.txt.gz','rt') as f:
    for line in f:
        fields = line.rstrip('\r\n').split('\t')
        assert len(fields) == n+1
        v = np.asarray(fields[1:],dtype=float)
        assert np.isfinite(v).all() and (v>=0).all() and (v==np.floor(v)).all()
        lib += v; detected += v>0; nrows += 1
        g = re.sub(r'##\d+$','',fields[0])
        if g in counts:
            counts[g] += v; rows[g].append(fields[0])
assert nrows == 30558 and (lib>0).all()
qc = ann[['combined_column_1based','Donor','Disease','CellType']].copy()
qc['library_counts']=lib; qc['detected_features']=detected
qc.to_csv(out/'cell_qc.tsv',sep='\t',index=False)
qc['group']=np.where(qc.CellType.eq('Beta'),'Beta','NonBeta')
summary=[]
for donor, d in qc.groupby('Donor'):
    for group, x in [('All',d),*list(d.groupby('group'))]:
        r=dict(donor=donor,disease=x.Disease.iloc[0],group=group,n_cells=len(x))
        for metric in ['library_counts','detected_features']:
            for q in [0,.05,.25,.5,.75,.95,1]:
                r[f'{metric}_q{int(q*100):02d}']=x[metric].quantile(q)
        summary.append(r)
pd.DataFrame(summary).to_csv(out/'donor_qc_summary.tsv',sep='\t',index=False)
expr=pd.DataFrame({g:np.log1p(v/lib*1e6) for g,v in counts.items() if rows[g]})
raw=pd.DataFrame({g:v for g,v in counts.items() if rows[g]})
marker_summary=[]; contrasts=[]; sex=[]
for donor,d in qc.groupby('Donor'):
    for ct,x in d.groupby('CellType'):
        for g in expr:
            marker_summary.append(dict(donor=donor,cell_type=ct,gene=g,n_cells=len(x),mean_log1p_cpm=expr.loc[x.index,g].mean(),detection_fraction=raw.loc[x.index,g].gt(0).mean()))
    for g,target in [('INS','Beta'),('IAPP','Beta'),('GCG','Alpha'),('SST','Delta')]:
        a=d.index[d.CellType.eq(target)]; b=d.index[~d.CellType.eq(target)]
        if g not in expr or not len(a) or not len(b):
            contrasts.append(dict(donor=donor,gene=g,target=target,n_target=len(a),n_other=len(b),status='not_evaluable')); continue
        delta=expr.loc[a,g].mean()-expr.loc[b,g].mean()
        contrasts.append(dict(donor=donor,gene=g,target=target,n_target=len(a),n_other=len(b),target_mean=expr.loc[a,g].mean(),other_mean=expr.loc[b,g].mean(),delta_mean_log1p_cpm=delta,status='enriched' if delta>0 else 'not_enriched'))
    for g in markers[4:]:
        sex.append(dict(donor=donor,gene=g,n_cells=len(d),feature_rows=len(rows[g]),mean_log1p_cpm=expr.loc[d.index,g].mean() if g in expr else np.nan,detection_fraction=raw.loc[d.index,g].gt(0).mean() if g in raw else np.nan,annotated_sex='unavailable'))
pd.DataFrame(marker_summary).to_csv(out/'donor_celltype_markers.tsv',sep='\t',index=False)
c=pd.DataFrame(contrasts); c.to_csv(out/'donor_marker_contrasts.tsv',sep='\t',index=False)
pd.DataFrame(sex).to_csv(out/'donor_sex_markers.tsv',sep='\t',index=False)
status=pd.crosstab(c.gene,c.status)
report=dict(n_cells=n,n_donors=11,n_beta_cells=555,n_feature_rows=nrows,marker_feature_rows=rows,missing_markers=[g for g in markers if not rows[g]],marker_contrast_status=status.to_dict(orient='index'),sex_concordance_verified=False,independent_cell_classification_verified=False,donors_excluded=0,interpretation='Descriptive QC only; detected features count matrix rows, not unique genes. Marker suffix rows summed for this diagnostic only.')
(out/'donor_qc.json').write_text(json.dumps(report,indent=2)+'\n')
print(status.to_string()); print(json.dumps(report,indent=2)); print('PASS: Donor QC computed; review biological findings before interpretation.')
