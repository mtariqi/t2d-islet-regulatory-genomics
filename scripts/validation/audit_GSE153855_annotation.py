# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/validation/audit_GSE153855_annotation.py
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

from pathlib import Path
import gzip, io, json
import pandas as pd
out=Path('reports/reproducibility')
raw=gzip.open('data/raw/validation/GSE153855/GSE153855_Cell_annotation.txt.gz','rb').read()
a=pd.read_csv(io.BytesIO(raw.replace(b'\r',b'')),sep='\t',dtype=str,keep_default_na=False).apply(lambda c:c.str.strip())
assert a.shape==(3383,3) and list(a.columns)==['Donor','Disease','CellType']
assert not a.eq('').any().any() and a.Donor.nunique()==11
assert set(a.Disease)=={'normal','type II diabetes'} and a.groupby('Donor').Disease.nunique().eq(1).all()
m=pd.read_csv(out/'GSE153855_v3_fingerprint_mapping.tsv',sep='\t',keep_default_na=False).sort_values('combined_column_1based').reset_index(drop=True)
assert m.combined_column_1based.tolist()==list(range(1,3384))
assert m.status.eq('unique_cell_match').all() and not m.duplicated(['matched_donor','matched_well']).any()
x=pd.concat([m,a],axis=1); c=x.matched_donor.eq(x.Donor); b=x.CellType.eq('Beta'); x['donor_concordant']=c
assert b.sum()==555
r=dict(n_cells=len(x),n_donors=11,n_beta_cells=int(b.sum()),carriage_returns_removed=raw.count(b'\r'),donor_concordant_cells=int(c.sum()),donor_discordant_cells=int((~c).sum()),donor_concordance_percent=float(100*c.mean()),beta_cells_concordant=int((b&c).sum()),beta_cells_discordant=int((b&~c).sum()),annotation_concordance_verified=bool(c.all()),independent_disease_labels_verified=False,independent_cell_type_labels_verified=False)
x.to_csv(out/'GSE153855_annotation_concordance.tsv',sep='\t',index=False)
x.loc[~c].to_csv(out/'GSE153855_annotation_discrepancies.tsv',sep='\t',index=False)
pd.crosstab(x.Donor,x.matched_donor).to_csv(out/'GSE153855_donor_confusion_matrix.tsv',sep='\t')
(out/'GSE153855_annotation_concordance.json').write_text(json.dumps(r,indent=2)+'\n')
assert c.all(); print(json.dumps(r,indent=2))
