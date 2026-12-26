#!/usr/bin/env python3
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/literature/compare_bandesh.py
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

"""Descriptive same-dataset comparison; excludes all ambiguous source IDs."""
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, spearmanr

root = Path('data/processed/literature/v26_signatures')
source = Path('data/external/bandesh2026_beta_T2DvsND_EV7.tsv')
out = Path('results/literature/gene_overlap')
out.mkdir(parents=True, exist_ok=True)
def require(ok, message):
    if not ok: raise ValueError(message)
def load(p):
    d = pd.read_csv(p, sep='\t')
    d['gene_id'] = d.gene_id.astype('string').str.strip().str.replace(r'\.\d+$', '', regex=True)
    require(d.gene_id.str.fullmatch(r'ENSG\d+').fillna(False).all(), f'Invalid IDs: {p}')
    return d
def unique(d, name):
    require(d.gene_id.is_unique, f'Duplicate IDs: {name}')
    return d
b = load(source)
require(len(b)==22492, 'Unexpected source row count')
require(set(b.comparison)=={'T2D-ND'}, 'Unexpected contrast')
require(np.isfinite(b.logFC).all() and b.FDR.between(0,1).all(), 'Invalid source statistics')
mask = b.gene_id.duplicated(keep=False)
excluded = b.loc[mask].copy()
ambiguous = set(excluded.gene_id)
require(len(excluded)==118 and len(ambiguous)==59, 'Unexpected ambiguity counts')
clean = unique(b.loc[~mask].copy(), 'Bandesh')
u = unique(load(root/'Primary_tested_universe.tsv'), 'universe')
require(len(u)==17352, 'Unexpected universe size')
V = set(u.gene_id)
U = V & set(clean.gene_id)
B = U & set(clean.loc[clean.FDR<.05,'gene_id'])
N,K = len(U),len(B)
require(N>0 and K>0, 'Empty common universe or DEG set')
specs = {'Primary913':(913,'DESeq2_log2FC'),'Core285':(285,'primary_DESeq2_log2FC'),'Core279':(279,'discovery_log2FC'),'Potassium5':(5,'discovery_log2FC'),'Proteasome29':(29,'DESeq2_log2FC')}
rows=[]; details={}; sets={}
for name,(size,fc) in specs.items():
    d=unique(load(root/f'{name}.tsv'),name)
    require(len(d)==size and set(d.gene_id)<=V, f'Invalid membership: {name}')
    require(np.isfinite(d[fc]).all(), f'Invalid effects: {name}')
    S=set(d.gene_id); sets[name]=S; A=S&U; O=A&B; n,x=len(A),len(O)
    m=d[['gene_id','gene_symbol',fc]].merge(clean[['gene_id','gene','logFC','FDR']],on='gene_id',how='left',validate='one_to_one')
    m['mapping_status']=np.select([m.gene_id.isin(ambiguous),m.gene_id.isin(U)],['ambiguous_excluded','comparable'],default='absent_from_source')
    m['bandesh_DEG']=pd.Series(pd.NA,index=m.index,dtype='boolean')
    m['same_direction']=pd.Series(pd.NA,index=m.index,dtype='boolean')
    ok=m.gene_id.isin(U)
    m.loc[ok,'bandesh_DEG']=m.loc[ok,'FDR']<.05
    m.loc[ok,'same_direction']=np.sign(m.loc[ok,fc])==np.sign(m.loc[ok,'logFC'])
    shared=m.loc[ok]; sig=m.loc[m.gene_id.isin(O)]
    expected=n*K/N
    rho=spearmanr(shared[fc],shared.logFC).statistic if n>=3 and shared[fc].nunique()>1 and shared.logFC.nunique()>1 else np.nan
    rows.append(dict(signature=name,signature_size=size,common_universe=N,bandesh_DEGs_in_universe=K,comparable_genes=n,ambiguous_excluded=len(S&ambiguous),absent_from_source=len(S-set(b.gene_id)),observed_overlap=x,expected_overlap=expected,overlap_fraction=x/n if n else np.nan,jaccard=x/len(A|B),fold_enrichment=x/expected if expected else np.nan,same_direction_all_comparable=int(shared.same_direction.sum()),same_direction_significant_overlap=int(sig.same_direction.sum()),spearman_rho=rho,hypergeom_log_p=hypergeom.logsf(x-1,N,K,n),inference_scope='descriptive_shared_donors'))
    details[name]=m
require(sets['Potassium5']<=sets['Core279']<=sets['Core285']<=sets['Primary913'],'Signature hierarchy failed')
summary=pd.DataFrame(rows)
excluded.to_csv(out/'bandesh_ambiguous_records.tsv',sep='\t',index=False)
clean.to_csv(out/'bandesh_unambiguous.tsv',sep='\t',index=False)
for name,m in details.items(): m.to_csv(out/f'{name}_vs_Bandesh.tsv',sep='\t',index=False)
summary.to_csv(out/'bandesh_ensembl_overlap_summary.tsv',sep='\t',index=False)
inputs=[source,root/'Primary_tested_universe.tsv',*[root/f'{s}.tsv' for s in specs]]
audit=dict(source_rows=len(b),ambiguous_ids=len(ambiguous),excluded_rows=len(excluded),retained_rows=len(clean),significant_excluded_rows=int((excluded.FDR<.05).sum()),ambiguous_ids_in_v26_universe=len(V&ambiguous),common_universe=N,bandesh_DEGs_in_universe=K,policy='exclude_all_duplicate_normalized_ID_groups',independent_replication=False,inputs_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs})
(out/'bandesh_mapping_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
print(json.dumps(audit,indent=2)); print(summary.to_string(index=False)); print('PASS: Five descriptive signature comparisons completed')
