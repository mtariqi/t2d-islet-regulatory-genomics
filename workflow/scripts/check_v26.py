# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       workflow/scripts/check_v26.py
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
import json, hashlib
import numpy as np
import pandas as pd
from scipy.stats import t
R=Path('reports/reproducibility'); O=R/'v26_scientific_validation_gate.json'
O.unlink(missing_ok=True)
B=Path('results/robustness/GSE221156'); C=Path('results/validation/common_covariate')
def read(p): return pd.read_csv(p,sep='\t')
def load(p): return json.loads(p.read_text())
assert load(R/'statistical_validation_gate.json')['pass_statistical_validation'] is True
for manifest in ['prereg_v2.sha256','proteasome29.sha256']:
    for line in (Path('config/gene_sets')/manifest).read_text().splitlines():
        digest,path=line.split(maxsplit=1)
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==digest
q=R/'GSE153855_donor_qc'; d=load(q/'donor_qc.json'); cells=read(q/'cell_qc.tsv'); m=read(q/'donor_marker_contrasts.tsv')
assert len(cells)==3383 and cells.Donor.nunique()==11 and cells.CellType.eq('Beta').sum()==555
assert d['donors_excluded']==0 and not d['sex_concordance_verified'] and not d['missing_markers']
assert len(m)==44 and not m.duplicated(['donor','gene']).any() and set(m.gene)=={'INS','IAPP','GCG','SST'}
assert m.groupby('gene').donor.nunique().eq(11).all()
assert np.isfinite(m.delta_mean_log1p_cpm).all()
c=read(C/'cohort_inputs.tsv'); p=read(C/'exploratory_pooled_estimates.tsv'); cmp=read(C/'exploratory_original_vs_unadjusted.tsv')
assert p.inference_scope.eq("conditional_exploratory_assuming_independence").all() and cmp.inference_scope.eq("conditional_exploratory_assuming_independence").all()
assert load(R/"statistical_validation_gate.json")["primary_pooling_allowed"] is False
assert len(c)==6 and not c.duplicated(['cohort','score']).any() and c.groupby('score').cohort.nunique().eq(2).all()
assert c.n_ND.eq(6).all() and c.n_T2D.eq(4).all() and c.df.eq(8).all()
assert set(c.score)==set(p.score)==set(cmp.score)=={'core279_direction_aware','kchannel5','proteasome29'} and len(p)==len(cmp)==3
for prefix in ['RE','HK','modified_HK']:
    lo,hi,pv=[p[f'{prefix}_{x}'] for x in ['ci_low','ci_high','p']]
    assert np.isfinite(np.column_stack([lo,hi,pv])).all() and (lo<=p.estimate).all() and (p.estimate<=hi).all() and pv.between(0,1).all()
b=B/'proteasome_module_BMI'; x=read(b/'module_regression.tsv'); donors=read(b/'analysis_donors.tsv'); genes=read(b/'primary_significant_genes.tsv')
assert len(x)==2 and set(x.model)=={'matched_without_BMI','BMI_adjusted'} and len(donors)==34 and donors.donor.is_unique
assert donors.disease.value_counts().to_dict()=={'ND':17,'T2D':17}
assert x.n_donors.eq(34).all() and x.n_ND.eq(17).all() and x.n_T2D.eq(17).all() and (x.se>0).all()
assert x.set_index('model').df.to_dict()=={'matched_without_BMI':29,'BMI_adjusted':28}
np.testing.assert_allclose(x.p_value,2*t.sf(abs(x.estimate/x.se),x.df),rtol=1e-7,atol=1e-10)
for col,sign in [('ci_low',-1),('ci_high',1)]: np.testing.assert_allclose(x[col],x.estimate+sign*t.ppf(.975,x.df)*x.se,rtol=1e-7,atol=1e-10)
assert genes.gene_id.is_unique and (genes.DESeq2_FDR_native<.05).all() and (genes.edgeR_FDR<.05).all()
i=B/'chemistry_interaction'; g=read(i/'gene_interaction.tsv'); core=read(i/'core285_interaction.tsv'); s=read(i/'interaction_quantiles.tsv').set_index('method'); a=load(i/'interaction_summary.json'); discord=read(i/'direction_discordant_genes.tsv')
assert len(g)==17352 and len(core)==285 and g.gene_id.is_unique and core.gene_id.is_unique and set(core.gene_id)<=set(g.gene_id)
both=np.ones(len(core),dtype=bool); counts={}; hits={}
for method,col in [('edgeR','edgeR_interaction_logFC'),('DESeq2','DESeq2_interaction_log2FC')]:
    v2=core[f'{method}_T2D_effect_V2']; v3=core[f'{method}_T2D_effect_V3']; z=core[col]; same=np.sign(v2)==np.sign(v3); both &= same.to_numpy()
    np.testing.assert_allclose(z,v2-v3,rtol=1e-7,atol=1e-8)
    f=core[f'{method}_interaction_FDR_core']; gf=g[f'{method}_interaction_FDR']; assert f.between(0,1).all() and gf.between(0,1).all()
    for key,val in [('median_interaction',z.median()),('median_absolute_interaction',z.abs().median()),('q95_absolute_interaction',z.abs().quantile(.95)),('same_direction',same.sum()),('n_FDR_lt_005',(f<.05).sum())]: np.testing.assert_allclose(s.loc[method,key],val,rtol=1e-7,atol=1e-10)
    counts[method]=int((f<.05).sum()); hits[method]=g.loc[gf<.05,'gene_symbol'].tolist()
assert a['same_direction_both_methods']==int(both.sum()) and set(discord.gene_id)==set(core.loc[~both,'gene_id']) and not a['formal_equivalence_established']
module=read(i/'module_interaction.tsv'); assert len(module)==4 and module.p_value.between(0,1).all()
report={'pass_v26_computational_validation':True,'primary_pooling_allowed':False,'formal_replication_verdict_allowed':False,'donor_marker_positive_contrasts':int((m.delta_mean_log1p_cpm>0).sum()),'common_covariate_models':len(c),'BMI_models':len(x),'BMI_significant_genes':genes.gene_symbol.tolist(),'chemistry_core_concordance':int(both.sum()),'core_FDR_hits':counts,'genomewide_FDR_hits':hits,'formal_equivalence_established':False,'statistical_significance_required':False,'publication_readiness_certified':False}
O.write_text(json.dumps(report,indent=2)+'\n'); print(json.dumps(report,indent=2))
