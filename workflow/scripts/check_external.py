# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       workflow/scripts/check_external.py
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

import json, sys
from pathlib import Path
f,a,d,m,s=[json.loads(Path(x).read_text()) for x in sys.argv[1:6]]
assert f['status_counts']=={'unique_cell_match':3383} and f['duplicate_source_assignments']==0 and f['n_shared_genes']==30558 and f['n_source_wells']==4224
assert a['annotation_concordance_verified'] and a['beta_cells_concordant']==555 and a['donor_concordant_cells']==3383
assert d['GEO_disease_metadata_concordance_verified'] and d['concordant_donors']==11 and d['ND_donors']==6 and d['T2D_donors']==5
expected=dict(INS='Beta',IAPP='Beta',GCG='Alpha',SST='Delta',PPY='Gamma',GHRL='Epsilon',AMY2A='Exocrine',KRT19='Ductal',KRT7='Ductal')
assert not m['missing_markers'] and all(m['highest_mean_cell_type'][k]==v for k,v in expected.items())
assert s['exocrine_marker_concordant'] and s['unsuffixed_total_counts']==0 and s['suffixed_total_counts']==9780906
Path(sys.argv[6]).write_text(json.dumps(dict(pass_source_validation=True,donor_cells=3383,beta_cells=555,disease_donors=11,marker_agreement=9,supplementary_PRSS1=True,independent_clinical_diagnosis=False,independent_cell_classification=False),indent=2)+'\n')
