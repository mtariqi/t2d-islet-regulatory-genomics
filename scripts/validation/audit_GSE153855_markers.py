#!/usr/bin/env python3
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/validation/audit_GSE153855_markers.py
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

"""Descriptive pancreatic cell-type marker audit; does not relabel cells."""
import gzip
import json
from pathlib import Path
import numpy as np
import pandas as pd

base = Path('data/raw/validation/GSE153855')
out = Path('reports/reproducibility')
ann = pd.read_csv(out / 'GSE153855_annotation_concordance.tsv', sep='\t')
assert len(ann) == 3383
assert ann['combined_column_1based'].tolist() == list(range(1, 3384))
assert ann['matched_donor'].eq(ann['Donor']).all()
assert ann['CellType'].eq('Beta').sum() == 555
markers = {'INS','IAPP','GCG','SST','PPY','GHRL','PRSS1','AMY2A','KRT19','KRT7'}
counts = {}
lib = np.zeros(len(ann))
with gzip.open(base / 'GSE153855_Expression_counts_HQ_allsamples.txt.gz', 'rt') as f:
    for line in f:
        fields = line.rstrip('\r\n').split('\t')
        assert len(fields) == len(ann) + 1
        gene = fields[0]
        values = np.asarray(fields[1:], dtype=np.float64)
        assert np.isfinite(values).all() and (values >= 0).all()
        lib += values
        if gene in markers:
            assert gene not in counts, f'Duplicate exact marker: {gene}'
            counts[gene] = values
assert (lib > 0).all()
assert counts, 'No marker genes found'
expr = pd.DataFrame(counts).sort_index(axis=1)
normalized = np.log1p(expr.div(lib, axis=0) * 1e6)
means = normalized.groupby(ann['CellType']).mean()
detection = expr.gt(0).groupby(ann['CellType']).mean()
means.to_csv(out / 'GSE153855_marker_alignment.tsv', sep='\t')
detection.to_csv(out / 'GSE153855_marker_detection.tsv', sep='\t')
donor_means = normalized.groupby([ann['Donor'], ann['CellType']]).mean()
donor_means.to_csv(out / 'GSE153855_marker_donor_means.tsv', sep='\t')
report = {'n_cells':len(ann),'n_beta_cells':555,'missing_markers':sorted(markers-set(counts)), 'highest_mean_cell_type':means.idxmax().to_dict(), 'cell_type_counts':ann['CellType'].value_counts().to_dict(), 'independent_cell_type_labels_verified':False, 'interpretation':'Descriptive marker plausibility audit using exact unsuffixed gene symbols; not independent cell classification.'}
(out / 'GSE153855_marker_audit.json').write_text(json.dumps(report, indent=2)+'\n')
print(means.round(3).to_string())
print(json.dumps(report, indent=2))
print('PASS: Marker diagnostic computed; biological interpretation pending.')
