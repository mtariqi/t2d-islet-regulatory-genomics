#!/usr/bin/env python3
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/validation/verify_GSE153855_sex_regeneration.py
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

"""Compare independently regenerated tables to frozen, previously audited tables."""
import argparse
from pathlib import Path
import pandas as pd

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("regenerated",type=Path)
p.add_argument("--baseline",type=Path,default=Path("reports/reproducibility/GSE153855_sex_audit"))
args=p.parse_args()
for name,keys in [
    ("sex_marker_evidence.tsv",["donor","marker"]),
    ("inferred_donor_sex_patterns.tsv",["donor"]),
]:
    a=pd.read_csv(args.baseline/name,sep="\t").sort_values(keys).reset_index(drop=True)
    b=pd.read_csv(args.regenerated/name,sep="\t").sort_values(keys).reset_index(drop=True)
    assert not a.duplicated(keys).any() and not b.duplicated(keys).any()
    pd.testing.assert_frame_equal(a,b,check_exact=False,rtol=1e-12,atol=1e-12)
    print(f"PASS: {name}: {len(a)} rows, identifiers and classifications unchanged; numeric tolerance 1e-12")
