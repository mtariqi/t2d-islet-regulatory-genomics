#!/usr/bin/env python3
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/validation/classify_GSE153855_sex_patterns.py
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

"""V26 exploratory thresholds chosen after marker inspection, not prespecified."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

def classify(d):
    markers = ["XIST","RPS4Y1","DDX3Y","KDM5D","UTY","EIF1AY","USP9Y"]
    y_genes = markers[1:]
    assert len(d)==77 and not d.duplicated(["donor","marker"]).any()
    assert set(d.marker)==set(markers)
    p = d.pivot(index="donor",columns="marker",values="detection_fraction")
    assert len(p)==11 and p[markers].notna().all().all()
    assert np.isfinite(p[markers]).all().all() and ((p[markers]>=0)&(p[markers]<=1)).all().all()
    rows=[]
    for donor,r in p.iterrows():
        n_y_high = int((r[y_genes]>=.25).sum())
        if r.XIST<=.05 and n_y_high>=4:
            call="XY_like"
        elif r.XIST>=.25 and r[y_genes].max()<=.05:
            call="XX_like"
        else:
            call="Unresolved"
        rows.append({"donor":donor,"inferred_sex_pattern":call,
                     "XIST_detection_fraction":r.XIST,
                     "Y_markers_detected_ge25pct":n_y_high,
                     "max_Y_detection_fraction":r[y_genes].max(),
                     "classification_source":"RNA_expression_markers",
                     "reported_sex_verified":False})
    out=pd.DataFrame(rows)
    assert out.donor.is_unique
    assert out.inferred_sex_pattern.value_counts().to_dict()=={"XY_like":6,"XX_like":5}
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out-dir",type=Path,default=Path("reports/reproducibility/GSE153855_sex_audit"))
    a=p.parse_args()
    out=classify(pd.read_csv(a.out_dir/"sex_marker_evidence.tsv",sep="\t"))
    out.to_csv(a.out_dir/"inferred_donor_sex_patterns.tsv",sep="\t",index=False)
    print(out.to_string(index=False))
    print("PASS: 11 expression patterns (6 XY-like, 5 XX-like); not verified donor sex.")

if __name__=="__main__":
    main()
