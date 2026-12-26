# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/validation/audit_GSE153855_PRSS1.py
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
import gzip
import json
import numpy as np
import pandas as pd

base = Path("data/raw/validation/GSE153855")
out = Path("reports/reproducibility")

ann = pd.read_csv(
    out / "GSE153855_annotation_concordance.tsv",
    sep="\t"
).sort_values("combined_column_1based").reset_index(drop=True)

assert len(ann) == 3383
assert ann.combined_column_1based.tolist() == list(range(1, 3384))
assert ann.Donor.eq(ann.matched_donor).all()

library_sizes = np.zeros(len(ann))
counts = {}

with gzip.open(
    base / "GSE153855_Expression_counts_HQ_allsamples.txt.gz",
    "rt"
) as f:
    for line in f:
        fields = line.replace("\r", "").rstrip("\n").split("\t")

        assert len(fields) == len(ann) + 1

        gene = fields[0]
        values = np.asarray(fields[1:], dtype=np.float64)

        assert np.isfinite(values).all()
        assert (values >= 0).all()

        library_sizes += values

        if gene in {"PRSS1", "PRSS1##1"}:
            assert gene not in counts
            counts[gene] = values

assert set(counts) == {"PRSS1", "PRSS1##1"}
assert (library_sizes > 0).all()

rows = []

for gene, values in counts.items():
    normalized = np.log1p(values / library_sizes * 1e6)

    for cell_type in sorted(ann.CellType.unique()):
        mask = ann.CellType.eq(cell_type).to_numpy()

        rows.append({
            "feature": gene,
            "cell_type": cell_type,
            "n_cells": int(mask.sum()),
            "total_counts": int(values[mask].sum()),
            "mean_log1p_CPM": float(normalized[mask].mean()),
            "detection_percent": float(
                100 * (values[mask] > 0).mean()
            )
        })

result = pd.DataFrame(rows)

result.to_csv(
    out / "GSE153855_PRSS1_suffix_audit.tsv",
    sep="\t", index=False
)

active = result[result.feature.eq("PRSS1##1")]

maximum = active.mean_log1p_CPM.max()

top = active.loc[
    active.mean_log1p_CPM.eq(maximum), "cell_type"
].tolist()

report = {
    "unsuffixed_total_counts": int(counts["PRSS1"].sum()),
    "suffixed_total_counts": int(counts["PRSS1##1"].sum()),
    "suffixed_detected_cells": int(
        (counts["PRSS1##1"] > 0).sum()
    ),
    "highest_mean_cell_types": top,
    "exocrine_marker_concordant": (
        maximum > 0 and top == ["Exocrine"]
    )
}

(out / "GSE153855_PRSS1_suffix_audit.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print(result.to_string(index=False))
print(json.dumps(report, indent=2))
