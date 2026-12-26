# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/validation/audit_GSE153855_disease.py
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
import csv
import json
import re
import pandas as pd

base = Path("data/raw/validation/GSE153855")
out = Path("reports/reproducibility")
out.mkdir(parents=True, exist_ok=True)

metadata = {}

with gzip.open(
    base / "GSE153855_series_matrix.txt.gz", "rt"
) as f:
    for line in f:
        if not line.startswith("!Sample_"):
            continue

        row = next(csv.reader([line], delimiter="\t"))

        if row[0] in [
            "!Sample_title",
            "!Sample_geo_accession"
        ]:
            metadata[row[0]] = row[1:]

        elif row[0] == "!Sample_characteristics_ch1":
            if all(
                x.startswith("disease state:")
                for x in row[1:]
            ):
                metadata["disease"] = row[1:]

titles = metadata["!Sample_title"]
accessions = metadata["!Sample_geo_accession"]
diseases = metadata["disease"]

assert len(titles) == len(accessions) == len(diseases) == 11

geo = pd.DataFrame({
    "title": titles,
    "accession": accessions,
    "geo_disease": diseases
})

geo["Donor"] = geo.title.map(
    lambda x: "Sample" + re.fullmatch(
        r"Donor(\d+)_(control|t2d)", x
    ).group(1)
)

geo["geo_disease"] = geo.geo_disease.map({
    "disease state: non-T2D": "ND",
    "disease state: T2D": "T2D"
})

assert geo.Donor.is_unique
assert geo.accession.is_unique
assert geo.geo_disease.notna().all()

ann = pd.read_csv(
    out / "GSE153855_annotation_concordance.tsv",
    sep="\t"
)

assert len(ann) == 3383
assert ann.Donor.eq(ann.matched_donor).all()
assert ann.groupby("Donor").Disease.nunique().eq(1).all()

ann["annotation_disease"] = ann.Disease.map({
    "normal": "ND",
    "type II diabetes": "T2D"
})

assert ann.annotation_disease.notna().all()

donors = ann.groupby(
    ["Donor", "annotation_disease"]
).size().reset_index(name="n_cells")

audit = geo.merge(
    donors,
    on="Donor",
    how="outer",
    validate="one_to_one",
    indicator=True
)

assert len(audit) == 11
assert audit["_merge"].eq("both").all()

audit["concordant"] = (
    audit.geo_disease == audit.annotation_disease
)

audit.to_csv(
    out / "GSE153855_disease_concordance.tsv",
    sep="\t", index=False
)

report = {
    "n_donors": len(audit),
    "n_cells": int(audit.n_cells.sum()),
    "ND_donors": int(audit.geo_disease.eq("ND").sum()),
    "T2D_donors": int(audit.geo_disease.eq("T2D").sum()),
    "concordant_donors": int(audit.concordant.sum()),
    "discordant_donors": int((~audit.concordant).sum()),
    "concordance_percent": float(
        100 * audit.concordant.mean()
    ),
    "GEO_disease_metadata_concordance_verified": bool(
        audit.concordant.all()
    ),
    "independent_clinical_diagnosis_verified": False
}

(out / "GSE153855_disease_concordance.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print(audit.to_string(index=False))
print(json.dumps(report, indent=2))

assert audit.n_cells.sum() == 3383
assert audit.concordant.all()

print("PASS: GEO disease metadata concordance")
