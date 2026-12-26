#!/usr/bin/env python3
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/robustness/audit_center_metadata.py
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
import json
import h5py
import numpy as np
import pandas as pd

SOURCE = Path("data/raw/GSE221156/beta_cells.h5ad")

OUT = Path(
    "results/robustness/GSE221156/center_feasibility"
)

OUT.mkdir(parents=True, exist_ok=True)

FIELDS = [
    "donor_id",
    "Center",
    "self_reported_ethnicity",
    "sex",
    "BMI",
    "disease",
    "development_stage",
    "assay",
    "LibraryID"
]

MISSING = {
    "", "na", "nan", "none", "unknown",
    "not reported", "not available",
    "not applicable", "unspecified"
}


def decode(value):

    if isinstance(value, (bytes, np.bytes_)):
        return value.decode("utf-8")

    return value


def read_obs_field(obs, field):

    node = obs[field]

    if isinstance(node, h5py.Dataset):

        return pd.Series(
            [decode(x) for x in node[:]]
        )

    if isinstance(node, h5py.Group):

        if "codes" in node and "categories" in node:

            categories = [
                decode(x)
                for x in node["categories"][:]
            ]

            codes = node["codes"][:]

            return pd.Series([
                categories[int(code)]
                if 0 <= code < len(categories)
                else pd.NA
                for code in codes
            ])

        if "values" in node and "mask" in node:

            values = node["values"][:]
            mask = node["mask"][:]

            return pd.Series([
                pd.NA if missing else decode(value)
                for value, missing in zip(values, mask)
            ])

    raise ValueError(
        f"Unsupported H5AD encoding: {field}"
    )


# --------------------------------------------------
# 1. Extract metadata without reading expression
# --------------------------------------------------

with h5py.File(SOURCE, "r") as f:

    obs = f["obs"]

    missing_fields = [
        field for field in FIELDS
        if field not in obs
    ]

    assert not missing_fields, missing_fields

    cells = pd.DataFrame({
        field: read_obs_field(obs, field)
        for field in FIELDS
    })

assert len(cells) == 99029, len(cells)

for field in FIELDS:

    cells[field] = (
        cells[field]
        .astype("string")
        .str.strip()
    )

    cells.loc[
        cells[field].str.lower().isin(MISSING),
        field
    ] = pd.NA

assert cells["donor_id"].notna().all()
assert cells["donor_id"].nunique() == 48

print("PASS: 99,029 cells and 48 donors")


# --------------------------------------------------
# 2. Donor-level metadata consistency
# --------------------------------------------------

DONOR_FIELDS = [
    "Center",
    "self_reported_ethnicity",
    "sex",
    "BMI",
    "disease",
    "development_stage"
]

records = []
conflicts = []

for donor, group in cells.groupby("donor_id"):

    record = {
        "donor_id": donor,
        "n_beta_cells": len(group)
    }

    for field in DONOR_FIELDS:

        values = group[field].dropna().unique()

        record[f"{field}_n_unique"] = len(values)

        record[f"{field}_missing_cells"] = int(
            group[field].isna().sum()
        )

        if len(values) == 1:

            record[field] = values[0]

        elif len(values) == 0:

            record[field] = pd.NA

        else:

            record[field] = pd.NA

            conflicts.append({
                "donor_id": donor,
                "field": field,
                "n_unique": len(values),
                "values": ";".join(
                    sorted(map(str, values))
                )
            })

    record["n_libraries"] = int(
        group["LibraryID"].nunique()
    )

    record["n_assays"] = int(
        group["assay"].nunique()
    )

    record["assay_values"] = ";".join(
        sorted(group["assay"].dropna().unique())
    )

    records.append(record)

donors = pd.DataFrame(records)

assert len(donors) == 48
assert donors["donor_id"].is_unique
assert donors["n_beta_cells"].sum() == 99029

donors.to_csv(
    OUT / "donor_metadata.tsv",
    sep="\t",
    index=False
)

conflicts = pd.DataFrame(
    conflicts,
    columns=[
        "donor_id",
        "field",
        "n_unique",
        "values"
    ]
)

conflicts.to_csv(
    OUT / "donor_metadata_conflicts.tsv",
    sep="\t",
    index=False
)


# --------------------------------------------------
# 3. Metadata completeness
# --------------------------------------------------

completeness = []

for field in DONOR_FIELDS:

    completeness.append({
        "field": field,
        "total_donors": len(donors),
        "resolved_donors": int(
            donors[field].notna().sum()
        ),
        "missing_or_conflicting_donors": int(
            donors[field].isna().sum()
        ),
        "unique_resolved_values": int(
            donors[field].nunique()
        ),
        "conflicting_donors": int(
            (donors[f"{field}_n_unique"] > 1).sum()
        )
    })

completeness = pd.DataFrame(completeness)

completeness.to_csv(
    OUT / "metadata_completeness.tsv",
    sep="\t",
    index=False
)

print("\n=== DONOR METADATA COMPLETENESS ===")
print(completeness.to_string(index=False))


# --------------------------------------------------
# 4. Aggregate contingency tables
# --------------------------------------------------

for field in [
    "Center",
    "self_reported_ethnicity",
    "sex",
    "assay_values"
]:

    table = pd.crosstab(
        donors[field].fillna("MISSING_OR_CONFLICT"),
        donors["disease"].fillna("MISSING_OR_CONFLICT"),
        margins=True
    )

    table.to_csv(
        OUT / f"{field}_by_disease.tsv",
        sep="\t"
    )

    print(f"\n=== {field} BY DISEASE ===")
    print(table.to_string())


# --------------------------------------------------
# 5. Structural validation
# --------------------------------------------------

validation = {
    "source": str(SOURCE),
    "n_beta_cells": len(cells),
    "n_donors": len(donors),
    "center_available_donors": int(
        donors["Center"].notna().sum()
    ),
    "center_categories": int(
        donors["Center"].nunique()
    ),
    "ethnicity_available_donors": int(
        donors["self_reported_ethnicity"].notna().sum()
    ),
    "ethnicity_categories": int(
        donors["self_reported_ethnicity"].nunique()
    ),
    "metadata_conflicts": len(conflicts),
    "expression_matrix_loaded": False,
    "center_adjusted_model_fitted": False,
    "ethnicity_adjusted_model_fitted": False,
    "model_estimability_established": False,
    "pass_structural_metadata_audit": True
}

(OUT / "metadata_validation.json").write_text(
    json.dumps(validation, indent=2) + "\n"
)

print("\n=== VALIDATION ===")
print(json.dumps(validation, indent=2))

print("\nPASS: Donor metadata extraction completed")
