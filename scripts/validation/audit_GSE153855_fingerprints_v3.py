#!/usr/bin/env python3
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/validation/audit_GSE153855_fingerprints_v3.py
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

"""Independent GSE153855 source expression fingerprint audit."""

from pathlib import Path
from collections import defaultdict
import hashlib
import json
import re

import numpy as np
import pandas as pd


BASE = Path("data/raw/validation/GSE153855")
SOURCE = BASE / "source_audit/counts"
OUT = Path("reports/reproducibility")
OUT.mkdir(parents=True, exist_ok=True)

COMBINED = BASE / "GSE153855_Expression_counts_HQ_allsamples.txt.gz"

files = sorted(SOURCE.glob("*_counts.tab.gz"))

assert len(files) == 11, "Expected 11 donor matrices"


def read_counts(path, header):
    """Read and validate nonnegative integer-valued counts."""

    df = pd.read_csv(
        path,
        sep="\t",
        header=header,
        index_col=0,
        compression="gzip",
        keep_default_na=False,
    )

    df.index = df.index.astype(str).str.strip()

    if (df.index == "").any():
        raise ValueError(f"Empty gene identifier: {path}")

    if not df.columns.is_unique:
        raise ValueError(f"Duplicate cell identifiers: {path}")

    values = df.to_numpy(dtype=np.float64)

    if not np.isfinite(values).all():
        raise ValueError(f"Nonfinite counts: {path}")

    if (values < 0).any():
        raise ValueError(f"Negative counts: {path}")

    if not np.equal(values, np.rint(values)).all():
        raise ValueError(f"Noninteger counts: {path}")

    if values.max() >= 2**63:
        raise ValueError(f"Counts exceed int64 range: {path}")

    result = pd.DataFrame(
        values.astype(np.int64),
        index=df.index,
        columns=df.columns,
    )

    if header is None:
        assert result.index.is_unique
    else:
        expected = combined.index.to_series().str.replace(
            r"##[0-9]+$", "", regex=True
        ).to_numpy()

        assert np.array_equal(
            result.index.to_numpy(), expected
        ), f"Gene-row mismatch: {path}"

        result.index = combined.index.copy()

    return result


def fingerprint(vector):
    """Canonical little-endian integer representation."""

    vector = np.asarray(vector, dtype="<i8")
    return hashlib.sha256(vector.tobytes()).hexdigest()


print("Reading combined expression matrix...", flush=True)

combined = read_counts(COMBINED, header=None)

assert combined.shape[1] == 3383

print("Combined matrix:", combined.shape, flush=True)

# First pass: identify the shared gene universe.
shared = set(combined.index)
inventory = []

for path in files:
    genes = pd.read_csv(
        path,
        sep="\t",
        usecols=[0],
        compression="gzip",
        keep_default_na=False,
    ).iloc[:, 0].astype(str).str.strip()

    expected = combined.index.to_series().str.replace(
        r"##[0-9]+$", "", regex=True
    ).to_numpy()

    assert np.array_equal(
        genes.to_numpy(), expected
    ), f"Gene-row mismatch: {path}"


    inventory.append({
        "file": path.name,
        "gene_rows": len(genes),
        "unique_genes": genes.nunique(),
    })

shared = combined.index.tolist()
assert len(shared) == 30558

if len(shared) < 1000:
    raise RuntimeError("Insufficient shared genes for fingerprinting")

print("Shared unique genes:", len(shared), flush=True)

# Record the exact gene universe used for matching.
(OUT / "GSE153855_v3_fingerprint_genes.txt").write_text(
    "\n".join(shared) + "\n"
)

# Second pass: build a source fingerprint index.
source_index = defaultdict(list)
source_wells = 0

for path in files:
    match = re.search(r"_sample(\d+)_counts", path.name)

    if not match:
        raise ValueError(f"Unrecognized filename: {path}")

    donor = "Sample" + match.group(1)

    print("Indexing:", donor, flush=True)

    matrix = read_counts(path, header=0)
    assert matrix.shape[1] == 384

    values = matrix.loc[shared].to_numpy()

    for j, well in enumerate(matrix.columns):
        vector = values[:, j]

        if not np.any(vector):
            continue

        key = fingerprint(vector)

        source_index[key].append({
            "donor": donor,
            "well": str(well),
        })

    source_wells += matrix.shape[1]

    del matrix, values

assert source_wells == 4224

# Match combined profiles without using annotation labels.
values = combined.loc[shared].to_numpy()
records = []

for j in range(values.shape[1]):
    vector = values[:, j]
    key = fingerprint(vector)

    candidates = (
        source_index.get(key, [])
        if np.any(vector) else []
    )

    donors = sorted({
        item["donor"] for item in candidates
    })

    if len(candidates) == 1:
        status = "unique_cell_match"
    elif len(donors) == 1:
        status = "unique_donor_match"
    elif len(donors) > 1:
        status = "ambiguous_donor"
    else:
        status = "unmatched"

    records.append({
        "combined_column_1based": j + 1,
        "fingerprint": key,
        "status": status,
        "n_candidate_wells": len(candidates),
        "n_candidate_donors": len(donors),
        "matched_donor": donors[0] if len(donors) == 1 else "",
        "matched_well": (
            candidates[0]["well"]
            if len(candidates) == 1 else ""
        ),
        "candidate_cells": ";".join(
            f'{x["donor"]}:{x["well"]}'
            for x in candidates
        ),
    })

mapping = pd.DataFrame(records)

mapping.to_csv(
    OUT / "GSE153855_v3_fingerprint_mapping.tsv",
    sep="\t",
    index=False,
)

resolved = mapping["status"].isin([
    "unique_cell_match",
    "unique_donor_match",
])

unique_cells = mapping.loc[
    mapping["status"].eq("unique_cell_match"),
    ["matched_donor", "matched_well"],
]

duplicate_source_assignments = int(
    unique_cells.duplicated(keep=False).sum()
)

report = {
    "n_combined_cells": int(combined.shape[1]),
    "n_source_donors": len(files),
    "n_source_wells": source_wells,
    "n_shared_genes": len(shared),
    "status_counts": {
        str(k): int(v)
        for k, v in mapping["status"].value_counts().items()
    },
    "donor_resolved_cells": int(resolved.sum()),
    "donor_resolution_percent": float(
        100 * resolved.mean()
    ),
    "duplicate_source_assignments": duplicate_source_assignments,
    "annotation_concordance_verified": False,
    "source_inventory": inventory,
}

(OUT / "GSE153855_v3_fingerprint_audit.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print(json.dumps(report, indent=2), flush=True)

print(
    "\nFingerprint matching completed. "
    "Annotation concordance requires a separate audit."
)
