#!/usr/bin/env python3
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/literature/cross_study_direction_audit.py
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
import re
import numpy as np
import pandas as pd

ROOT = Path(".")
SIG = ROOT / "data/processed/literature/v26_signatures"
OUT = ROOT / "results/literature/cross_study"

OUT.mkdir(parents=True, exist_ok=True)

EXPECTED = {
    "Primary913": 913,
    "Core285": 285,
    "Core279": 279,
    "Potassium5": 5,
    "Proteasome29": 29
}

FDR_D = "DESeq2_FDR_no_independent_filter"
FDR_E = "edgeR_FDR"
LFC_D = "DESeq2_log2FC"
LFC_E = "edgeR_log2FC"


def read(path):
    return pd.read_csv(path, sep="\t")


def normalize_id(values):
    return (
        values.astype("string")
        .str.strip()
        .str.replace(r"\.\d+$", "", regex=True)
    )


def normalize_symbol(values):
    return (
        values.astype("string")
        .str.strip()
        .str.upper()
    )


def direction(value):

    if pd.isna(value) or not np.isfinite(value):
        return "unknown"

    if value > 0:
        return "up"

    if value < 0:
        return "down"

    return "zero"


def published_direction(value):

    if pd.isna(value):
        return "unknown"

    value = str(value).strip().lower()

    return value if value in {"up", "down"} else "unknown"


# =====================================================
# 1. Load and validate discovery universe
# =====================================================

universe = read(SIG / "Primary_tested_universe.tsv")

universe["gene_id"] = normalize_id(universe["gene_id"])
universe["symbol_key"] = normalize_symbol(
    universe["gene_symbol"]
)

assert len(universe) == 17352
assert universe["gene_id"].notna().all()
assert universe["gene_id"].is_unique

universe_ids = set(universe["gene_id"])

de = read(
    ROOT /
    "results/expression/GSE221156/primary_DESeq2_edgeR.tsv"
)

de["gene_id"] = normalize_id(de["gene_id"])

assert len(de) == 17352
assert de["gene_id"].is_unique
assert set(de["gene_id"]) == universe_ids

for col in [LFC_D, LFC_E, FDR_D, FDR_E]:

    assert col in de.columns, col

    de[col] = pd.to_numeric(
        de[col], errors="raise"
    )

    assert np.isfinite(de[col]).all(), col

for col in [FDR_D, FDR_E]:
    assert de[col].between(0, 1).all(), col

de = de.set_index("gene_id")


# =====================================================
# 2. Load frozen signatures
# =====================================================

signatures = {}
signature_tables = {}

for name, expected_n in EXPECTED.items():

    df = read(SIG / f"{name}.tsv")
    df["gene_id"] = normalize_id(df["gene_id"])

    assert len(df) == expected_n, name
    assert df["gene_id"].is_unique, name

    signatures[name] = set(df["gene_id"])
    signature_tables[name] = df

    assert signatures[name] <= universe_ids, name

assert signatures["Core279"] <= signatures["Core285"]
assert signatures["Core285"] <= signatures["Primary913"]

joint = (
    (de[FDR_D] < 0.05)
    & (de[FDR_E] < 0.05)
    & (np.sign(de[LFC_D]) == np.sign(de[LFC_E]))
)

assert int(joint.sum()) == 913

assert set(de.index[joint]) == signatures["Primary913"]

# Verify frozen Core279 directions.

core = signature_tables["Core279"].copy()

core["observed_direction"] = (
    core["gene_id"]
    .map(de[LFC_D])
    .map(direction)
)

assert (
    core["expected_direction"]
    == core["observed_direction"]
).all()

print("PASS: Discovery universe and frozen signatures")


# =====================================================
# 3. Load published candidate panels
# =====================================================

yang = read(
    ROOT /
    "results/literature/yang2026/"
    "yang_candidate_overlap_details.tsv"
)

cr = read(
    ROOT /
    "results/literature/chen_romero2026/"
    "candidate_overlap_details.tsv"
)

assert len(yang) == 140
assert len(cr) == 636

# Primary913 provides one row per published
# panel entry without repeating signatures.

y = yang.loc[
    yang["signature"] == "Primary913"
].copy()

y = y.rename(columns={
    "gene_symbol": "published_gene",
    "yang_external_direction": "published_direction"
})

y["study"] = "Yang"

# Yang's available directions come from the
# externally supported four-gene panel.

y["direction_source"] = np.where(
    y["published_direction"].notna(),
    "Yang_external_expression_evidence",
    "not_reported_in_extracted_panel"
)

c = cr.loc[
    cr["signature"] == "Primary913"
].copy()

c["direction_source"] = np.where(
    c["published_direction"].notna(),
    "Romero_published_ML_panel",
    "not_reported_in_extracted_panel"
)

columns = [
    "study",
    "doi",
    "panel",
    "panel_order",
    "published_gene",
    "published_direction",
    "direction_source"
]

panels = pd.concat(
    [y[columns], c[columns]],
    ignore_index=True
)

assert len(panels) == 134
assert panels["panel"].nunique() == 13

assert not panels.duplicated(
    ["panel", "published_gene"]
).any()

print("PASS: Loaded 13 panels and 134 panel entries")


# =====================================================
# 4. Resolve genes against full tested universe
# =====================================================

def resolve(gene):

    gene = str(gene).strip()

    if re.fullmatch(r"ENSG\d+(?:\.\d+)?", gene):

        key = re.sub(r"\.\d+$", "", gene)

        hits = universe[
            universe["gene_id"] == key
        ]

        method = "ensembl_id"

    else:

        hits = universe[
            universe["symbol_key"] == gene.upper()
        ]

        method = "exact_symbol"

    if len(hits) == 1:

        return (
            "unique",
            method,
            hits.iloc[0]["gene_id"],
            hits.iloc[0]["gene_symbol"]
        )

    if len(hits) > 1:

        return (
            "ambiguous",
            method,
            None,
            None
        )

    return (
        "not_resolved_in_tested_universe",
        method,
        None,
        None
    )


# =====================================================
# 5. Gene-level direction and membership audit
# =====================================================

records = []

for r in panels.itertuples(index=False):

    status, method, gene_id, symbol = resolve(
        r.published_gene
    )

    pub_dir = published_direction(
        r.published_direction
    )

    record = {
        "study": r.study,
        "doi": r.doi,
        "panel": r.panel,
        "panel_order": r.panel_order,
        "published_gene": r.published_gene,
        "resolved_gene_id": gene_id,
        "resolved_gene_symbol": symbol,
        "mapping_status": status,
        "mapping_method": method,
        "published_direction": pub_dir,
        "direction_source": r.direction_source,
        "DESeq2_log2FC": np.nan,
        "edgeR_log2FC": np.nan,
        "DESeq2_FDR": np.nan,
        "edgeR_FDR": np.nan,
        "DESeq2_direction": "unknown",
        "edgeR_direction": "unknown",
        "direction_comparison": "not_evaluable",
        "inference_scope": "descriptive_cross_study",
        "independent_replication_established": False
    }

    for name in signatures:

        record[name] = (
            gene_id in signatures[name]
            if status == "unique"
            else pd.NA
        )

    if status == "unique":

        row = de.loc[gene_id]

        d_dir = direction(row[LFC_D])
        e_dir = direction(row[LFC_E])

        record.update({
            "DESeq2_log2FC": row[LFC_D],
            "edgeR_log2FC": row[LFC_E],
            "DESeq2_FDR": row[FDR_D],
            "edgeR_FDR": row[FDR_E],
            "DESeq2_direction": d_dir,
            "edgeR_direction": e_dir
        })

        if pub_dir == "unknown":

            comparison = "published_direction_unknown"

        elif d_dir == pub_dir and e_dir == pub_dir:

            comparison = "concordant_both_methods"

        elif d_dir == e_dir and d_dir in {"up", "down"}:

            comparison = "discordant_both_methods"

        else:

            comparison = "mixed_or_zero_direction"

        record["direction_comparison"] = comparison

    records.append(record)

detail = pd.DataFrame(records)

assert len(detail) == 134

detail.to_csv(
    OUT / "cross_study_gene_direction.tsv",
    sep="\t", index=False
)


# =====================================================
# 6. Panel-level summaries
# =====================================================

summaries = []

for panel, group in detail.groupby(
    "panel", sort=False
):

    resolved = group[
        group["mapping_status"] == "unique"
    ]

    known = resolved[
        resolved["published_direction"].isin(
            ["up", "down"]
        )
    ]

    concordant = int(
        (
            known["direction_comparison"]
            == "concordant_both_methods"
        ).sum()
    )

    discordant = int(
        (
            known["direction_comparison"]
            == "discordant_both_methods"
        ).sum()
    )

    for name in signatures:

        matched = resolved[
            resolved[name].eq(True)
        ]

        summaries.append({
            "study": group["study"].iloc[0],
            "panel": panel,
            "signature": name,
            "panel_size": len(group),
            "uniquely_resolved": len(resolved),
            "ambiguous": int(
                (group["mapping_status"] == "ambiguous").sum()
            ),
            "unresolved": len(group) - len(resolved),
            "matched_genes": len(matched),
            "fraction_full_panel":
                len(matched) / len(group),
            "fraction_resolved":
                len(matched) / len(resolved)
                if len(resolved) else np.nan,
            "panel_direction_evaluable": len(known),
            "panel_direction_concordant_both": concordant,
            "panel_direction_discordant_both": discordant,
            "overlapping_genes": ";".join(
                matched["published_gene"].astype(str)
            )
        })

summary = pd.DataFrame(summaries)

assert len(summary) == 65

summary.to_csv(
    OUT / "cross_study_overlap_summary.tsv",
    sep="\t", index=False
)


# =====================================================
# 7. Audit previous membership and identifier mappings
# =====================================================

previous_y = yang.rename(columns={
    "gene_symbol": "published_gene",
    "matched_ensembl_ids": "previous_gene_id"
}).copy()

previous_y["previous_member"] = (
    previous_y["match_status"] == "matched_unique_symbol"
)

previous_c = cr.rename(columns={
    "resolved_ensembl_id": "previous_gene_id"
}).copy()

previous_c["previous_member"] = (
    previous_c["match_status"] == "matched"
)

previous = pd.concat(
    [previous_y, previous_c],
    ignore_index=True
)

previous = previous[
    previous["signature"].isin(signatures)
].copy()

assert len(previous) == 670

audit_records = []

lookup = detail.set_index(
    ["panel", "published_gene"]
)

for r in previous.itertuples(index=False):

    new = lookup.loc[
        (r.panel, r.published_gene)
    ]

    unique = new["mapping_status"] == "unique"

    new_member = (
        bool(new[r.signature])
        if unique else False
    )

    old_id = (
        ""
        if pd.isna(r.previous_gene_id)
        else str(r.previous_gene_id)
    )

    new_id = (
        str(new["resolved_gene_id"])
        if unique else ""
    )

    membership_changed = (
        bool(r.previous_member) != new_member
    )

    id_changed = (
        bool(r.previous_member)
        and new_member
        and old_id != new_id
    )

    audit_records.append({
        "panel": r.panel,
        "published_gene": r.published_gene,
        "signature": r.signature,
        "previous_status": r.match_status,
        "previous_gene_id": old_id,
        "new_gene_id": new_id,
        "new_mapping_status": new["mapping_status"],
        "previous_member": bool(r.previous_member),
        "new_member": new_member,
        "membership_changed": membership_changed,
        "matched_id_changed": id_changed
    })

mapping = pd.DataFrame(audit_records)

assert len(mapping) == 670

mapping.to_csv(
    OUT / "cross_study_mapping_audit.tsv",
    sep="\t", index=False
)

changed = mapping[
    mapping["membership_changed"]
    | mapping["matched_id_changed"]
]

changed.to_csv(
    OUT / "cross_study_mapping_changes.tsv",
    sep="\t", index=False
)


# =====================================================
# 8. Unique-gene cross-study candidate matrix
# =====================================================

resolved = detail[
    detail["mapping_status"] == "unique"
].copy()

matrix_records = []

for gene_id, group in resolved.groupby(
    "resolved_gene_id"
):

    first = group.iloc[0]

    record = {
        "gene_id": gene_id,
        "gene_symbol": first["resolved_gene_symbol"],
        "DESeq2_log2FC": first["DESeq2_log2FC"],
        "edgeR_log2FC": first["edgeR_log2FC"],
        "DESeq2_FDR": first["DESeq2_FDR"],
        "edgeR_FDR": first["edgeR_FDR"],
        "n_studies": group["study"].nunique(),
        "studies": ";".join(sorted(set(group["study"]))),
        "n_panels": group["panel"].nunique(),
        "panels": ";".join(sorted(set(group["panel"])))
    }

    for study in ["Yang", "Chen", "Romero"]:
        record[study] = study in set(group["study"])

    for name in signatures:
        record[name] = bool(first[name])

    matrix_records.append(record)

matrix = pd.DataFrame(matrix_records)

assert matrix["gene_id"].is_unique

matrix = matrix.sort_values(
    ["n_studies", "Core279", "n_panels"],
    ascending=[False, False, False]
)

matrix.to_csv(
    OUT / "cross_study_candidate_matrix.tsv",
    sep="\t", index=False
)


# =====================================================
# 9. Deduplicate published directional evidence
# =====================================================

evidence = resolved[
    resolved["published_direction"].isin(
        ["up", "down"]
    )
].copy()

# The same Yang direction may appear in multiple
# nested panels. Count each evidence source once.

evidence = evidence.drop_duplicates([
    "study",
    "resolved_gene_id",
    "direction_source",
    "published_direction"
])

evidence.to_csv(
    OUT / "cross_study_unique_direction_evidence.tsv",
    sep="\t", index=False
)

counts = {
    str(k): int(v)
    for k, v in evidence[
        "direction_comparison"
    ].value_counts().items()
}

# =====================================================
# 10. Scientific validation gate
# =====================================================

validation = {
    "tested_universe": len(universe),
    "signature_sizes": EXPECTED,
    "primary_joint_DE": int(joint.sum()),
    "literature_panels": int(detail["panel"].nunique()),
    "panel_gene_entries": len(detail),
    "summary_rows": len(summary),
    "mapping_audit_rows": len(mapping),
    "membership_changes": int(
        mapping["membership_changed"].sum()
    ),
    "matched_identifier_changes": int(
        mapping["matched_id_changed"].sum()
    ),
    "unique_resolved_genes": len(matrix),
    "unique_direction_evidence_records": len(evidence),
    "direction_comparison_counts": counts,
    "mapping_policy": "tested_universe_first",
    "ambiguous_mapping_policy": "exclude",
    "core279_frozen_direction_check": True,
    "genome_wide_comparison_for_these_panels": False,
    "enrichment_test_performed": False,
    "independent_replication_established": False,
    "pass_structural_validation": True,
    "mapping_review_required": bool(len(changed)),
    "publication_readiness_certified": False
}

(OUT / "literature_validation_gate.json").write_text(
    json.dumps(validation, indent=2) + "\n"
)

print("\n=== UNIQUE DIRECTION EVIDENCE ===")

print(evidence[[
    "study",
    "published_gene",
    "published_direction",
    "DESeq2_log2FC",
    "edgeR_log2FC",
    "direction_comparison",
    "Core279"
]].to_string(index=False))

print("\n=== MULTI-STUDY CORE279 CANDIDATES ===")

print(matrix.loc[
    (matrix["n_studies"] >= 2)
    & matrix["Core279"],
    [
        "gene_symbol",
        "studies",
        "DESeq2_log2FC",
        "edgeR_log2FC",
        "DESeq2_FDR",
        "edgeR_FDR"
    ]
].to_string(index=False))

print("\n=== HARMONIZED CORE279 OVERLAP ===")

print(summary.loc[
    summary["signature"] == "Core279",
    [
        "panel",
        "panel_size",
        "uniquely_resolved",
        "matched_genes",
        "overlapping_genes"
    ]
].to_string(index=False))

print("\n=== MAPPING CHANGES ===")
print(changed.to_string(index=False))

print("\n=== SCIENTIFIC VALIDATION ===")
print(json.dumps(validation, indent=2))

print("\nPASS: Consolidated structural audit completed")
