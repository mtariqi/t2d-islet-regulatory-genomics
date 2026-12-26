#!/usr/bin/env python3
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/literature/compare_yang_candidates.py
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
import pandas as pd

ROOT = Path(".")
SIG = ROOT / "data/processed/literature/v26_signatures"
OUT = ROOT / "results/literature/yang2026"

OUT.mkdir(parents=True, exist_ok=True)

DOI = "10.3389/fendo.2026.1924512"

PANELS = {
    "Yang_DataOnly_Top10": [
        "VIM", "TBX2-AS1", "ASCL2", "ELFN1",
        "CELA3A", "TBX2", "FOXF1", "FAIM2",
        "CAMK4", "INHBB"
    ],

    "Yang_VirtualKO14": [
        "ATF4", "DKK3", "SLC30A8", "PCSK1",
        "SLC2A2", "MAFA", "PACSIN2", "PCSK2",
        "FFAR4", "CDKN1A", "NEUROD1", "PDX1",
        "ASCL2", "STAT3"
    ],

    "Yang_ExternalCore4": [
        "DKK3", "PCSK2", "SLC2A2", "ASCL2"
    ]
}

EXPECTED = {
    "Primary913": 913,
    "Core285": 285,
    "Core279": 279,
    "Potassium5": 5,
    "Proteasome29": 29
}

EXTERNAL_DIRECTION = {
    "DKK3": "up",
    "PCSK2": "up",
    "SLC2A2": "down",
    "ASCL2": "down"
}

signatures = {}

for name, expected_n in EXPECTED.items():

    df = pd.read_csv(SIG / f"{name}.tsv", sep="\t")

    assert len(df) == expected_n, name
    assert df["gene_id"].is_unique, name

    assert "gene_symbol" in df.columns, (
        name, df.columns.tolist()
    )

    df["symbol_key"] = (
        df["gene_symbol"]
        .astype("string")
        .str.strip()
        .str.upper()
    )

    signatures[name] = df

records = []
summaries = []

for panel, genes in PANELS.items():

    assert len(genes) == len(set(genes))

    for signature, df in signatures.items():

        matched = []

        for rank, gene in enumerate(genes, 1):

            hits = df[df["symbol_key"] == gene]

            if len(hits) == 1:
                status = "matched_unique_symbol"
                matched.append(gene)
            elif len(hits) > 1:
                status = "ambiguous_symbol"
            else:
                status = "not_in_signature"

            records.append({
                "study": "Yang_et_al_2026",
                "doi": DOI,
                "panel": panel,
                "panel_order": rank,
                "gene_symbol": gene,
                "signature": signature,
                "match_status": status,
                "matched_ensembl_ids": ";".join(
                    hits["gene_id"].astype(str)
                ),
                "yang_external_direction":
                    EXTERNAL_DIRECTION.get(gene, ""),
                "inference_scope":
                    "descriptive_candidate_overlap"
            })

        summaries.append({
            "panel": panel,
            "signature": signature,
            "panel_size": len(genes),
            "signature_size": len(df),
            "unique_symbol_overlap": len(matched),
            "panel_overlap_fraction":
                len(matched) / len(genes),
            "overlapping_genes": ";".join(matched),
            "independent_replication": False
        })

detail = pd.DataFrame(records)
summary = pd.DataFrame(summaries)

assert len(detail) == 140
assert len(summary) == 15

detail.to_csv(
    OUT / "yang_candidate_overlap_details.tsv",
    sep="\t", index=False
)

summary.to_csv(
    OUT / "yang_candidate_overlap_summary.tsv",
    sep="\t", index=False
)

validation = {
    "doi": DOI,
    "source": "Published article main text",
    "panels": {
        k: len(v) for k, v in PANELS.items()
    },
    "signature_sizes": EXPECTED,
    "detail_rows": len(detail),
    "summary_rows": len(summary),
    "mapping": "exact_normalized_gene_symbol",
    "genome_wide_comparison": False,
    "enrichment_test_performed": False,
    "independent_replication": False,
    "pass_candidate_overlap_audit": True
}

(OUT / "yang_candidate_validation.json").write_text(
    json.dumps(validation, indent=2) + "\n"
)

print("\n=== YANG CANDIDATE OVERLAP ===\n")

print(summary[[
    "panel",
    "signature",
    "unique_symbol_overlap",
    "overlapping_genes"
]].to_string(index=False))

print("\n=== VALIDATION ===")
print(json.dumps(validation, indent=2))
