#!/usr/bin/env python3
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/literature/compare_chen_romero.py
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
import pandas as pd

ROOT = Path(".")
SIG = ROOT / "data/processed/literature/v26_signatures"
OUT = ROOT / "results/literature/chen_romero2026"

OUT.mkdir(parents=True, exist_ok=True)

PANELS = {
    "Chen_Illustrative3": [
        "ARG2", "MMP3", "SERPINE2"
    ],

    "Chen_BulkDiagnostic4": [
        "ARG2", "IAPP", "MMP3", "SERPINE2"
    ],

    "Romero_ImmuneStress14": [
        "MICB", "HLA-DRA", "HLA-DPA1",
        "IL1R2", "IL1RL1", "IDO1",
        "SERPING1", "FPR3", "LTB4R",
        "GBP2", "TNFRSF10A", "CFH",
        "ADORA3", "APOL1"
    ],

    "Romero_IdentitySecretion14": [
        "RASGRP1", "PPP1R1A", "ENTPD3",
        "ADCYAP1", "FFAR4", "TMED6",
        "PLCXD3", "PDE8B", "CASR",
        "PFKFB2", "ACLY", "TGFBR3",
        "ASB9", "PPM1K"
    ],

    "Romero_ExpandedIdentity21": [
        "RASGRP1", "PPP1R1A", "ENTPD3",
        "ADCYAP1", "FFAR4", "TMED6",
        "PLCXD3", "PDE8B", "CASR",
        "PFKFB2", "ACLY", "TGFBR3",
        "ASB9", "PPM1K",
        "SLC2A2", "GABRA2", "INS",
        "IAPP", "PDX1", "MAFA", "NKX6-1"
    ],

    "Romero_ML10": [
        "GABRA2", "ENSG00000284653",
        "PRIMA1", "RNU1-70P", "SLC2A2",
        "ARG2", "DKK3", "TAFA4",
        "HHATL", "ENSG00000227589"
    ],

    "Romero_External8": [
        "DKK3", "PRIMA1", "TAFA4",
        "HHATL", "PARVG", "GABRA2",
        "SLC2A2", "ARG2"
    ],

    "Romero_Dedifferentiation9": [
        "ALDH1A3", "SOX9", "HES1",
        "MYC", "LDHA", "REST",
        "NEUROG3", "CDKN1A", "CDKN2A"
    ],

    "Romero_ERStress12": [
        "HSPA5", "XBP1", "DDIT3",
        "ATF4", "ATF6", "EIF2AK3",
        "ERN1", "HERPUD1", "DNAJB9",
        "PDIA4", "EDEM1", "SEL1L"
    ],

    "Romero_OxPhos11": [
        "NDUFA1", "NDUFB5", "NDUFS1",
        "SDHA", "SDHB", "UQCRC1",
        "COX4I1", "COX5A", "ATP5F1A",
        "ATP5F1B", "ATP5MC1"
    ]
}

DOIS = {
    "Chen": "10.3389/fendo.2026.1994040",
    "Romero": "10.1210/jendso/bvag271"
}

EXPECTED = {
    "Primary913": 913,
    "Core285": 285,
    "Core279": 279,
    "Potassium5": 5,
    "Proteasome29": 29,
    "Primary_tested_universe": 17352
}

ROMERO_ML_DIRECTION = {
    "GABRA2": "down",
    "ENSG00000284653": "up",
    "PRIMA1": "up",
    "RNU1-70P": "down",
    "SLC2A2": "down",
    "ARG2": "down",
    "DKK3": "up",
    "TAFA4": "up",
    "HHATL": "up"
}

def load_signature(name, n):
    df = pd.read_csv(
        SIG / f"{name}.tsv",
        sep="\t",
        dtype={"gene_id": str}
    )

    assert len(df) == n, (name, len(df))
    assert df["gene_id"].notna().all(), name

    df["id_key"] = (
        df["gene_id"]
        .str.strip()
        .str.replace(r"\.\d+$", "", regex=True)
    )

    assert df["id_key"].is_unique, name

    df["symbol_key"] = (
        df["gene_symbol"]
        .astype("string")
        .str.strip()
        .str.upper()
    )

    return df

data = {
    name: load_signature(name, n)
    for name, n in EXPECTED.items()
}

universe = data["Primary_tested_universe"]

# Resolve identifiers against the entire tested universe.
# Never resolve an ambiguous symbol using only selected genes.

def resolve_gene(gene):
    if re.fullmatch(r"ENSG\d+", gene):
        hits = universe[universe["id_key"] == gene]
        method = "ensembl_id"
    else:
        hits = universe[
            universe["symbol_key"] == gene.upper()
        ]
        method = "exact_symbol"

    if len(hits) == 1:
        return "unique", method, hits.iloc[0]["id_key"]

    if len(hits) > 1:
        return "ambiguous", method, ""

    return "not_in_tested_universe", method, ""

records = []
summaries = []

for panel, genes in PANELS.items():

    assert len(genes) == len(set(genes)), panel

    study = panel.split("_")[0]

    for signature, df in data.items():

        members = set(df["id_key"])

        matched = []
        tested = 0
        ambiguous = 0

        for rank, gene in enumerate(genes, 1):

            status, method, gene_id = resolve_gene(gene)

            if status == "unique":
                tested += 1

                if gene_id in members:
                    match_status = "matched"
                    matched.append(gene)
                else:
                    match_status = "tested_not_selected"

            elif status == "ambiguous":
                ambiguous += 1
                match_status = "ambiguous_mapping"

            else:
                match_status = "not_in_tested_universe"

            records.append({
                "study": study,
                "doi": DOIS[study],
                "panel": panel,
                "panel_order": rank,
                "published_gene": gene,
                "resolved_ensembl_id": gene_id,
                "mapping_method": method,
                "signature": signature,
                "match_status": match_status,
                "published_direction": (
                    ROMERO_ML_DIRECTION.get(gene, "")
                    if panel == "Romero_ML10" else ""
                ),
                "inference_scope":
                    "descriptive_literature_overlap"
            })

        summaries.append({
            "study": study,
            "panel": panel,
            "signature": signature,
            "panel_size": len(genes),
            "signature_size": len(df),
            "uniquely_tested_genes": tested,
            "ambiguous_genes": ambiguous,
            "matched_genes": len(matched),
            "fraction_of_full_panel":
                len(matched) / len(genes),
            "fraction_of_uniquely_tested":
                len(matched) / tested if tested else None,
            "overlapping_genes": ";".join(matched),
            "independent_replication_established": False
        })

detail = pd.DataFrame(records)
summary = pd.DataFrame(summaries)

assert len(summary) == len(PANELS) * len(EXPECTED)

assert len(detail) == (
    sum(map(len, PANELS.values())) * len(EXPECTED)
)

assert (
    summary["matched_genes"]
    <= summary["uniquely_tested_genes"]
).all()

detail.to_csv(
    OUT / "candidate_overlap_details.tsv",
    sep="\t", index=False
)

summary.to_csv(
    OUT / "candidate_overlap_summary.tsv",
    sep="\t", index=False
)

validation = {
    "sources": DOIS,
    "panel_sizes": {
        k: len(v) for k, v in PANELS.items()
    },
    "signature_sizes": EXPECTED,
    "detail_rows": len(detail),
    "summary_rows": len(summary),
    "mapping": "tested_universe_first",
    "ambiguous_mapping_policy": "exclude",
    "genome_wide_literature_comparison": False,
    "effect_direction_comparison": False,
    "enrichment_test_performed": False,
    "independent_replication_established": False,
    "pass_candidate_overlap_audit": True
}

(OUT / "validation.json").write_text(
    json.dumps(validation, indent=2) + "\n"
)

print("\n=== CHEN AND ROMERO COMPARISON ===\n")

print(summary[[
    "panel",
    "signature",
    "uniquely_tested_genes",
    "matched_genes",
    "overlapping_genes"
]].to_string(index=False))

print("\n=== VALIDATION ===")
print(json.dumps(validation, indent=2))
