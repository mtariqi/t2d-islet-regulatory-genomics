#!/usr/bin/env python3
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/robustness/audit_center_sensitivity.py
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

import numpy as np
import pandas as pd

ROOT = Path("results/robustness/GSE221156")

SRC = ROOT / "center_sensitivity"
OUT = ROOT / "center_final_audit"

SIG = Path("data/processed/literature/v26_signatures")

OUT.mkdir(parents=True, exist_ok=True)

ALPHA = 0.05

EXPECTED_COUNTS = {
    "M0_CC": 294,
    "M1_CC": 183,
    "M2_CENTER": 66,
    "M3_CENTER_BMI": 49,
}

EXPECTED_SIGNATURES = {
    "Primary913": 913,
    "Core285": 285,
    "Core279": 279,
    "Potassium5": 5,
    "Proteasome29": 29,
}

METHODS = {
    "DESeq2": (
        "DESeq2_log2FC",
        "DESeq2_FDR_no_independent_filter",
    ),
    "edgeR": (
        "edgeR_log2FC",
        "edgeR_FDR",
    ),
}


def read_tsv(path):
    return pd.read_csv(path, sep="\t")


def write_tsv(df, name):
    df.to_csv(
        OUT / name,
        sep="\t",
        index=False,
        na_rep="NA",
    )


def validate_ids(df):
    assert df["gene_id"].notna().all()
    assert df["gene_id"].is_unique


def joint_significant(df):
    return (
        df["DESeq2_FDR_no_independent_filter"].lt(ALPHA)
        & df["edgeR_FDR"].lt(ALPHA)
        & np.isfinite(df["DESeq2_log2FC"])
        & np.isfinite(df["edgeR_log2FC"])
        & (
            np.sign(df["DESeq2_log2FC"])
            == np.sign(df["edgeR_log2FC"])
        )
    )


# ==================================================
# 1. Validate the original discovery results
# ==================================================

primary = read_tsv(
    "results/expression/GSE221156/"
    "primary_DESeq2_edgeR.tsv"
)

validate_ids(primary)

assert len(primary) == 17352
assert joint_significant(primary).sum() == 913

primary = primary.set_index("gene_id")

universe = read_tsv(SRC / "common_tested_genes.tsv")

validate_ids(universe)

assert len(universe) == 17264

common_ids = universe["gene_id"].tolist()

models = {"Primary": primary}

model_summary = []

# ==================================================
# 2. Independently verify the four fitted models
# ==================================================

for name, expected in EXPECTED_COUNTS.items():

    df = read_tsv(SRC / f"{name}_DE.tsv")

    validate_ids(df)

    assert len(df) == 17264
    assert set(df["gene_id"]) == set(common_ids)

    for method, (lfc, fdr) in METHODS.items():

        df[lfc] = pd.to_numeric(
            df[lfc], errors="raise"
        )

        df[fdr] = pd.to_numeric(
            df[fdr], errors="raise"
        )

        finite_fdr = df[fdr].dropna()

        assert finite_fdr.between(0, 1).all()

    observed = int(joint_significant(df).sum())

    assert observed == expected, (
        name, observed, expected
    )

    model_summary.append({
        "model": name,
        "genes_tested": len(df),
        "joint_FDR05_same_direction": observed,
        "DESeq2_missing_FDR": int(
            df["DESeq2_FDR_no_independent_filter"]
            .isna().sum()
        ),
        "edgeR_missing_FDR": int(
            df["edgeR_FDR"].isna().sum()
        ),
    })

    models[name] = (
        df.set_index("gene_id")
        .loc[common_ids]
    )

    print(f"PASS: {name}: {observed} joint DEGs")

write_tsv(
    pd.DataFrame(model_summary),
    "model_validation.tsv",
)

# ==================================================
# 3. Validate frozen signature membership
# ==================================================

signatures = {}

for name, expected in EXPECTED_SIGNATURES.items():

    df = read_tsv(SIG / f"{name}.tsv")

    validate_ids(df)

    assert len(df) == expected
    assert set(df["gene_id"]).issubset(primary.index)

    signatures[name] = df

assert set(signatures["Primary913"]["gene_id"]) == set(
    primary.index[joint_significant(primary)]
)

assert set(signatures["Core279"]["gene_id"]).issubset(
    signatures["Core285"]["gene_id"]
)

assert set(signatures["Core285"]["gene_id"]).issubset(
    signatures["Primary913"]["gene_id"]
)

print("PASS: Frozen signature hierarchy")

# ==================================================
# 4. Compare original and matched-cohort effects
# ==================================================

comparisons = [
    ("Primary", "M0_CC"),
    ("Primary", "M1_CC"),
    ("Primary", "M2_CENTER"),
    ("Primary", "M3_CENTER_BMI"),
    ("M0_CC", "M2_CENTER"),
    ("M1_CC", "M3_CENTER_BMI"),
]

summary = []
details = []

for baseline, adjusted in comparisons:

    a = models[baseline]
    b = models[adjusted]

    for signature, sg in signatures.items():

        ids = sg["gene_id"].tolist()

        for method, (lfc, fdr) in METHODS.items():

            x = a[lfc].reindex(ids)
            y = b[lfc].reindex(ids)

            fa = a[fdr].reindex(ids)
            fb = b[fdr].reindex(ids)

            tested = (
                x.index.isin(a.index)
                & x.index.isin(b.index)
            )

            finite = np.isfinite(x) & np.isfinite(y)

            same = (
                np.sign(x) == np.sign(y)
            ) & finite

            reversal = (
                np.sign(x) * np.sign(y) < 0
            ) & finite

            delta = y - x

            baseline_sig = fa.lt(ALPHA)
            adjusted_sig = fb.lt(ALPHA)

            # FDR retention requires significance
            # in the baseline as well as adjusted fit.
            comparable_fdr = (
                finite
                & np.isfinite(fa)
                & np.isfinite(fb)
            )

            eligible_sig = (
                baseline_sig & comparable_fdr
            )

            retained_sig = (
                eligible_sig & adjusted_sig
            )

            n_finite = int(finite.sum())

            rho = (
                x[finite].corr(
                    y[finite], method="spearman"
                )
                if n_finite >= 3 else np.nan
            )

            summary.append({
                "baseline": baseline,
                "adjusted": adjusted,
                "signature": signature,
                "method": method,
                "n_signature": len(ids),
                "n_tested_both": int(tested.sum()),
                "n_finite_both": n_finite,
                "same_direction": int(same.sum()),
                "direction_reversals": int(
                    reversal.sum()
                ),
                "direction_agreement_pct": (
                    100 * same.sum() / n_finite
                    if n_finite else np.nan
                ),
                "spearman": rho,
                "median_absolute_log2FC_change": (
                    delta[finite].abs().median()
                ),
                "q90_absolute_log2FC_change": (
                    delta[finite].abs().quantile(.90)
                ),
                "max_absolute_log2FC_change": (
                    delta[finite].abs().max()
                ),
                "baseline_FDR05_comparable": int(
                    eligible_sig.sum()
                ),
                "retained_FDR05": int(
                    retained_sig.sum()
                ),
                "adjusted_FDR05": int(
                    adjusted_sig.sum()
                ),
            })

            details.append(pd.DataFrame({
                "baseline": baseline,
                "adjusted": adjusted,
                "signature": signature,
                "method": method,
                "gene_id": ids,
                "gene_symbol": (
                    primary["gene_symbol"]
                    .reindex(ids).values
                ),
                "baseline_log2FC": x.values,
                "adjusted_log2FC": y.values,
                "log2FC_change": delta.values,
                "baseline_FDR": fa.values,
                "adjusted_FDR": fb.values,
                "tested_both": tested,
                "finite_both": finite.values,
                "same_direction": same.values,
                "direction_reversal": reversal.values,
            }))

summary = pd.DataFrame(summary)
details = pd.concat(details, ignore_index=True)

write_tsv(
    summary,
    "signature_effect_summary.tsv",
)

write_tsv(
    details,
    "signature_gene_level_audit.tsv",
)

# ==================================================
# 5. Verify previously reported matched-pair summaries
# ==================================================

reported = read_tsv(SRC / "signature_stability.tsv")

assert len(reported) == 10

for _, row in reported.iterrows():

    a = models[row["baseline"]]
    b = models[row["center"]]

    ids = signatures[row["signature"]]["gene_id"]

    common = [
        g for g in ids
        if g in a.index and g in b.index
    ]

    assert len(common) == row["n_tested"]

    for method, (lfc, _) in METHODS.items():

        x = a.loc[common, lfc]
        y = b.loc[common, lfc]

        observed = int(
            (np.sign(x) == np.sign(y)).sum()
        )

        assert observed == row[
            f"same_direction_{method}"
        ]

        rho = x.corr(y, method="spearman")

        assert np.isclose(
            rho,
            row[f"{method}_spearman"],
            atol=1e-10,
            rtol=0,
        )

    observed_joint = int(
        joint_significant(b.loc[common]).sum()
    )

    assert observed_joint == row["center_both_FDR05"]

print("PASS: All 10 matched-pair summaries reproduced")

# ==================================================
# 6. Extract potassium and proteasome candidates
# ==================================================

candidate_rows = []

for signature in ["Potassium5", "Proteasome29"]:

    ids = signatures[signature]["gene_id"]

    for name, df in models.items():

        tab = df.reindex(ids).reset_index()

        tab.insert(0, "model", name)
        tab.insert(0, "signature", signature)

        tab["joint_FDR05_same_direction"] = (
            joint_significant(tab)
        )

        candidate_rows.append(tab)

candidates = pd.concat(
    candidate_rows,
    ignore_index=True,
)

write_tsv(
    candidates,
    "potassium_proteasome_candidates.tsv",
)

potassium_hits = candidates[
    candidates["signature"].eq("Potassium5")
    & candidates["model"].isin(
        ["M2_CENTER", "M3_CENTER_BMI"]
    )
    & candidates["joint_FDR05_same_direction"]
]

write_tsv(
    potassium_hits,
    "potassium_center_significant.tsv",
)

reversals = details[
    details["direction_reversal"]
]

write_tsv(
    reversals,
    "direction_reversals.tsv",
)

# ==================================================
# 7. Validation gate
# ==================================================

gate = {
    "primary_tested_genes": len(primary),
    "primary_joint_DEGs": 913,
    "center_complete_case_donors": 26,
    "common_tested_genes": len(common_ids),
    "models_validated": 4,
    "matched_signature_summaries_validated": 10,
    "signature_sizes": EXPECTED_SIGNATURES,
    "model_joint_DEG_counts": EXPECTED_COUNTS,
    "direct_primary_comparison_completed": True,
    "matched_pair_comparison_completed": True,
    "formal_statistical_equivalence_established": False,
    "independent_replication_established": False,
    "coefficient_uncertainty_audited": False,
    "pass_center_numerical_validation": True,
    "publication_readiness_certified": False,
}

with open(
    OUT / "center_validation_gate.json", "w"
) as handle:
    json.dump(gate, handle, indent=2)

# ==================================================
# 8. Print manuscript-relevant results
# ==================================================

print("\n=== MODEL VALIDATION ===")
print(pd.DataFrame(model_summary).to_string(index=False))

print("\n=== CORE279: ORIGINAL VS CENTER ===")

cols = [
    "baseline",
    "adjusted",
    "method",
    "n_finite_both",
    "same_direction",
    "direction_reversals",
    "spearman",
    "median_absolute_log2FC_change",
    "adjusted_FDR05",
]

print(
    summary[
        summary["signature"].eq("Core279")
        & summary["baseline"].eq("Primary")
    ][cols].to_string(index=False)
)

print("\n=== SIGNIFICANT POTASSIUM GENES ===")

print(
    potassium_hits[[
        "model",
        "gene_symbol",
        "DESeq2_log2FC",
        "DESeq2_FDR_no_independent_filter",
        "edgeR_log2FC",
        "edgeR_FDR",
    ]].to_string(index=False)
)

print("\n=== MATCHED-PAIR PROTEASOME REVERSALS ===")

print(
    reversals[
        reversals["signature"].eq("Proteasome29")
        & reversals["baseline"].isin(
            ["M0_CC", "M1_CC"]
        )
    ][[
        "baseline",
        "adjusted",
        "method",
        "gene_symbol",
        "baseline_log2FC",
        "adjusted_log2FC",
    ]].to_string(index=False)
)

print("\n=== VALIDATION GATE ===")
print(json.dumps(gate, indent=2))

print("\nPASS: Final center numerical audit completed")
