# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/robustness/audit_upstream_DE_reproducibility.py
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
import hashlib
import json

import numpy as np
import pandas as pd

OLD = Path.home() / "t2d-islet-regulatory-genomics"
NEW = Path.cwd()

OUT = Path("reports/reproducibility/upstream_DE_audit")
OUT.mkdir(parents=True, exist_ok=True)

FILES = {
    "primary_DE": (
        "results/expression/GSE221156/"
        "primary_DESeq2_edgeR.tsv",
        17352
    ),
    "core285": (
        "results/expression/GSE221156/"
        "robustness/core_supported_genes.tsv",
        285
    )
}

numeric_rows = []
class_rows = []
structural_rows = []


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


for label, (relative, expected_n) in FILES.items():

    old_path = OLD / relative
    new_path = NEW / relative

    a = pd.read_csv(old_path, sep="\t")
    b = pd.read_csv(new_path, sep="\t")

    assert len(a) == len(b) == expected_n
    assert a.gene_id.is_unique
    assert b.gene_id.is_unique
    assert a.gene_id.notna().all()
    assert b.gene_id.notna().all()
    assert list(a.columns) == list(b.columns)
    assert set(a.gene_id) == set(b.gene_id)

    same_order = a.gene_id.equals(b.gene_id)

    a = a.set_index("gene_id").sort_index()
    b = b.set_index("gene_id").sort_index()

    structural_rows.append({
        "table": label,
        "n_genes": len(a),
        "same_schema": True,
        "same_gene_membership": True,
        "same_row_order": same_order,
        "historical_sha256": sha256(old_path),
        "regenerated_sha256": sha256(new_path),
        "byte_identical": (
            sha256(old_path) == sha256(new_path)
        )
    })

    for col in a.columns:

        x = a[col]
        y = b[col]

        assert x.isna().equals(y.isna()), (
            f"Missing-value mismatch: {label}/{col}"
        )

        categorical = (
            pd.api.types.is_bool_dtype(x)
            or not pd.api.types.is_numeric_dtype(x)
            or col.endswith("_supported")
            or col in {
                "significant_both",
                "same_effect_direction",
                "consistent_direction_all_six",
                "n_analyses_supported"
            }
        )

        if categorical:

            same = x.eq(y) | (x.isna() & y.isna())
            changed = ~same.fillna(False)

            class_rows.append({
                "table": label,
                "column": col,
                "criterion": "exact_classification",
                "n_changed": int(changed.sum()),
                "changed_gene_ids": ";".join(
                    a.index[changed].astype(str)
                )
            })

            continue

        assert pd.api.types.is_numeric_dtype(y)

        u = x.to_numpy(dtype=float)
        v = y.to_numpy(dtype=float)

        assert np.array_equal(
            np.isposinf(u), np.isposinf(v)
        )
        assert np.array_equal(
            np.isneginf(u), np.isneginf(v)
        )

        valid = np.isfinite(u) & np.isfinite(v)

        if not valid.any():
            continue

        uu = u[valid]
        vv = v[valid]

        delta = np.abs(uu - vv)

        relative_delta = delta / np.maximum(
            np.maximum(np.abs(uu), np.abs(vv)),
            1e-12
        )

        rho = None

        if (
            len(uu) > 1
            and np.ptp(uu) > 0
            and np.ptp(vv) > 0
        ):
            rho = pd.Series(uu).corr(
                pd.Series(vv), method="spearman"
            )

        numeric_rows.append({
            "table": label,
            "column": col,
            "n_finite": int(valid.sum()),
            "n_exact": int((delta == 0).sum()),
            "max_abs_difference": float(delta.max()),
            "median_abs_difference": float(
                np.median(delta)
            ),
            "q95_abs_difference": float(
                np.quantile(delta, 0.95)
            ),
            "max_relative_difference": float(
                relative_delta.max()
            ),
            "spearman": rho,
            "within_1e_6": bool(
                (delta <= 1e-6).all()
            ),
            "within_1e_4": bool(
                (delta <= 1e-4).all()
            ),
            "allclose_scaled": bool(
                np.allclose(
                    uu, vv,
                    atol=1e-8,
                    rtol=1e-6
                )
            )
        })

        if "FDR" in col:

            changed = (uu < 0.05) != (vv < 0.05)

            class_rows.append({
                "table": label,
                "column": col,
                "criterion": "FDR_lt_0.05",
                "n_changed": int(changed.sum()),
                "changed_gene_ids": ";".join(
                    a.index[valid][changed].astype(str)
                )
            })

        elif "log2FC" in col:

            changed = np.sign(uu) != np.sign(vv)

            class_rows.append({
                "table": label,
                "column": col,
                "criterion": "effect_direction",
                "n_changed": int(changed.sum()),
                "changed_gene_ids": ";".join(
                    a.index[valid][changed].astype(str)
                )
            })


numeric = pd.DataFrame(numeric_rows)
classes = pd.DataFrame(class_rows)
structure = pd.DataFrame(structural_rows)

numeric.to_csv(
    OUT / "numeric_comparison.tsv",
    sep="\t", index=False
)

classes.to_csv(
    OUT / "classification_comparison.tsv",
    sep="\t", index=False
)

structure.to_csv(
    OUT / "structural_comparison.tsv",
    sep="\t", index=False
)

summary = {
    "tables_compared": len(structure),
    "primary_genes": 17352,
    "core_genes": 285,
    "gene_membership_preserved": True,
    "missing_value_patterns_preserved": True,
    "numeric_columns_compared": len(numeric),
    "maximum_absolute_difference": float(
        numeric.max_abs_difference.max()
    ),
    "all_columns_within_1e_6": bool(
        numeric.within_1e_6.all()
    ),
    "all_columns_within_1e_4": bool(
        numeric.within_1e_4.all()
    ),
    "all_columns_scaled_close": bool(
        numeric.allclose_scaled.all()
    ),
    "classification_changes": int(
        classes.n_changed.sum()
    ),
    "classification_preserved": bool(
        (classes.n_changed == 0).all()
    ),
    "byte_identical_tables": bool(
        structure.byte_identical.all()
    )
}

(OUT / "audit_summary.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

print("\nSTRUCTURAL COMPARISON")
print(structure.to_string(index=False))

print("\nNUMERICAL COMPARISON")
print(numeric.to_string(index=False))

print("\nCLASSIFICATION COMPARISON")
print(classes.to_string(index=False))

print("\nAUDIT SUMMARY")
print(json.dumps(summary, indent=2))

if summary["classification_preserved"]:
    print("\nPASS: Audited classifications preserved")
else:
    print("\nWARNING: Classification changes detected")
    raise SystemExit(1)
