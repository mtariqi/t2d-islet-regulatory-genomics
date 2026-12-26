# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/robustness/audit_chemistry_reproducibility.py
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

relative = Path(
    "results/robustness/GSE221156/chemistry_interaction"
)

old_dir = (
    Path.home()
    / "t2d-islet-regulatory-genomics"
    / relative
)

new_dir = Path.cwd() / relative

out = Path(
    "reports/reproducibility/chemistry_numerical_audit"
)
out.mkdir(parents=True, exist_ok=True)

manifest = Path(
    "reports/reproducibility/checkpoints/"
    "chemistry_interaction_verified.sha256"
)

expected = {}

for line in manifest.read_text().splitlines():
    digest, path = line.split(maxsplit=1)
    expected[path.strip().lstrip("*")] = digest


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


records = []
classifications = []
file_checks = []

for filename in [
    "gene_interaction.tsv",
    "core285_interaction.tsv",
]:
    old_path = old_dir / filename
    new_path = new_dir / filename

    historical_hash = expected[str(relative / filename)]

    assert sha256(old_path) == historical_hash, (
        f"Historical baseline not authenticated: {filename}"
    )

    old = pd.read_csv(old_path, sep="\t")
    new = pd.read_csv(new_path, sep="\t")

    assert old.gene_id.is_unique
    assert new.gene_id.is_unique
    assert set(old.gene_id) == set(new.gene_id)
    assert list(old.columns) == list(new.columns)

    same_order = old.gene_id.equals(new.gene_id)

    old = old.set_index("gene_id").sort_index()
    new = new.set_index("gene_id").sort_index()

    file_checks.append({
        "file": filename,
        "n_genes": len(old),
        "historical_baseline_authenticated": True,
        "same_gene_membership": True,
        "same_original_row_order": same_order,
        "byte_identical": (
            sha256(old_path) == sha256(new_path)
        ),
    })

    for col in old.columns:
        if (
            not pd.api.types.is_numeric_dtype(old[col])
            or pd.api.types.is_bool_dtype(old[col])
        ):
            assert old[col].equals(new[col]), (
                f"Annotation mismatch: {filename}: {col}"
            )
            continue

        a = old[col].to_numpy(dtype=float)
        b = new[col].to_numpy(dtype=float)

        finite_a = np.isfinite(a)
        finite_b = np.isfinite(b)

        same_pattern = (
            np.array_equal(np.isnan(a), np.isnan(b))
            and np.array_equal(np.isposinf(a), np.isposinf(b))
            and np.array_equal(np.isneginf(a), np.isneginf(b))
        )

        valid = finite_a & finite_b

        assert same_pattern, (
            f"Nonfinite pattern changed: {filename}: {col}"
        )

        if not valid.any():
            continue

        delta = np.abs(a[valid] - b[valid])

        rho = pd.Series(a[valid]).corr(
            pd.Series(b[valid]), method="spearman"
        )

        records.append({
            "file": filename,
            "column": col,
            "n_finite": int(valid.sum()),
            "n_exact": int((delta == 0).sum()),
            "max_abs_difference": float(delta.max()),
            "median_abs_difference": float(np.median(delta)),
            "q95_abs_difference": float(
                np.quantile(delta, 0.95)
            ),
            "spearman": rho,
            "within_1e_6": bool((delta <= 1e-6).all()),
            "within_1e_4": bool((delta <= 1e-4).all()),
        })

        if "FDR" in col:
            changed = (
                (old[col] < 0.05) != (new[col] < 0.05)
            )

            classifications.append({
                "file": filename,
                "column": col,
                "criterion": "FDR_lt_0.05",
                "old_count": int((old[col] < 0.05).sum()),
                "new_count": int((new[col] < 0.05).sum()),
                "n_changed": int(changed.sum()),
                "changed_gene_ids": ";".join(
                    old.index[changed].astype(str)
                ),
            })

        elif "logFC" in col or "log2FC" in col or "effect_" in col:
            changed = (
                np.sign(a[valid]) != np.sign(b[valid])
            )

            classifications.append({
                "file": filename,
                "column": col,
                "criterion": "effect_direction",
                "old_count": int((a[valid] > 0).sum()),
                "new_count": int((b[valid] > 0).sum()),
                "n_changed": int(changed.sum()),
                "changed_gene_ids": ";".join(
                    old.index[valid][changed].astype(str)
                ),
            })

numeric = pd.DataFrame(records)
classes = pd.DataFrame(classifications)
files = pd.DataFrame(file_checks)

numeric.to_csv(
    out / "numeric_comparison.tsv", sep="\t", index=False
)

classes.to_csv(
    out / "classification_comparison.tsv",
    sep="\t", index=False
)

files.to_csv(
    out / "file_comparison.tsv", sep="\t", index=False
)

summary = {
    "historical_baseline_authenticated": True,
    "gene_membership_preserved": True,
    "numeric_columns_compared": len(numeric),
    "maximum_absolute_difference": float(
        numeric.max_abs_difference.max()
    ),
    "all_numeric_columns_within_1e_6": bool(
        numeric.within_1e_6.all()
    ),
    "all_numeric_columns_within_1e_4": bool(
        numeric.within_1e_4.all()
    ),
    "classification_changes": int(
        classes.n_changed.sum()
    ),
    "classification_preserved": bool(
        (classes.n_changed == 0).all()
    ),
    "byte_identical_gene_tables": bool(
        files.byte_identical.all()
    ),
}

(out / "audit_summary.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

print("\nFILE COMPARISON")
print(files.to_string(index=False))

print("\nNUMERICAL COMPARISON")
print(numeric.to_string(index=False))

print("\nCLASSIFICATION COMPARISON")
print(classes.to_string(index=False))

print("\nAUDIT SUMMARY")
print(json.dumps(summary, indent=2))

print("\nPASS: Numerical comparison completed")

