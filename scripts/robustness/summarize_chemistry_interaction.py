# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/robustness/summarize_chemistry_interaction.py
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

base = Path(
    "results/robustness/GSE221156/chemistry_interaction"
)

df = pd.read_csv(
    base / "core285_interaction.tsv", sep="\t"
)

assert len(df) == 285
assert df["gene_id"].is_unique

rows = []

for method, interaction, fdr in [
    (
        "edgeR",
        "edgeR_interaction_logFC",
        "edgeR_interaction_FDR_core",
    ),
    (
        "DESeq2",
        "DESeq2_interaction_log2FC",
        "DESeq2_interaction_FDR_core",
    ),
]:
    v2 = df[f"{method}_T2D_effect_V2"]
    v3 = df[f"{method}_T2D_effect_V3"]
    x = df[interaction]

    assert np.isfinite(x).all()
    assert np.isfinite(v2).all()
    assert np.isfinite(v3).all()

    np.testing.assert_allclose(
        x, v2 - v3, rtol=1e-7, atol=1e-8
    )

    a = x.abs()
    p = df[f"{method}_interaction_P"]

    rows.append({
        "method": method,
        "n_genes": len(x),
        "median_interaction": x.median(),
        "q25_interaction": x.quantile(0.25),
        "q75_interaction": x.quantile(0.75),
        "median_absolute_interaction": a.median(),
        "q75_absolute_interaction": a.quantile(0.75),
        "q90_absolute_interaction": a.quantile(0.90),
        "q95_absolute_interaction": a.quantile(0.95),
        "maximum_absolute_interaction": a.max(),
        "same_direction": int(
            (np.sign(v2) == np.sign(v3)).sum()
        ),
        "spearman_V2_V3": v2.corr(
            v3, method="spearman"
        ),
        "n_nominal_P_lt_005": int((p < 0.05).sum()),
        "n_FDR_lt_005": int((df[fdr] < 0.05).sum()),
        "n_missing_P": int(p.isna().sum()),
        "n_missing_FDR": int(df[fdr].isna().sum()),
    })

summary = pd.DataFrame(rows)

both_same = (
    (np.sign(df["edgeR_T2D_effect_V2"])
     == np.sign(df["edgeR_T2D_effect_V3"]))
    &
    (np.sign(df["DESeq2_T2D_effect_V2"])
     == np.sign(df["DESeq2_T2D_effect_V3"]))
)

both_significant = (
    (df["edgeR_interaction_FDR_core"] < 0.05)
    &
    (df["DESeq2_interaction_FDR_core"] < 0.05)
)

audit = {
    "n_core_genes": len(df),
    "interaction_coefficients_verified": True,
    "same_direction_both_methods": int(both_same.sum()),
    "direction_discordant_genes": int((~both_same).sum()),
    "significant_interaction_both_methods": int(
        both_significant.sum()
    ),
    "formal_equivalence_established": False,
    "analysis_type": "posthoc_descriptive",
}

summary.to_csv(
    base / "interaction_quantiles.tsv",
    sep="\t",
    index=False,
)

df.loc[~both_same].to_csv(
    base / "direction_discordant_genes.tsv",
    sep="\t",
    index=False,
)

with open(base / "interaction_summary.json", "w") as f:
    json.dump(audit, f, indent=2)

print(summary.T.to_string())
print(json.dumps(audit, indent=2))

print("\nPASS: Chemistry interaction summary completed")
