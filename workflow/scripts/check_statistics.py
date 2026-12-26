# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       workflow/scripts/check_statistics.py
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
from scipy import stats

report_dir = Path("reports/reproducibility")
base = Path("results/validation")
common = base / "common_gene"

output = report_dir / "statistical_validation_gate.json"
output.unlink(missing_ok=True)

audit = json.loads(
    (report_dir / "replication_statistics_audit.json").read_text()
)

source = json.loads(
    (report_dir / "GSE153855_source_validation_gate.json").read_text()
)

assert source["pass_source_validation"] is True

assert audit["n_cohort_models"] == 15
assert audit["confidence_intervals_verified"] == 15
assert audit["p_values_verified"] == 15
assert audit["primary_meta_inputs_verified"] == 6
assert audit["all_cohort_statistics_pass"] is True

membership = pd.read_csv(
    common / "common_gene_membership.tsv", sep="\t"
)

expected_membership = {
    "up": 65,
    "down": 95,
    "potassium": 3,
    "proteasome": 29,
}

assert not membership.duplicated(
    ["component", "gene_symbol"]
).any()

assert membership.groupby(
    "component"
).size().to_dict() == expected_membership

potassium = set(
    membership.loc[
        membership.component.eq("potassium"),
        "gene_symbol"
    ]
)

assert potassium == {"KCNAB1", "KCNAB2", "KCNJ2"}

reconstruction = pd.read_csv(
    common / "original_reconstruction_audit.tsv", sep="\t"
)

keys = ["cohort", "score"]

assert len(reconstruction) == 6
assert not reconstruction.duplicated(keys).any()

fields = [
    "genes_used", "n_ND", "n_T2D",
    "estimate_T2D_minus_ND", "se", "df",
    "ci_low", "ci_high", "p_two_sided"
]

for field in fields:
    np.testing.assert_allclose(
        reconstruction[field + "_new"],
        reconstruction[field + "_ref"],
        rtol=1e-9, atol=1e-10
    )

cohort = pd.read_csv(
    common / "cohort_estimates.tsv", sep="\t"
)

primary = pd.read_csv(
    base / "meta/cohort_inputs.tsv", sep="\t"
)

expected_scores = {
    "core279_direction_aware": 160,
    "kchannel5": 3,
    "proteasome29": 29,
}

assert len(cohort) == 6
assert not cohort.duplicated(keys).any()
assert set(cohort.cohort) == {"GSE153855", "E-MTAB-5061"}

for name, group in cohort.groupby("cohort"):
    assert group.set_index(
        "score"
    ).genes_used.to_dict() == expected_scores

    assert group.n_ND.eq(6).all()
    assert group.n_T2D.eq(4).all()
    assert group.df.eq(
        8 if name == "GSE153855" else 6
    ).all()

beta = cohort.estimate_T2D_minus_ND.to_numpy()
se = cohort.se.to_numpy()
df = cohort.df.to_numpy()

assert np.isfinite(beta).all()
assert np.isfinite(se).all()
assert (se > 0).all()

critical = stats.t.ppf(0.975, df)

np.testing.assert_allclose(
    cohort.ci_low, beta - critical * se,
    rtol=1e-9, atol=1e-10
)

np.testing.assert_allclose(
    cohort.ci_high, beta + critical * se,
    rtol=1e-9, atol=1e-10
)

np.testing.assert_allclose(
    cohort.p_two_sided,
    2 * stats.t.sf(np.abs(beta / se), df),
    rtol=1e-9, atol=1e-10
)

# Unchanged proteasome signature: numerical control.

p = primary.query("score == 'proteasome29'")
c = cohort.query("score == 'proteasome29'")

control = p.merge(
    c, on=keys,
    suffixes=("_primary", "_common"),
    validate="one_to_one"
)

assert len(control) == 2

for field in fields:
    np.testing.assert_allclose(
        control[field + "_primary"],
        control[field + "_common"],
        rtol=1e-9, atol=1e-10
    )

hk = pd.read_csv(
    base / "meta/exploratory_modified_HK_sensitivity.tsv", sep="\t"
)

pooled = pd.read_csv(
    common / "exploratory_pooled_estimates.tsv", sep="\t"
)

gate = Path("config/validation_independence.txt").read_text().splitlines()
for key, value in {"INDEPENDENCE_CONFIRMED":"FALSE", "PRIMARY_POOLING_ALLOWED":"FALSE", "EXPLORATORY_POOLING_ALLOWED":"TRUE"}.items():
    assert [x.strip() for x in gate if x.strip().startswith(key+"=")] == [key+"="+value]
original_pool = pd.read_csv(base / "meta/exploratory_pooled_scores.tsv", sep="\t")
assert "verdict_prereg" not in original_pool.columns
for table in (original_pool, hk, pooled):
    assert table.inference_scope.eq("conditional_exploratory_assuming_independence").all()
for table in (hk, pooled):
    assert len(table) == 3
    assert set(table.score) == set(expected_scores)
    assert table.k.eq(2).all()

    for prefix in ("RE", "HK", "modified_HK"):
        cols = [
            prefix + "_ci_low",
            prefix + "_ci_high",
            prefix + "_p"
        ]

        assert np.isfinite(table[cols]).all().all()
        assert (table[cols[0]] <= table[cols[1]]).all()
        assert table[cols[2]].between(0, 1).all()

comparison = pd.read_csv(
    common / "exploratory_original_vs_common_gene.tsv", sep="\t"
)

assert len(comparison) == 3
assert set(comparison.score) == set(expected_scores)

report = {
    "pass_statistical_validation": True,
    "primary_pooling_allowed": False,
    "formal_replication_verdict_allowed": False,
    "primary_reporting": "cohort_specific",
    "source_validation_pass": True,
    "original_cohort_models_verified": 15,
    "primary_meta_inputs_verified": 6,
    "original_models_reconstructed": 6,
    "common_gene_models_verified": 6,
    "common_core_genes": 160,
    "common_core_up": 65,
    "common_core_down": 95,
    "common_potassium_genes": sorted(potassium),
    "common_proteasome_genes": 29,
    "proteasome_internal_control_pass": True,
    "modified_HK_analysis_present": True,
    "common_gene_meta_analysis_present": True,
    "pooled_directions_preserved": bool(
        (
            np.sign(comparison.RE_estimate)
            == np.sign(comparison.estimate)
        ).all()
    ),
    "statistical_significance_required": False,
    "external_cohorts": 2,
    "interpretation": (
        "Computational consistency verified; "
        "external generalizability remains uncertain."
    )
}

output.write_text(json.dumps(report, indent=2) + "\n")

print(json.dumps(report, indent=2))
print("PASS: Statistical validation gate")
