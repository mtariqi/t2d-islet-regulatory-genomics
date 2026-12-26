# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/validation/audit_replication_statistics.py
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

base = Path("results/validation")
out = Path("reports/reproducibility")
out.mkdir(parents=True, exist_ok=True)

cohorts = ["GSE153855", "E-MTAB-5061"]
frames = []

for cohort in cohorts:
    d = pd.read_csv(
        base / cohort / "replication_scores.tsv",
        sep="\t"
    )
    d["cohort"] = cohort
    frames.append(d)

d = pd.concat(frames, ignore_index=True)

assert len(d) == 15
assert not d.duplicated(
    ["cohort", "donor_set", "score"]
).any()

beta = d["estimate_T2D_minus_ND"].to_numpy()
se = d["se"].to_numpy()
df = d["df"].to_numpy()

assert np.isfinite(beta).all()
assert np.isfinite(se).all()
assert np.isfinite(df).all()
assert (se > 0).all()
assert (df > 0).all()

critical = stats.t.ppf(0.975, df)

d["recomputed_ci_low"] = beta - critical * se
d["recomputed_ci_high"] = beta + critical * se
d["recomputed_p"] = 2 * stats.t.sf(
    np.abs(beta / se), df
)

for original, computed in [
    ("ci_low", "recomputed_ci_low"),
    ("ci_high", "recomputed_ci_high"),
    ("p_two_sided", "recomputed_p")
]:
    d[original + "_pass"] = np.isclose(
        d[original],
        d[computed],
        rtol=1e-9,
        atol=1e-10
    )

checks = [
    "ci_low_pass",
    "ci_high_pass",
    "p_two_sided_pass"
]

d["statistics_pass"] = d[checks].all(axis=1)

primary = d[d.donor_set.eq("primary_min10")]
meta = pd.read_csv(
    base / "meta/cohort_inputs.tsv",
    sep="\t"
)

keys = ["cohort", "donor_set", "score"]

assert len(primary) == len(meta) == 6

comparison = primary.merge(
    meta,
    on=keys,
    suffixes=("_source", "_meta"),
    how="outer",
    validate="one_to_one",
    indicator=True
)

assert comparison["_merge"].eq("both").all()

for col in [
    "n_ND", "n_T2D", "genes_used",
    "estimate_T2D_minus_ND", "se", "df",
    "ci_low", "ci_high", "p_two_sided"
]:
    np.testing.assert_allclose(
        comparison[col + "_source"],
        comparison[col + "_meta"],
        rtol=1e-9,
        atol=1e-10
    )

d.to_csv(
    out / "replication_statistics_audit.tsv",
    sep="\t", index=False
)

report = {
    "n_cohort_models": len(d),
    "confidence_intervals_verified": int(
        d[["ci_low_pass", "ci_high_pass"]]
        .all(axis=1).sum()
    ),
    "p_values_verified": int(
        d.p_two_sided_pass.sum()
    ),
    "primary_meta_inputs_verified": len(comparison),
    "all_cohort_statistics_pass": bool(
        d.statistics_pass.all()
    )
}

(out / "replication_statistics_audit.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print(json.dumps(report, indent=2))

assert d.statistics_pass.all()

print("PASS: Cohort statistical consistency")
