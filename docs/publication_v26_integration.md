# V26 publication source integration

## Scope

This is a review branch based on main at 6524d54. On December 25, 2026, the research-team logs reported successful scientific and numerical verification of the literature, center sensitivity, and exploratory GSE153855 inferred-pattern branches. The final publication workflow also passed in the laptop research workspace. The public v1.0.1 release remains the historical V18 archive.

Included here are the source files from the supplied final workflow-input archive, the frozen comparison signatures (all six SHA256 checks passed), the corrected pooling policy, and static figure scripts. The Figure 2 class label is "Other tested genes", not "Not significant"; Figure 6 is cohort-specific. No raw data, donor-level expression scores or inferred classifications, third-party workbooks, interactive Plotly outputs, or manuscript drafts are added.

The final publication-specific runner was corrected on the laptop after the supplied archive was created (a numeric comparison failure was diagnosed and resolved). The older, known-failing runner and its publication-specific Snakefile/spec are deliberately not added here. The final verified runner, matching gate/checkpoint, and any other laptop-only source adjustments must be reconciled from the canonical publication checkout. Selected research checkpoints are included as historical verification references. Their full verification requires the original locally generated files; they are not presented as a complete frozen-publication manifest. This branch has not been run end-to-end in a fresh clone.

## Before merging and archiving

1. Compare this branch against the canonical laptop publication-v26 checkout, including the final influence script, final workflow runner and specification, and all updated figure scripts.
2. Reconcile the source files by content; retain the laptop-verified versions, not earlier patches.
3. Reproduce the local frozen and final computational gates against the same input archive versions. Retain safe, aggregate outputs and manifests with explicit paths and provenance; exclude regulated, restricted, or participant-level materials.
4. Review manuscript claims against the final tables and figure exports. The source-study comparison reuses GSE221156; cohort donor non-overlap is unconfirmed and pooling is exploratory; center and inferred-expression-pattern sensitivities are post hoc.
5. Commit the reviewed publication snapshot, rerun the documented verification, and create a *new* tagged release and archival version. Do not retag or overwrite v1.0.1.
6. Cite the exact new release and archive identifier in the manuscript only once verified.

This note describes the scope of source integration, not a publication-readiness certification.
