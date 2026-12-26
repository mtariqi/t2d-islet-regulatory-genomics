# README figure gallery

These static, aggregate figure exports are from the locally reviewed V26 manuscript/supporting analyses. Their inclusion is a documentation update, not a new computational validation. They are preserved without pixel alteration; the external-cohort PNG was rendered from the reviewed PDF. No raw expression, donor identifiers, inferred demographic labels, or interactive HTML are included.

| Figure | Source export | Scientific scope |
|---|---|---|
| [Study overview](study_workflow.png) | `Figure1_workflow.png` | Study design and aggregate donor counts |
| [Discovery](discovery_method_concordance.png) | Corrected `Figure2_volcano_and_method_concordance.png` | Primary differential expression and cross-method concordance |
| [Cohort scores](external_cohort_scores.png) | Rendered `Figure6_replication_forest.pdf` from the reviewed final-figures package | Cohort-specific effects; no pooled estimate |
| [Center sensitivity](center_sensitivity.png) | `FigureS_center_sensitivity.png` | Post hoc complete-case sensitivity |
| [Source study concordance](source_study_concordance.png) | `FigureS_Bandesh_concordance.png` | Shared-dataset analytical concordance; not independent replication |

Verify the image bytes from the repository root:

```bash
sha256sum -c figures/readme/SHA256SUMS
```

The final laptop-verified workflow and publication validation artifacts still need to be reconciled. See [V26 integration status](../../docs/publication_v26_integration.md).
