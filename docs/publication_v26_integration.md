# V26 publication source integration and reproduction

## Status (December 26, 2026)

The final publication-specific workflow is synchronized from the final laptop archive. The research laptop reported a pass for 16 frozen manifests (105 unique files) and isolated comparison of 62 outputs: 25 literature, 30 center and 7 exploratory inferred-sex results. The supplied archive's ten checkpoint entries and the correspondence between its gate and branch reports were verified during synchronization. This is not a fresh data-dependent run of this public checkout.

The workflow uses the original checkpoint-driven specification, and the influence script again reads `results/expression/GSE221156/robustness/core_supported_genes.tsv`. Public author/ORCID comments were retained where they did not change executable source. Fifteen original scripts are supplied in an exact-source overlay because comment-only edits change frozen SHA256 hashes. The overlay is for isolated historical reproduction, not a new analysis.

The archived gate does not certify publication readiness, independent replication or formal statistical equivalence. Pooling is conditional and exploratory; primary external inference is cohort-specific. Center and marker-inferred expression-pattern checks are post hoc; Bandesh same-dataset overlap is descriptive concordance.

## Source integrity (no raw data required)

From the source release root:

```bash
sha256sum -c reports/reproducibility/publication_v26_evidence/publication_source_sync.sha256
sha256sum -c reports/literature/v26_signatures.sha256
```

The synchronization manifest covers new or corrected analysis sources, the exact-source overlay, archived evidence, all 16 historical manifest files and unchanged frozen source inputs checked during integration. It does not assert that the data files referenced by historical manifests are distributed.

## Archived evidence

- [Frozen gate](../reports/reproducibility/publication_v26_evidence/v26_publication_frozen_gate.json) and [final computational gate](../reports/reproducibility/publication_v26_evidence/v26_final_publication_computational_gate.json).
- [Literature](../reports/reproducibility/publication_v26_evidence/literature_branch_validation.json), [center](../reports/reproducibility/publication_v26_evidence/center_branch_validation.json) and [inferred-sex](../reports/reproducibility/publication_v26_evidence/sex_branch_validation.json) comparison reports.
- [Original laptop synchronization archive](../reports/reproducibility/publication_v26_evidence/t2d_v26_final_sync.tar.gz), including the original checkpoint.

Evidence is stored outside live workflow-output paths so that archived reports cannot substitute for newly generated gates. The original archive SHA256 is `a0e025b15cd09e8322e9ade0b145dcb00f6c1947e4948ed125b8aeaffab1c301`.

Verify the archived checkpoint by extracting into a temporary directory, not into the repository:

```bash
archive="$PWD/reports/reproducibility/publication_v26_evidence/t2d_v26_final_sync.tar.gz"
stage=$(mktemp -d)
tar -xzf "$archive" -C "$stage"
(cd "$stage" && sha256sum -c reports/reproducibility/checkpoints/v26_final_publication_verified.sha256)
```

## Fresh publication workflow run

Use a separate disposable copy of the exact source release. Install the research Python/R environment, obtain the original source data and matching frozen reference outputs at the paths in the specification and manifests, and ensure prior live regeneration outputs/gates are not copied into the new checkout. Sufficient memory for the branches is required (see the specification). This workflow consumes frozen reference outputs; it does not declare their upstream producers. Never upload raw expression, participant-level inferred patterns, private metadata or restricted workbooks.

Verify the public source manifest BEFORE applying the overlay, which intentionally replaces 15 comment-headered scripts with the checksum-identical historical versions.

```bash
# In the isolated reproduction checkout only:
sha256sum -c reports/reproducibility/publication_v26_evidence/publication_source_sync.sha256
tar -xzf workflow/frozen_v26/source_overlay.tar.gz
sha256sum -c workflow/frozen_v26/source_overlay.sha256

snakemake --snakefile workflow/PublicationSnakefile --cores 1 --dry-run
snakemake --snakefile workflow/PublicationSnakefile --cores 1 --rerun-incomplete

cat reports/reproducibility/v26_final_publication_computational_gate.json
```

The final gate verifies frozen hashes, branch input provenance, and output comparisons. All branches must pass without overwriting original outputs. GitHub Actions checks source integrity, not scientific regeneration. If a reference is missing or a hash differs, reconcile inputs rather than weakening the checkpoint.

## Release and manuscript

Keep historical v1.0.1 and v1.2.0 tags/archives intact. Cite the new immutable release's version-specific DOI only after checking its exact commit. A source archive alone does not establish publication readiness.
