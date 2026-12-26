# T2D Islet Regulatory Genomics

Donor-level human pancreatic beta-cell transcriptomics in type 2 diabetes (T2D).

**Maintainer:** Md Tariqul Islam, Northeastern University · [ORCID](https://orcid.org/0009-0009-6545-8040)

**Publication integration status — December 25, 2026:** The V26 source integration and author-header improvements have been merged into `main`. The research team completed numerical and scientific checks in its local research workspace; this repository incorporates the available source archive and figure-script corrections. The final laptop-verified publication workflow still requires reconciliation; this is not yet a fully regenerated publication release. See [integration status and reproducibility checklist](docs/publication_v26_integration.md). The [v1.0.1 release](https://github.com/mtariqi/t2d-islet-regulatory-genomics/releases/tag/v1.0.1) is a historical archive and must not be cited as containing the subsequent V26 changes.

## Research objective

Characterize disease-associated beta-cell transcriptional programs using donor-level pseudobulk, explicit adjustment for measured technical and biological covariates, cross-method and cross-model sensitivity analyses, pathway analysis, and evaluation of frozen signatures in external cohorts. The donor—not the individual cell or library—is the independent sampling unit. This is observational transcriptomic research; it does not establish genetic causality, channel activity, protein abundance, or clinical utility.

## Study overview

![Study design, donor-level analytical workflow and donor distribution by sequencing chemistry](figures/readme/study_workflow.png)

*Study design and workflow: 99,029 beta cells from 48 donors, donor-level pseudobulk, adjusted DESeq2/edgeR analysis, robustness and pathway assessment, and cohort-specific evaluation of frozen signatures. This schematic shows the locally audited analysis, not a fresh execution of this repository.*

## Data and analysis design

| Dataset | Role |
|---|---|
| [GSE221156](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221156) | Discovery; 99,029 beta cells, 26,936 genes, 48 donors (17 ND, 14 PD, 17 T2D), 54 libraries |
| [GSE153855](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153855) | External evaluation; 6 ND and 4 T2D donors in the primary analysis |
| [E-MTAB-5061](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-5061) | External evaluation; 6 ND and 4 T2D donors in the primary analysis |

The audited discovery beta-cell object is available through [CELLxGENE](https://datasets.cellxgene.cziscience.com/faacd98e-af54-459d-8a7a-74427766bc81.h5ad). See [source audit](GSE221156_audit/docs/GSE221156_AUDIT.md) and [data manifest](metadata/data_manifest.tsv). The source study is [Bandesh et al. (2026)](https://doi.org/10.1038/s44318-026-00744-w). The aggregated count matrix conserves 2,081,765,364 counts. Prediabetes donors are included in descriptive QC but not in the primary T2D–ND contrast.

| Model | Donors | Design |
|---|---:|---|
| Primary | 34 | `~ chemistry + sex + age_z + disease_status` |
| BMI sensitivity | 34 | `~ chemistry + sex + age_z + BMI_z + disease_status` |
| V3-only sensitivity | 23 | `~ sex + age_z + disease_status` |

DESeq2 and robust edgeR quasi-likelihood use a matched within-model expression filter, with BH FDR < 0.05 in each method and concordant direction for joint discovery. The 48-donor QC cohort includes 12 V2 and 36 V3 donors. The independent validation plans, frozen signatures, and deviations are retained in [docs](docs/) and [config/gene_sets](config/gene_sets/); post-analysis sensitivity checks are reported separately from the original prespecified analyses.

## Research findings and interpretation

The following values describe the locally audited V26 analysis, not a fresh run of this GitHub branch.

- **17,352** genes tested in the primary analysis; **913** jointly significant with concordant effects across methods.
- **285** genes supported across primary, BMI-adjusted, and V3-only analyses; **279** met the strict leave-one-donor-out stability criterion. This is within-cohort robustness, not independent replication.
- Source-study comparison on unambiguous shared Ensembl IDs: **255 of 280** comparable Core285 genes overlap the 672 source-study DEGs within the 16,911-gene shared universe; all 255 have concordant direction. This is descriptive same-dataset concordance, not independent validation or evidence of novel disease biology.
- In the exploratory center complete-case sensitivity (26 donors, 17,264 common tested genes), joint significance fell from 294 to 66 after center adjustment and from 183 to 49 with BMI also included. All 276 tested Core279 genes retained their original effect direction in both methods. Among these, 45 and 34 remained jointly significant in the center and center-plus-BMI models, respectively. Center is imbalanced with disease and statistical information is reduced; the significance loss cannot be attributed solely to either confounding or power.
- Potassium-channel signature: only KCNAB2 remained jointly significant after center adjustment. The directional signature is an expression association, not a claim of electrophysiological mechanism.
- Proteasome29: no genes jointly significant after center adjustment; one near-zero sign reversal in the DESeq2 center-plus-BMI matched comparison. Module evidence is exploratory and external score confidence intervals include zero.

### Differential expression and method agreement

![Volcano plot distinguishing the 285 core genes, other joint discoveries and other tested genes; DESeq2 and edgeR log-fold-change concordance](figures/readme/discovery_method_concordance.png)

*Primary T2D-versus-ND analysis: 913 joint discoveries, including the 285 cross-model core genes; DESeq2–edgeR effect correlation is approximately 0.987 (Spearman). The volcano view uses the plotting limits defined in the figure script; the underlying estimates are not altered.*

### External cohort results

Primary donor set: at least 10 beta cells per donor. The direction-aware scores were constructed using the frozen gene sets and available genes in each cohort. Estimates are T2D minus ND in score units; confidence intervals are 95%.

| Signature | GSE153855 | E-MTAB-5061 |
|---|---:|---:|
| Core279 direction-aware | 1.48 (0.63, 2.33) | 0.51 (−0.10, 1.12) |
| Potassium5 | 1.21 (0.53, 1.89) | 0.39 (−1.25, 2.03) |
| Proteasome29 | −0.18 (−0.88, 0.53) | −0.14 (−1.18, 0.91) |

GSE153855 originally lacked reported sex and age metadata; E-MTAB-5061's primary model adjusts for age and sex. In a post hoc GSE153855 analysis on the unchanged primary donor set, adjustment for RNA marker-inferred XX-like/XY-like patterns retained the positive Core279 and Potassium5 effects (1.66 and 1.27), while Proteasome29 remained inconclusive. Inferred patterns are not verified donor demographic labels.

**No primary pooled inference.** The procurement evidence does not confirm donor non-overlap between the two external cohorts. The primary results are therefore cohort-specific, and any pooled estimates are conditional exploratory sensitivity analyses only. See [validation gate](config/validation_independence.txt). The source-study concordance and external analyses do not establish universal independent replication.

### Cohort-specific score estimates

![Forest plot of Core279, Potassium5 and Proteasome29 score differences across GSE153855 and E-MTAB-5061, with 95 percent confidence intervals; no pooled estimate](figures/readme/external_cohort_scores.png)

*Primary and sensitivity donor sets are shown separately. The positive Core279 and Potassium5 estimates are stronger in GSE153855; the E-MTAB-5061 primary confidence intervals include zero. Proteasome29 remains inconclusive. No pooled estimate is displayed because donor non-overlap has not been established.*

### Additional sensitivity and source-study comparisons

<details>
<summary><strong>Procurement-center sensitivity (26 complete-case donors)</strong></summary>

![Center-by-disease distribution, joint differential-expression counts, core effect stability, potassium and proteasome signatures](figures/readme/center_sensitivity.png)

*Effect direction is retained across all 276 tested Core279 genes, although gene-level significance is substantially attenuated. Center and disease are imbalanced; fewer degrees of freedom and reduced disease information complicate interpretation. Only KCNAB2 retained joint significance among the five potassium-channel genes.*

</details>

<details>
<summary><strong>Bandesh source-study concordance (same discovery dataset)</strong></summary>

![Ensembl-matched signature overlap, Core285 effect concordance and descriptive overlap enrichment compared with Bandesh et al.](figures/readme/source_study_concordance.png)

*Of 280 comparable Core285 genes, 255 overlap the source-study DEGs and all 255 agree in direction. This is same-dataset analytical concordance, not independent replication.*

</details>

The [README figure gallery](figures/readme/README.md) records the origin and SHA256 checksums of these aggregate static figure exports. They are sourced from the reviewed local V26 outputs, not newly regenerated by GitHub Actions. No interactive Plotly assets or donor-level scores are included.

## Repository guide

| Path | Purpose |
|---|---|
| `GSE221156_audit/` | Source records, data provenance and audit scripts |
| `config/gene_sets/` | Frozen replication signatures and recorded checksums |
| `data/processed/literature/v26_signatures/` | Frozen, gene-level V26 comparison signatures and tested universe |
| `scripts/` | Pseudobulk, differential expression, enrichment, influence and QC |
| `scripts/literature/` | Ensembl-matched source comparison and descriptive published candidate comparisons |
| `scripts/robustness/` | Chemistry, BMI and center sensitivity and audits |
| `scripts/validation/` | Cohort-specific validation, source checks and exploratory inferred-pattern sensitivity |
| `scripts/figures/` | Static manuscript and supplement figure scripts |
| `figures/readme/` | Static aggregate research figures and provenance checksums |
| `workflow/Snakefile` | Snakemake workflow from the supplied research-source archive |
| `docs/` | Analysis plans, deviations, integration status and limitations |

## Reproduction

Clone the repository and use an isolated Python and R environment with Snakemake, pandas, NumPy, SciPy, h5py, DESeq2, edgeR, statmod, fgsea, msigdbr, uwot and the other packages used in the individual scripts. Exact runtime versions should be taken from the study's recorded session information. The source archive does not supply a complete pinned environment; installation is not equivalent to exact reproduction.

Obtain the original source files under the paths listed in `config/snakemake.yaml` and the input verification rules. Keep source-data access conditions, original filenames and SHA256 checksums. For discovery, the expected SHA256 of the source H5AD is:

```text
c0d7e00dc1bf91fb7682413730f7b6cec43dfb5a5d977c7bc3b517197adda39a
```

From the repository root, verify the frozen literature signatures and preview the available workflow before executing it:

```bash
sha256sum -c reports/literature/v26_signatures.sha256
snakemake --snakefile workflow/Snakefile --workflow-profile workflow/profiles/local --cores 6 --dry-run
```

A complete dry run requires the local source data and manifests. The final publication-specific regeneration gate must be synced from the validated local publication checkout before `main` is promoted to a fully verified publication release.

## Reproducibility and data policy

Do not commit raw cell-expression files, donor-level inferred sex patterns or private metadata, third-party supplementary workbooks, credentials, working manuscript drafts, virtual environments, or generated interactive HTML. Preserve the exact source versions and checksums; cite the original data producers. Code is available under the [MIT license](LICENSE); data reuse terms are separate. Cite the repository using [CITATION.cff](CITATION.cff) and the exact published release/commit used for the analysis.

## Future work

Epigenomic, metabolic, GWAS/eQTL and regulatory integration, and functional validation are planned follow-up studies and are not results of the current transcriptomic paper.

## Selected methods references

- Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology, 15*, 550. https://doi.org/10.1186/s13059-014-0550-8
- Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010). edgeR: A Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics, 26*(1), 139–140. https://doi.org/10.1093/bioinformatics/btp616
- McInnes, L., Healy, J., & Melville, J. (2018). *UMAP: Uniform manifold approximation and projection for dimension reduction*. arXiv. https://doi.org/10.48550/arXiv.1802.03426
