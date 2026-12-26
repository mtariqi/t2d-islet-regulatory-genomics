# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       workflow/rules/v26_validation.smk
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

rule donor_level_qc:
    input:
        code='scripts/validation/audit_GSE153855_donor_qc.py',
        files=['reports/reproducibility/GSE153855_source_validation_gate.json', 'reports/reproducibility/GSE153855_annotation_concordance.tsv', 'data/raw/validation/GSE153855/GSE153855_Expression_counts_HQ_allsamples.txt.gz']
    output: ['reports/reproducibility/GSE153855_donor_qc/cell_qc.tsv', 'reports/reproducibility/GSE153855_donor_qc/donor_qc_summary.tsv', 'reports/reproducibility/GSE153855_donor_qc/donor_celltype_markers.tsv', 'reports/reproducibility/GSE153855_donor_qc/donor_marker_contrasts.tsv', 'reports/reproducibility/GSE153855_donor_qc/donor_sex_markers.tsv', 'reports/reproducibility/GSE153855_donor_qc/donor_qc.json']
    log: "logs/snakemake/donor_level_qc.log"
    threads: 1
    resources: mem_mb=2000
    shell: "python {input.code:q} > {log:q} 2>&1"


rule common_covariate_sensitivity:
    input:
        code='scripts/validation/meta_common_covariate.R',
        files=['results/validation/GSE153855/replication_scores.tsv', 'results/validation/E-MTAB-5061/replication_scores.tsv', 'results/validation/meta/exploratory_pooled_scores.tsv', 'config/validation_independence.txt']
    output: ['results/validation/common_covariate/cohort_inputs.tsv', 'results/validation/common_covariate/exploratory_pooled_estimates.tsv', 'results/validation/common_covariate/exploratory_original_vs_unadjusted.tsv', 'results/validation/common_covariate/sessionInfo.txt']
    log: "logs/snakemake/common_covariate_sensitivity.log"
    threads: 1
    resources: mem_mb=2000
    shell: "Rscript {input.code:q} > {log:q} 2>&1"


rule proteasome_BMI_sensitivity:
    input:
        code='scripts/robustness/proteasome_module_BMI.R',
        files=['figures/manuscript/Figure5C_module_scores_by_donor.tsv', 'results/expression/GSE221156/BMI_sensitivity_samples.tsv', 'results/enrichment/GSE221156/proteasome29_sensitivity_gene_results.tsv']
    output: ['results/robustness/GSE221156/proteasome_module_BMI/module_regression.tsv', 'results/robustness/GSE221156/proteasome_module_BMI/primary_significant_genes.tsv', 'results/robustness/GSE221156/proteasome_module_BMI/analysis_donors.tsv', 'results/robustness/GSE221156/proteasome_module_BMI/sessionInfo.txt']
    log: "logs/snakemake/proteasome_BMI_sensitivity.log"
    threads: 1
    resources: mem_mb=2000
    shell: "Rscript {input.code:q} > {log:q} 2>&1"


rule chemistry_interaction_summary:
    input:
        code='scripts/robustness/summarize_chemistry_interaction.py',
        files=['results/robustness/GSE221156/chemistry_interaction/core285_interaction.tsv']
    output: ['results/robustness/GSE221156/chemistry_interaction/interaction_quantiles.tsv', 'results/robustness/GSE221156/chemistry_interaction/direction_discordant_genes.tsv', 'results/robustness/GSE221156/chemistry_interaction/interaction_summary.json']
    log: "logs/snakemake/chemistry_interaction_summary.log"
    threads: 1
    resources: mem_mb=1000
    shell: "python {input.code:q} > {log:q} 2>&1"


rule v26_scientific_validation_gate:
    input:
        code='workflow/scripts/check_v26.py',
        files=['reports/reproducibility/statistical_validation_gate.json', 'reports/reproducibility/scientific_benchmarks.json', 'results/robustness/GSE221156/chemistry_interaction/gene_interaction.tsv', 'results/robustness/GSE221156/chemistry_interaction/core285_interaction.tsv', 'results/robustness/GSE221156/chemistry_interaction/module_interaction.tsv', 'config/gene_sets/prereg_v2.sha256', 'config/gene_sets/proteasome29.sha256', 'config/gene_sets/core279_strict.tsv', 'config/gene_sets/kchannel5.tsv', 'config/gene_sets/proteasome29.tsv', 'reports/reproducibility/GSE153855_donor_qc/cell_qc.tsv', 'reports/reproducibility/GSE153855_donor_qc/donor_qc_summary.tsv', 'reports/reproducibility/GSE153855_donor_qc/donor_celltype_markers.tsv', 'reports/reproducibility/GSE153855_donor_qc/donor_marker_contrasts.tsv', 'reports/reproducibility/GSE153855_donor_qc/donor_sex_markers.tsv', 'reports/reproducibility/GSE153855_donor_qc/donor_qc.json', 'results/validation/common_covariate/cohort_inputs.tsv', 'results/validation/common_covariate/exploratory_pooled_estimates.tsv', 'results/validation/common_covariate/exploratory_original_vs_unadjusted.tsv', 'results/validation/common_covariate/sessionInfo.txt', 'results/robustness/GSE221156/proteasome_module_BMI/module_regression.tsv', 'results/robustness/GSE221156/proteasome_module_BMI/primary_significant_genes.tsv', 'results/robustness/GSE221156/proteasome_module_BMI/analysis_donors.tsv', 'results/robustness/GSE221156/proteasome_module_BMI/sessionInfo.txt', 'results/robustness/GSE221156/chemistry_interaction/interaction_quantiles.tsv', 'results/robustness/GSE221156/chemistry_interaction/direction_discordant_genes.tsv', 'results/robustness/GSE221156/chemistry_interaction/interaction_summary.json']
    output: ['reports/reproducibility/v26_scientific_validation_gate.json']
    log: "logs/snakemake/v26_scientific_validation_gate.log"
    threads: 1
    resources: mem_mb=2000
    shell: "python {input.code:q} > {log:q} 2>&1"
