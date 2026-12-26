# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       workflow/rules/statistical_validation.smk
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

rule audit_replication_statistics:
    input:
        code="scripts/validation/audit_replication_statistics.py",
        gse="results/validation/GSE153855/replication_scores.tsv",
        emtab="results/validation/E-MTAB-5061/replication_scores.tsv",
        meta="results/validation/meta/cohort_inputs.tsv"
    output:
        json="reports/reproducibility/replication_statistics_audit.json",
        tsv="reports/reproducibility/replication_statistics_audit.tsv"
    log:
        "logs/snakemake/audit_replication_statistics.log"
    threads: 1
    resources:
        mem_mb=1000
    shell:
        "python {input.code:q} > {log:q} 2>&1"


rule modified_hk:
    input:
        code="scripts/validation/meta_modified_HK.R",
        gate="config/validation_independence.txt",
        meta="results/validation/meta/cohort_inputs.tsv"
    output:
        "results/validation/meta/exploratory_modified_HK_sensitivity.tsv"
    log:
        "logs/snakemake/modified_hk.log"
    threads: 1
    resources:
        mem_mb=2000
    shell:
        "Rscript {input.code:q} > {log:q} 2>&1"


rule common_gene_sensitivity:
    input:
        code="scripts/validation/common_gene_sensitivity.R",
        gate="config/validation_independence.txt",
        gse="results/validation/common_gene/GSE153855_primary.rds",
        emtab="results/validation/common_gene/EMTAB5061_primary.rds",
        meta="results/validation/meta/cohort_inputs.tsv",
        pooled="results/validation/meta/exploratory_pooled_scores.tsv"
    output:
        membership="results/validation/common_gene/common_gene_membership.tsv",
        reconstruction="results/validation/common_gene/original_reconstruction_audit.tsv",
        cohort="results/validation/common_gene/cohort_estimates.tsv",
        pooled="results/validation/common_gene/exploratory_pooled_estimates.tsv",
        comparison="results/validation/common_gene/exploratory_original_vs_common_gene.tsv",
        session="results/validation/common_gene/sessionInfo.txt"
    log:
        "logs/snakemake/common_gene_sensitivity.log"
    threads: 1
    resources:
        mem_mb=2000
    shell:
        "Rscript {input.code:q} > {log:q} 2>&1"


rule statistical_validation_gate:
    input:
        code="workflow/scripts/check_statistics.py",
        gate="config/validation_independence.txt",
        original_pool="results/validation/meta/exploratory_pooled_scores.tsv",
        audit="reports/reproducibility/replication_statistics_audit.json",
        hk="results/validation/meta/exploratory_modified_HK_sensitivity.tsv",
        membership="results/validation/common_gene/common_gene_membership.tsv",
        reconstruction="results/validation/common_gene/original_reconstruction_audit.tsv",
        cohort="results/validation/common_gene/cohort_estimates.tsv",
        pooled="results/validation/common_gene/exploratory_pooled_estimates.tsv",
        comparison="results/validation/common_gene/exploratory_original_vs_common_gene.tsv",
        primary="results/validation/meta/cohort_inputs.tsv",
        source="reports/reproducibility/GSE153855_source_validation_gate.json"
    output:
        "reports/reproducibility/statistical_validation_gate.json"
    log:
        "logs/snakemake/statistical_validation_gate.log"
    threads: 1
    resources:
        mem_mb=1000
    shell:
        "python {input.code:q} > {log:q} 2>&1"
