# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       workflow/rules/external_validation.smk
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

rule verify_GSE153855_archive:
    input:
        code='workflow/scripts/check_source_archive.py',
        files=['data/raw/validation/GSE153855/source_audit/GSE153855_RAW.tar', 'data/raw/validation/GSE153855/source_audit/source_archive.sha256', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656102_sample101_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656103_sample102_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656104_sample103_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656105_sample104_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656106_sample105_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656107_sample106_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656108_sample107_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656109_sample108_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656110_sample109_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656111_sample110_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656112_sample111_counts.tab.gz']
    output: ['reports/reproducibility/GSE153855_source_archive_verified.txt']
    log: "logs/snakemake/verify_GSE153855_archive.log"
    threads: 1
    resources: mem_mb=512
    shell: 'python {input.code:q} {input.files[0]:q} {input.files[1]:q} {output:q} data/raw/validation/GSE153855/source_audit/counts/GSM4656102_sample101_counts.tab.gz data/raw/validation/GSE153855/source_audit/counts/GSM4656103_sample102_counts.tab.gz data/raw/validation/GSE153855/source_audit/counts/GSM4656104_sample103_counts.tab.gz data/raw/validation/GSE153855/source_audit/counts/GSM4656105_sample104_counts.tab.gz data/raw/validation/GSE153855/source_audit/counts/GSM4656106_sample105_counts.tab.gz data/raw/validation/GSE153855/source_audit/counts/GSM4656107_sample106_counts.tab.gz data/raw/validation/GSE153855/source_audit/counts/GSM4656108_sample107_counts.tab.gz data/raw/validation/GSE153855/source_audit/counts/GSM4656109_sample108_counts.tab.gz data/raw/validation/GSE153855/source_audit/counts/GSM4656110_sample109_counts.tab.gz data/raw/validation/GSE153855/source_audit/counts/GSM4656111_sample110_counts.tab.gz data/raw/validation/GSE153855/source_audit/counts/GSM4656112_sample111_counts.tab.gz > {log:q} 2>&1'

rule audit_GSE153855_fingerprints:
    input:
        code='scripts/validation/audit_GSE153855_fingerprints_v3.py',
        files=['reports/reproducibility/input_integrity.json', 'reports/reproducibility/GSE153855_source_archive_verified.txt', 'data/raw/validation/GSE153855/GSE153855_Expression_counts_HQ_allsamples.txt.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656102_sample101_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656103_sample102_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656104_sample103_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656105_sample104_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656106_sample105_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656107_sample106_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656108_sample107_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656109_sample108_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656110_sample109_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656111_sample110_counts.tab.gz', 'data/raw/validation/GSE153855/source_audit/counts/GSM4656112_sample111_counts.tab.gz']
    output: ['reports/reproducibility/GSE153855_v3_fingerprint_genes.txt', 'reports/reproducibility/GSE153855_v3_fingerprint_mapping.tsv', 'reports/reproducibility/GSE153855_v3_fingerprint_audit.json']
    log: "logs/snakemake/audit_GSE153855_fingerprints.log"
    threads: 1
    resources: mem_mb=10000
    shell: 'python {input.code:q} > {log:q} 2>&1'

rule audit_GSE153855_annotation:
    input:
        code='scripts/validation/audit_GSE153855_annotation.py',
        files=['data/raw/validation/GSE153855/GSE153855_Cell_annotation.txt.gz', 'reports/reproducibility/GSE153855_v3_fingerprint_mapping.tsv', 'reports/reproducibility/GSE153855_v3_fingerprint_audit.json']
    output: ['reports/reproducibility/GSE153855_annotation_concordance.tsv', 'reports/reproducibility/GSE153855_annotation_discrepancies.tsv', 'reports/reproducibility/GSE153855_donor_confusion_matrix.tsv', 'reports/reproducibility/GSE153855_annotation_concordance.json']
    log: "logs/snakemake/audit_GSE153855_annotation.log"
    threads: 1
    resources: mem_mb=1000
    shell: 'python {input.code:q} > {log:q} 2>&1'

rule audit_GSE153855_disease:
    input:
        code='scripts/validation/audit_GSE153855_disease.py',
        files=['data/raw/validation/GSE153855/GSE153855_series_matrix.txt.gz', 'reports/reproducibility/GSE153855_annotation_concordance.tsv']
    output: ['reports/reproducibility/GSE153855_disease_concordance.tsv', 'reports/reproducibility/GSE153855_disease_concordance.json']
    log: "logs/snakemake/audit_GSE153855_disease.log"
    threads: 1
    resources: mem_mb=1000
    shell: 'python {input.code:q} > {log:q} 2>&1'

rule audit_GSE153855_markers:
    input:
        code='scripts/validation/audit_GSE153855_markers.py',
        files=['data/raw/validation/GSE153855/GSE153855_Expression_counts_HQ_allsamples.txt.gz', 'reports/reproducibility/GSE153855_annotation_concordance.tsv']
    output: ['reports/reproducibility/GSE153855_marker_alignment.tsv', 'reports/reproducibility/GSE153855_marker_detection.tsv', 'reports/reproducibility/GSE153855_marker_donor_means.tsv', 'reports/reproducibility/GSE153855_marker_audit.json']
    log: "logs/snakemake/audit_GSE153855_markers.log"
    threads: 1
    resources: mem_mb=2000
    shell: 'python {input.code:q} > {log:q} 2>&1'

rule audit_GSE153855_PRSS1:
    input:
        code='scripts/validation/audit_GSE153855_PRSS1.py',
        files=['data/raw/validation/GSE153855/GSE153855_Expression_counts_HQ_allsamples.txt.gz', 'reports/reproducibility/GSE153855_annotation_concordance.tsv']
    output: ['reports/reproducibility/GSE153855_PRSS1_suffix_audit.tsv', 'reports/reproducibility/GSE153855_PRSS1_suffix_audit.json']
    log: "logs/snakemake/audit_GSE153855_PRSS1.log"
    threads: 1
    resources: mem_mb=2000
    shell: 'python {input.code:q} > {log:q} 2>&1'

rule validate_external_source:
    input:
        code='workflow/scripts/check_external.py',
        files=['reports/reproducibility/GSE153855_v3_fingerprint_audit.json', 'reports/reproducibility/GSE153855_annotation_concordance.json', 'reports/reproducibility/GSE153855_disease_concordance.json', 'reports/reproducibility/GSE153855_marker_audit.json', 'reports/reproducibility/GSE153855_PRSS1_suffix_audit.json']
    output: ['reports/reproducibility/GSE153855_source_validation_gate.json']
    log: "logs/snakemake/validate_external_source.log"
    threads: 1
    resources: mem_mb=512
    shell: 'python {input.code:q} {input.files:q} {output:q} > {log:q} 2>&1'
