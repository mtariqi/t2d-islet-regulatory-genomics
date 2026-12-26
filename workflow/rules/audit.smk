# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       workflow/rules/audit.smk
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

rule verify_inputs:
    input:
        script="workflow/scripts/verify_inputs.py",
        manifests=[
            config["discovery"]["checksum"],
            "config/gene_sets/prereg_v2.sha256",
            "config/gene_sets/proteasome29.sha256",
            "data/raw/validation/GSE153855/SHA256SUMS",
            "data/raw/validation/E-MTAB-5061/SHA256SUMS"
        ],
        data=[
            config["discovery"]["h5ad"],
            config["signatures"]["core279"],
            config["signatures"]["kchannel5"],
            config["signatures"]["proteasome29"],
            "data/raw/validation/GSE153855/GSE153855_Cell_annotation.txt.gz",
            "data/raw/validation/GSE153855/GSE153855_Expression_counts_HQ_allsamples.txt.gz",
            "data/raw/validation/GSE153855/GSE153855_series_matrix.txt.gz",
            "data/raw/validation/E-MTAB-5061/E-MTAB-5061.idf.txt",
            "data/raw/validation/E-MTAB-5061/E-MTAB-5061.sdrf.txt",
            "data/raw/validation/E-MTAB-5061/pancreas_refseq_rpkms_counts_3514sc.txt"
        ]
    output:
        "reports/reproducibility/input_integrity.json"
    log:
        "logs/snakemake/verify_inputs.log"
    threads: 1
    resources:
        mem_mb=512
    shell:
        """
        python {input.script:q} \
            {output:q} \
            {input.manifests:q} \
            > {log:q} 2>&1
        """
