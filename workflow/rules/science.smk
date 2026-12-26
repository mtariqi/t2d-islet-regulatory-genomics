# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       workflow/rules/science.smk
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

rule validate_h5ad:
    input:
        code='scripts/validate_beta_h5ad.py',
        files=['reports/reproducibility/input_integrity.json', 'data/raw/GSE221156/beta_cells.h5ad', 'GSE221156_audit/metadata/GSE221156_donors.tsv', 'GSE221156_audit/metadata/GSE221156_library_donor_links.tsv']
    output: ['metadata/GSE221156_beta_validation.json', 'metadata/GSE221156_beta_library_donor_cells.tsv']
    log: 'logs/snakemake/validate_h5ad.log'
    threads: 1
    resources: mem_mb=4000
    shell: 'python {input.code:q}  > {log:q} 2>&1'

rule pseudobulk:
    input:
        code='scripts/build_beta_pseudobulk.py',
        files=['metadata/GSE221156_beta_validation.json', 'data/raw/GSE221156/beta_cells.h5ad', 'GSE221156_audit/metadata/GSE221156_donors.tsv', 'GSE221156_audit/metadata/GSE221156_libraries.tsv', 'GSE221156_audit/metadata/GSE221156_library_donor_links.tsv']
    output: ['data/processed/GSE221156/beta_pseudobulk_counts.tsv.gz', 'metadata/GSE221156_beta_pseudobulk_samples.tsv', 'metadata/GSE221156_beta_gene_annotations.tsv', 'metadata/GSE221156_beta_pseudobulk_summary.json']
    log: 'logs/snakemake/pseudobulk.log'
    threads: 1
    resources: mem_mb=6000
    shell: 'python {input.code:q}  > {log:q} 2>&1'

rule design:
    input:
        code='scripts/check_beta_design.R',
        files=['metadata/GSE221156_beta_pseudobulk_samples.tsv']
    output: ['metadata/GSE221156_beta_design_checks.tsv']
    log: 'logs/snakemake/design.log'
    threads: 1
    resources: mem_mb=2000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule qc:
    input:
        code='scripts/qc_beta_pseudobulk.R',
        files=['data/processed/GSE221156/beta_pseudobulk_counts.tsv.gz', 'metadata/GSE221156_beta_pseudobulk_samples.tsv', 'metadata/GSE221156_beta_design_checks.tsv']
    output: ['results/qc/GSE221156/PCA_scores.tsv', 'results/qc/GSE221156/donor_QC.tsv', 'results/qc/GSE221156/beta_pseudobulk_QC.pdf', 'results/qc/GSE221156/beta_QC_vst.rds', 'results/qc/GSE221156/sessionInfo.txt']
    log: 'logs/snakemake/qc.log'
    threads: 1
    resources: mem_mb=4000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule umap:
    input:
        code='scripts/umap_beta_donors.R',
        files=['results/qc/GSE221156/beta_QC_vst.rds']
    output: ['results/qc/GSE221156/donor_UMAP_coordinates.tsv', 'results/qc/GSE221156/donor_UMAP_sensitivity.pdf', 'results/qc/GSE221156/UMAP_sessionInfo.txt']
    log: 'logs/snakemake/umap.log'
    threads: 1
    resources: mem_mb=2000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule de:
    input:
        code='scripts/compare_beta_DE_methods.R',
        files=['data/processed/GSE221156/beta_pseudobulk_counts.tsv.gz', 'metadata/GSE221156_beta_pseudobulk_samples.tsv', 'metadata/GSE221156_beta_gene_annotations.tsv', 'metadata/GSE221156_beta_design_checks.tsv']
    output: ['results/expression/GSE221156/primary_DESeq2_edgeR.tsv', 'results/expression/GSE221156/BMI_sensitivity_DESeq2_edgeR.tsv', 'results/expression/GSE221156/V3_only_DESeq2_edgeR.tsv', 'results/expression/GSE221156/primary_samples.tsv', 'results/expression/GSE221156/primary_tested_genes.tsv', 'results/expression/GSE221156/BMI_sensitivity_samples.tsv', 'results/expression/GSE221156/BMI_sensitivity_tested_genes.tsv', 'results/expression/GSE221156/V3_only_samples.tsv', 'results/expression/GSE221156/V3_only_tested_genes.tsv', 'results/expression/GSE221156/DESeq2_edgeR_effect_comparison.pdf', 'results/expression/GSE221156/method_comparison_summary.tsv', 'results/expression/GSE221156/sessionInfo.txt']
    log: 'logs/snakemake/de.log'
    threads: 1
    resources: mem_mb=8000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule robustness:
    input:
        code='scripts/summarize_beta_robustness.R',
        files=['results/expression/GSE221156/primary_DESeq2_edgeR.tsv', 'results/expression/GSE221156/BMI_sensitivity_DESeq2_edgeR.tsv', 'results/expression/GSE221156/V3_only_DESeq2_edgeR.tsv']
    output: ['results/expression/GSE221156/robustness/all_genes_robustness.tsv', 'results/expression/GSE221156/robustness/core_supported_genes.tsv', 'results/expression/GSE221156/robustness/robustness_summary.tsv', 'results/expression/GSE221156/robustness/sessionInfo.txt']
    log: 'logs/snakemake/robustness.log'
    threads: 1
    resources: mem_mb=2000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule lodo:
    input:
        code='scripts/influence/leave_one_donor_out.R',
        files=['data/processed/GSE221156/beta_pseudobulk_counts.tsv.gz', 'metadata/GSE221156_beta_pseudobulk_samples.tsv', 'results/expression/GSE221156/primary_DESeq2_edgeR.tsv']
    output: ['results/influence/GSE221156/full_refit.tsv', 'results/influence/GSE221156/all_donor_deletions.tsv', 'results/influence/GSE221156/gene_influence_summary.tsv', 'results/influence/GSE221156/sessionInfo.txt']
    log: 'logs/snakemake/lodo.log'
    threads: 1
    resources: mem_mb=10000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule assess_lodo:
    input:
        code='scripts/influence/assess_core285_lodo.R',
        files=['results/expression/GSE221156/robustness/core_supported_genes.tsv', 'results/influence/GSE221156/gene_influence_summary.tsv']
    output: ['results/influence/GSE221156/core285_lodo_assessment.tsv', 'results/influence/GSE221156/core285_lodo_review.tsv', 'results/influence/GSE221156/sessionInfo_assess_core285_lodo.txt']
    log: 'logs/snakemake/assess_lodo.log'
    threads: 1
    resources: mem_mb=2000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule plot_lodo:
    input:
        code='scripts/visualization/plot_core285_lodo.R',
        files=['results/influence/GSE221156/core285_lodo_assessment.tsv']
    output: ['figures/phase7/core285_lodo_robustness.pdf', 'figures/phase7/core285_lodo_robustness.png']
    log: 'logs/snakemake/plot_lodo.log'
    threads: 1
    resources: mem_mb=2000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule interaction:
    input:
        code='scripts/robustness/disease_chemistry_interaction.R',
        files=['data/processed/GSE221156/beta_pseudobulk_counts.tsv.gz', 'metadata/GSE221156_beta_pseudobulk_samples.tsv', 'results/expression/GSE221156/robustness/core_supported_genes.tsv', 'results/expression/GSE221156/primary_DESeq2_edgeR.tsv', 'config/gene_sets/proteasome29.tsv']
    output: ['results/robustness/GSE221156/chemistry_interaction/gene_interaction.tsv', 'results/robustness/GSE221156/chemistry_interaction/core285_interaction.tsv', 'results/robustness/GSE221156/chemistry_interaction/module_interaction.tsv', 'results/robustness/GSE221156/chemistry_interaction/sessionInfo.txt']
    log: 'logs/snakemake/interaction.log'
    threads: 1
    resources: mem_mb=8000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule enrichment_primary:
    input:
        code='scripts/enrichment/run_ranked_enrichment_models.R',
        files=['results/expression/GSE221156/primary_DESeq2_edgeR.tsv']
    output: ['results/enrichment/GSE221156/all_ranked_enrichment.tsv', 'results/enrichment/GSE221156/pathway_method_consensus.tsv', 'results/enrichment/GSE221156/sessionInfo.txt', 'results/enrichment/GSE221156/GO_BP_DESeq2_fgsea.tsv', 'results/enrichment/GSE221156/GO_BP_edgeR_fgsea.tsv', 'results/enrichment/GSE221156/Reactome_DESeq2_fgsea.tsv', 'results/enrichment/GSE221156/Reactome_edgeR_fgsea.tsv', 'figures/phase8/GO_BP_consensus_NES.pdf', 'figures/phase8/GO_BP_consensus_NES.png', 'figures/phase8/Reactome_consensus_NES.pdf', 'figures/phase8/Reactome_consensus_NES.png']
    log: 'logs/snakemake/enrichment_primary.log'
    threads: 1
    resources: mem_mb=4000
    shell: 'Rscript {input.code:q} primary > {log:q} 2>&1'

rule enrichment_BMI_sensitivity:
    input:
        code='scripts/enrichment/run_ranked_enrichment_models.R',
        files=['results/expression/GSE221156/BMI_sensitivity_DESeq2_edgeR.tsv']
    output: ['results/enrichment/GSE221156/BMI_sensitivity/all_ranked_enrichment.tsv', 'results/enrichment/GSE221156/BMI_sensitivity/pathway_method_consensus.tsv', 'results/enrichment/GSE221156/BMI_sensitivity/sessionInfo.txt', 'results/enrichment/GSE221156/BMI_sensitivity/GO_BP_DESeq2_fgsea.tsv', 'results/enrichment/GSE221156/BMI_sensitivity/GO_BP_edgeR_fgsea.tsv', 'results/enrichment/GSE221156/BMI_sensitivity/Reactome_DESeq2_fgsea.tsv', 'results/enrichment/GSE221156/BMI_sensitivity/Reactome_edgeR_fgsea.tsv', 'figures/phase8/BMI_sensitivity/GO_BP_consensus_NES.pdf', 'figures/phase8/BMI_sensitivity/GO_BP_consensus_NES.png', 'figures/phase8/BMI_sensitivity/Reactome_consensus_NES.pdf', 'figures/phase8/BMI_sensitivity/Reactome_consensus_NES.png']
    log: 'logs/snakemake/enrichment_BMI_sensitivity.log'
    threads: 1
    resources: mem_mb=4000
    shell: 'Rscript {input.code:q} BMI_sensitivity > {log:q} 2>&1'

rule enrichment_V3_only:
    input:
        code='scripts/enrichment/run_ranked_enrichment_models.R',
        files=['results/expression/GSE221156/V3_only_DESeq2_edgeR.tsv']
    output: ['results/enrichment/GSE221156/V3_only/all_ranked_enrichment.tsv', 'results/enrichment/GSE221156/V3_only/pathway_method_consensus.tsv', 'results/enrichment/GSE221156/V3_only/sessionInfo.txt', 'results/enrichment/GSE221156/V3_only/GO_BP_DESeq2_fgsea.tsv', 'results/enrichment/GSE221156/V3_only/GO_BP_edgeR_fgsea.tsv', 'results/enrichment/GSE221156/V3_only/Reactome_DESeq2_fgsea.tsv', 'results/enrichment/GSE221156/V3_only/Reactome_edgeR_fgsea.tsv', 'figures/phase8/V3_only/GO_BP_consensus_NES.pdf', 'figures/phase8/V3_only/GO_BP_consensus_NES.png', 'figures/phase8/V3_only/Reactome_consensus_NES.pdf', 'figures/phase8/V3_only/Reactome_consensus_NES.png']
    log: 'logs/snakemake/enrichment_V3_only.log'
    threads: 1
    resources: mem_mb=4000
    shell: 'Rscript {input.code:q} V3_only > {log:q} 2>&1'

rule reduce:
    input:
        code='scripts/enrichment/reduce_pathway_redundancy.R',
        files=['results/enrichment/GSE221156/pathway_method_consensus.tsv', 'results/enrichment/GSE221156/all_ranked_enrichment.tsv']
    output: ['results/enrichment/GSE221156/pathway_redundancy_clusters.tsv', 'results/enrichment/GSE221156/representative_pathways.tsv']
    log: 'logs/snakemake/reduce.log'
    threads: 1
    resources: mem_mb=2000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule reduce_v2:
    input:
        code='scripts/enrichment/reduce_pathway_redundancy_v2.R',
        files=['results/enrichment/GSE221156/pathway_redundancy_clusters.tsv']
    output: ['results/enrichment/GSE221156/pathway_redundancy_clusters_v2.tsv', 'results/enrichment/GSE221156/representative_pathways_v2.tsv']
    log: 'logs/snakemake/reduce_v2.log'
    threads: 1
    resources: mem_mb=2000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule characterize:
    input:
        code='scripts/enrichment/characterize_shared_reactome_genes.R',
        files=['results/enrichment/GSE221156/pathway_redundancy_clusters_v2.tsv', 'results/expression/GSE221156/primary_DESeq2_edgeR.tsv']
    output: ['results/enrichment/GSE221156/Reactome_negative18_shared29_gene_characterization.tsv']
    log: 'logs/snakemake/characterize.log'
    threads: 1
    resources: mem_mb=2000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule membership:
    input:
        code='scripts/enrichment/audit_leading_edge_membership.R',
        files=['results/enrichment/GSE221156/pathway_redundancy_clusters_v2.tsv', 'results/enrichment/GSE221156/all_ranked_enrichment.tsv']
    output: ['results/enrichment/GSE221156/Reactome_negative18_membership_audit.tsv']
    log: 'logs/snakemake/membership.log'
    threads: 1
    resources: mem_mb=2000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule compare_enrichment:
    input:
        code='scripts/enrichment/compare_enrichment_models.R',
        files=['results/enrichment/GSE221156/pathway_redundancy_clusters_v2.tsv', 'results/enrichment/GSE221156/pathway_method_consensus.tsv', 'results/enrichment/GSE221156/BMI_sensitivity/pathway_method_consensus.tsv', 'results/enrichment/GSE221156/V3_only/pathway_method_consensus.tsv']
    output: ['results/enrichment/GSE221156/cross_model_pathway_robustness.tsv', 'results/enrichment/GSE221156/proteasome38_cross_model_robustness.tsv']
    log: 'logs/snakemake/compare_enrichment.log'
    threads: 1
    resources: mem_mb=2000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule proteasome_sensitivity:
    input:
        code='scripts/enrichment/audit_proteasome_sensitivity.R',
        files=['results/expression/GSE221156/primary_DESeq2_edgeR.tsv', 'results/expression/GSE221156/BMI_sensitivity_DESeq2_edgeR.tsv', 'results/expression/GSE221156/V3_only_DESeq2_edgeR.tsv', 'results/enrichment/GSE221156/Reactome_negative18_shared29_gene_characterization.tsv']
    output: ['results/enrichment/GSE221156/proteasome29_sensitivity_gene_results.tsv', 'results/enrichment/GSE221156/proteasome29_cross_model_stability.tsv']
    log: 'logs/snakemake/proteasome_sensitivity.log'
    threads: 1
    resources: mem_mb=2000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule leading_edge:
    input:
        code='scripts/enrichment/extract_leading_edge.R',
        files=['results/expression/GSE221156/primary_DESeq2_edgeR.tsv', 'results/influence/GSE221156/core285_lodo_assessment.tsv', 'results/enrichment/GSE221156/all_ranked_enrichment.tsv']
    output: ['results/enrichment/GSE221156/selected_pathway_leading_edges.tsv']
    log: 'logs/snakemake/leading_edge.log'
    threads: 1
    resources: mem_mb=2000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule replicate_GSE153855:
    input:
        code='scripts/validation/replicate_GSE153855.R',
        files=['reports/reproducibility/GSE153855_source_validation_gate.json', 'reports/reproducibility/input_integrity.json', 'config/gene_sets/core279_strict.tsv', 'config/gene_sets/kchannel5.tsv', 'config/gene_sets/proteasome29.tsv', 'config/gene_sets/prereg_v2.sha256', 'config/gene_sets/proteasome29.sha256', 'data/raw/validation/GSE153855/GSE153855_Cell_annotation.txt.gz', 'data/raw/validation/GSE153855/GSE153855_Expression_counts_HQ_allsamples.txt.gz']
    output: ['results/validation/GSE153855/donors.tsv', 'results/validation/GSE153855/replication_scores.tsv', 'results/validation/GSE153855/replication_fry.tsv', 'results/validation/GSE153855/replication_per_gene_core279.tsv', 'results/validation/GSE153855/sessionInfo.txt', 'results/validation/common_gene/GSE153855_primary.rds']
    log: 'logs/snakemake/replicate_GSE153855.log'
    threads: 1
    resources: mem_mb=6000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule replicate_E_MTAB_5061:
    input:
        code='scripts/validation/replicate_EMTAB5061.R',
        files=['reports/reproducibility/input_integrity.json', 'config/gene_sets/core279_strict.tsv', 'config/gene_sets/kchannel5.tsv', 'config/gene_sets/proteasome29.tsv', 'config/gene_sets/prereg_v2.sha256', 'config/gene_sets/proteasome29.sha256', 'data/raw/validation/E-MTAB-5061/E-MTAB-5061.sdrf.txt', 'data/raw/validation/E-MTAB-5061/pancreas_refseq_rpkms_counts_3514sc.txt']
    output: ['results/validation/E-MTAB-5061/donors.tsv', 'results/validation/E-MTAB-5061/replication_scores.tsv', 'results/validation/E-MTAB-5061/replication_fry.tsv', 'results/validation/E-MTAB-5061/replication_per_gene_core279.tsv', 'results/validation/E-MTAB-5061/sessionInfo.txt', 'results/validation/E-MTAB-5061/donor_scores.tsv', 'results/validation/E-MTAB-5061/descriptive_min20.tsv', 'results/validation/common_gene/EMTAB5061_primary.rds']
    log: 'logs/snakemake/replicate_E_MTAB_5061.log'
    threads: 1
    resources: mem_mb=6000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule meta:
    input:
        code='scripts/validation/meta_analysis_replication.R',
        files=['results/validation/GSE153855/replication_scores.tsv', 'results/validation/E-MTAB-5061/replication_scores.tsv', 'config/validation_independence.txt']
    output: ['results/validation/meta/cohort_inputs.tsv', 'results/validation/meta/exploratory_pooled_scores.tsv', 'results/validation/meta/sessionInfo.txt']
    log: 'logs/snakemake/meta.log'
    threads: 1
    resources: mem_mb=2000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule forest:
    input:
        code='scripts/figures/make_figure6_replication.R',
        files=['results/validation/GSE153855/replication_scores.tsv', 'results/validation/E-MTAB-5061/replication_scores.tsv']
    output: ['figures/manuscript/Figure6_replication_forest.pdf', 'figures/manuscript/Figure6_replication_forest.png', 'figures/manuscript/Figure6_replication_forest.tiff']
    log: 'logs/snakemake/forest.log'
    threads: 1
    resources: mem_mb=2000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule manuscript_figures:
    input:
        code='scripts/figures/make_manuscript_figures.R',
        files=['data/processed/GSE221156/beta_pseudobulk_counts.tsv.gz', 'metadata/GSE221156_beta_pseudobulk_samples.tsv', 'results/expression/GSE221156/robustness/core_supported_genes.tsv', 'config/gene_sets/proteasome29.tsv', 'results/expression/GSE221156/primary_DESeq2_edgeR.tsv', 'results/expression/GSE221156/BMI_sensitivity_DESeq2_edgeR.tsv', 'results/expression/GSE221156/V3_only_DESeq2_edgeR.tsv']
    output: ['figures/manuscript/Figure2_volcano_and_method_concordance.pdf', 'figures/manuscript/Figure2_volcano_and_method_concordance.png', 'figures/manuscript/Figure2_volcano_and_method_concordance.tiff', 'figures/manuscript/Figure4B_excitability_donor_expression.pdf', 'figures/manuscript/Figure4B_excitability_donor_expression.png', 'figures/manuscript/Figure4B_excitability_donor_expression.tiff', 'figures/manuscript/Figure5B_proteasome_per_gene_heatmap.pdf', 'figures/manuscript/Figure5B_proteasome_per_gene_heatmap.png', 'figures/manuscript/Figure5B_proteasome_per_gene_heatmap.tiff', 'figures/manuscript/Figure5C_proteasome_module_score_by_donor.pdf', 'figures/manuscript/Figure5C_proteasome_module_score_by_donor.png', 'figures/manuscript/Figure5C_proteasome_module_score_by_donor.tiff', 'figures/manuscript/FigureS1_donor_PCA.pdf', 'figures/manuscript/FigureS1_donor_PCA.png', 'figures/manuscript/FigureS1_donor_PCA.tiff', 'figures/manuscript/Figure5C_module_scores_by_donor.tsv', 'figures/manuscript/sessionInfo_manuscript_figures.txt']
    log: 'logs/snakemake/manuscript_figures.log'
    threads: 1
    resources: mem_mb=4000
    shell: 'Rscript {input.code:q}  > {log:q} 2>&1'

rule scientific_benchmarks:
    input:
        code="workflow/scripts/check_science.py",
        files=["metadata/GSE221156_beta_pseudobulk_summary.json", "results/expression/GSE221156/method_comparison_summary.tsv", "results/expression/GSE221156/robustness/core_supported_genes.tsv", "results/influence/GSE221156/core285_lodo_assessment.tsv"]
    output: "reports/reproducibility/scientific_benchmarks.json"
    log: "logs/snakemake/scientific_benchmarks.log"
    shell: "python {input.code:q} {output:q} > {log:q} 2>&1"
