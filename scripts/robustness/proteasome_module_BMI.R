# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/robustness/proteasome_module_BMI.R
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================


# Post hoc proteasome module BMI sensitivity
# Preserve existing donor-level module scores.

scores <- read.delim(
  "figures/manuscript/Figure5C_module_scores_by_donor.tsv"
)

meta <- read.delim(
  "results/expression/GSE221156/BMI_sensitivity_samples.tsv"
)

stopifnot(
  !anyDuplicated(scores$donor),
  !anyDuplicated(meta$donor_id),
  all(meta$donor_id %in% scores$donor)
)

d <- merge(
  scores, meta,
  by.x = "donor",
  by.y = "donor_id",
  suffixes = c("_score", "_meta")
)

stopifnot(
  nrow(d) == nrow(meta),
  all(d$disease == d$disease_status),
  all(d$chemistry_score == d$chemistry_meta)
)

d$disease <- factor(
  d$disease, levels = c("ND", "T2D")
)

d$chemistry <- factor(d$chemistry_meta)
d$sex <- factor(d$sex)

required <- c(
  "module_score", "disease", "chemistry",
  "sex", "age_z", "BMI_z"
)

stopifnot(
  all(complete.cases(d[, required])),
  all(is.finite(d$module_score)),
  all(is.finite(d$age_z)),
  all(is.finite(d$BMI_z))
)

# Same donors in both models:
# isolate sensitivity to adding BMI.

models <- list(
  matched_without_BMI = lm(
    module_score ~ chemistry + sex +
      age_z + disease,
    data = d
  ),
  BMI_adjusted = lm(
    module_score ~ chemistry + sex +
      age_z + BMI_z + disease,
    data = d
  )
)

extract <- function(fit, name) {

  stopifnot(
    nobs(fit) == nrow(d),
    fit$rank == length(coef(fit)),
    df.residual(fit) > 0
  )

  s <- coef(summary(fit))
  term <- "diseaseT2D"

  stopifnot(term %in% rownames(s))

  ci <- confint(fit, term, level = 0.95)

  data.frame(
    model = name,
    n_donors = nobs(fit),
    n_ND = sum(d$disease == "ND"),
    n_T2D = sum(d$disease == "T2D"),
    estimate = s[term, 1],
    se = s[term, 2],
    df = df.residual(fit),
    ci_low = ci[1],
    ci_high = ci[2],
    p_value = s[term, 4],
    adjusted_R2 = summary(fit)$adj.r.squared
  )
}

out <- do.call(
  rbind,
  lapply(names(models), function(n) {
    extract(models[[n]], n)
  })
)

# Identify individually significant module genes.

genes <- read.delim(
  paste0(
    "results/enrichment/GSE221156/",
    "proteasome29_sensitivity_gene_results.tsv"
  )
)

stopifnot(
  nrow(genes) == 87L,
  length(unique(genes$gene_id)) == 29L,
  !anyDuplicated(genes[c("gene_id", "model")])
)

sig <- subset(
  genes,
  model == "primary" &
    DESeq2_FDR_native < 0.05 &
    edgeR_FDR < 0.05
)

sig <- sig[, c(
  "gene_id", "gene_symbol",
  "DESeq2_log2FC", "DESeq2_FDR_native",
  "edgeR_log2FC", "edgeR_FDR"
)]

outdir <- paste0(
  "results/robustness/GSE221156/",
  "proteasome_module_BMI"
)

dir.create(
  outdir, recursive = TRUE,
  showWarnings = FALSE
)

save_tsv <- function(x, name) {
  write.table(
    x, file.path(outdir, name),
    sep = "\t", quote = FALSE,
    row.names = FALSE
  )
}

save_tsv(out, "module_regression.tsv")
save_tsv(sig, "primary_significant_genes.tsv")
save_tsv(d[, c("donor", required)], "analysis_donors.tsv")

capture.output(
  sessionInfo(),
  file = file.path(outdir, "sessionInfo.txt")
)

cat("\n=== MODULE REGRESSION ===\n")
print(out, row.names = FALSE)

cat("\n=== SIGNIFICANT PROTEASOME GENES ===\n")
print(sig, row.names = FALSE)

cat("\n=== DONOR COMPOSITION ===\n")
print(table(d$disease, d$chemistry))

cat("\nPASS: Proteasome BMI sensitivity completed\n")
