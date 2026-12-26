# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/validation/meta_common_covariate.R
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================


suppressPackageStartupMessages(library(metafor))

base <- "results/validation"

# Preserve the frozen primary analysis.
g <- read.delim(file.path(
  base, "GSE153855/replication_scores.tsv"
))

e <- read.delim(file.path(
  base, "E-MTAB-5061/replication_scores.tsv"
))

g <- subset(g, donor_set == "primary_min10")
e <- subset(e, donor_set == "sens_unadjusted")

g$cohort <- "GSE153855"
e$cohort <- "E-MTAB-5061"

d <- rbind(g, e)

stopifnot(
  nrow(d) == 6L,
  all(table(d$score) == 2L),
  all(d$n_ND == 6L),
  all(d$n_T2D == 4L),
  all(d$df == 8L),
  all(is.finite(d$se)),
  all(d$se > 0),
  !anyDuplicated(d[c("cohort", "score")])
)

# Retain the existing independence assumption.
gate <- trimws(readLines("config/validation_independence.txt", warn = FALSE))
stopifnot(identical(gate[grepl("^INDEPENDENCE_CONFIRMED=", gate)], "INDEPENDENCE_CONFIRMED=FALSE"),
          identical(gate[grepl("^EXPLORATORY_POOLING_ALLOWED=", gate)], "EXPLORATORY_POOLING_ALLOWED=TRUE"),
          identical(gate[grepl("^PRIMARY_POOLING_ALLOWED=", gate)], "PRIMARY_POOLING_ALLOWED=FALSE"))


results <- lapply(unique(d$score), function(s) {

  x <- d[d$score == s, ]

  re <- rma(
    yi = estimate_T2D_minus_ND,
    sei = se,
    data = x,
    method = "REML",
    test = "z"
  )

  hk <- rma(
    yi = estimate_T2D_minus_ND,
    sei = se,
    data = x,
    method = "REML",
    test = "knha"
  )

  mhk <- rma(
    yi = estimate_T2D_minus_ND,
    sei = se,
    data = x,
    method = "REML",
    test = "adhoc"
  )

  data.frame(
    score = s,
    analysis = "both_unadjusted_posthoc",
    k = re$k,
    estimate = as.numeric(re$b),
    RE_ci_low = re$ci.lb,
    RE_ci_high = re$ci.ub,
    RE_p = re$pval,
    HK_ci_low = hk$ci.lb,
    HK_ci_high = hk$ci.ub,
    HK_p = hk$pval,
    modified_HK_ci_low = mhk$ci.lb,
    modified_HK_ci_high = mhk$ci.ub,
    modified_HK_p = mhk$pval,
    I2 = re$I2,
    tau2 = re$tau2
  )
})

out <- do.call(rbind, results)
out$inference_scope <- "conditional_exploratory_assuming_independence"

primary <- read.delim(file.path(
  base, "meta/exploratory_pooled_scores.tsv"
))

comparison <- merge(
  primary,
  out,
  by = "score",
  suffixes = c("_primary", "_unadjusted")
)

comparison$effect_change <-
  comparison$estimate - comparison$RE_estimate

comparison$direction_preserved <-
  sign(comparison$estimate) ==
  sign(comparison$RE_estimate)

stopifnot(nrow(comparison) == 3L)

outdir <- file.path(base, "common_covariate")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

save_tsv <- function(x, name) {
  write.table(
    x, file.path(outdir, name),
    sep = "\t", quote = FALSE,
    row.names = FALSE
  )
}

save_tsv(d, "cohort_inputs.tsv")
save_tsv(out, "exploratory_pooled_estimates.tsv")
comparison$inference_scope <- "conditional_exploratory_assuming_independence"
save_tsv(comparison, "exploratory_original_vs_unadjusted.tsv")

capture.output(
  sessionInfo(),
  file = file.path(outdir, "sessionInfo.txt")
)

print(out, row.names = FALSE)

cat("\nPASS: Common-covariate sensitivity completed\n")
