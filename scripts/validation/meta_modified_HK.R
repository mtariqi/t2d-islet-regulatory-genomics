# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/validation/meta_modified_HK.R
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

library(metafor)
gate <- trimws(readLines("config/validation_independence.txt", warn = FALSE))
stopifnot(identical(gate[grepl("^INDEPENDENCE_CONFIRMED=", gate)], "INDEPENDENCE_CONFIRMED=FALSE"),
          identical(gate[grepl("^EXPLORATORY_POOLING_ALLOWED=", gate)], "EXPLORATORY_POOLING_ALLOWED=TRUE"),
          identical(gate[grepl("^PRIMARY_POOLING_ALLOWED=", gate)], "PRIMARY_POOLING_ALLOWED=FALSE"))


d <- read.delim(
  "results/validation/meta/cohort_inputs.tsv"
)

stopifnot(
  nrow(d) == 6,
  all(is.finite(d$se)),
  all(d$se > 0)
)

results <- lapply(unique(d$score), function(s) {

  x <- d[d$score == s, ]

  stopifnot(nrow(x) == 2)

  re <- rma(
    yi = x$estimate_T2D_minus_ND,
    sei = x$se,
    method = "REML"
  )

  hk <- rma(
    yi = x$estimate_T2D_minus_ND,
    sei = x$se,
    method = "REML",
    test = "knha"
  )

  modified_hk <- rma(
    yi = x$estimate_T2D_minus_ND,
    sei = x$se,
    method = "REML",
    test = "adhoc"
  )

  data.frame(
    score = s,
    k = nrow(x),
    estimate = as.numeric(re$b),
    RE_ci_low = re$ci.lb,
    RE_ci_high = re$ci.ub,
    RE_p = re$pval,
    HK_ci_low = hk$ci.lb,
    HK_ci_high = hk$ci.ub,
    HK_p = hk$pval,
    modified_HK_ci_low = modified_hk$ci.lb,
    modified_HK_ci_high = modified_hk$ci.ub,
    modified_HK_p = modified_hk$pval,
    I2 = re$I2,
    tau2 = re$tau2
  )
})

result <- do.call(rbind, results)
result$inference_scope <- "conditional_exploratory_assuming_independence"

write.table(
  result,
  "results/validation/meta/exploratory_modified_HK_sensitivity.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(result, digits = 5, row.names = FALSE)
