#!/usr/bin/env Rscript
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/validation/meta_analysis_replication.R
# Description:  Conditional exploratory random-effects meta-analysis of replication scores across cohorts.
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================
#
# Run from the repository root, after both replication scripts:
#   Rscript scripts/validation/meta_analysis_replication.R 2>&1 | tee logs/meta_analysis_replication.log
#
# V26 correction: cohort-specific primary inference; any pooling is conditional exploratory.

if (!requireNamespace("metafor", quietly = TRUE))
  stop("Install metafor first: install.packages('metafor')", call. = FALSE)

cohort_params <- c(GSE153855 = 2, `E-MTAB-5061` = 4)  # model parameters in each cohort's primary model
gate_file <- "config/validation_independence.txt"
out_dir <- "results/validation/meta"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

gate <- trimws(readLines("config/validation_independence.txt", warn = FALSE))
stopifnot(identical(gate[grepl("^INDEPENDENCE_CONFIRMED=", gate)], "INDEPENDENCE_CONFIRMED=FALSE"),
          identical(gate[grepl("^EXPLORATORY_POOLING_ALLOWED=", gate)], "EXPLORATORY_POOLING_ALLOWED=TRUE"),
          identical(gate[grepl("^PRIMARY_POOLING_ALLOWED=", gate)], "PRIMARY_POOLING_ALLOWED=FALSE"))

files <- Sys.glob("results/validation/*/replication_scores.tsv")
files <- files[basename(dirname(files)) %in% names(cohort_params)]
if (length(files) < 2) stop("Need results from both cohorts; found: ", paste(files, collapse = ", "), call. = FALSE)
d <- do.call(rbind, lapply(files, function(f) cbind(cohort = basename(dirname(f)), read.delim(f))))
d <- d[d$donor_set == "primary_min10", ]
d$n <- d$n_ND + d$n_T2D
stopifnot(all(is.finite(d$se)), all(d$se > 0), all(d$df > 0))
write.table(d, file.path(out_dir, "cohort_inputs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nCohort inputs (primary analyses):\n")
print(d[, c("cohort", "score", "n_ND", "n_T2D", "df", "estimate_T2D_minus_ND", "se", "p_two_sided")],
      row.names = FALSE, digits = 3)

expect <- c(core279_direction_aware = "higher", kchannel5 = "higher", proteasome29 = "lower")
res <- lapply(names(expect), function(s) {
  x <- d[d$score == s, ]
  re <- metafor::rma(yi = x$estimate_T2D_minus_ND, sei = x$se, method = "REML")
  fe <- metafor::rma(yi = x$estimate_T2D_minus_ND, sei = x$se, method = "FE")
  hk <- metafor::rma(yi = x$estimate_T2D_minus_ND, sei = x$se, method = "REML", test = "knha")
  data.frame(score = s, expected = expect[[s]], k = nrow(x),
             RE_estimate = re$b[1], RE_ci_low = re$ci.lb, RE_ci_high = re$ci.ub, RE_p = re$pval,
             FE_estimate = fe$b[1], FE_ci_low = fe$ci.lb, FE_ci_high = fe$ci.ub,
             HK_ci_low = hk$ci.lb, HK_ci_high = hk$ci.ub, I2 = re$I2, tau2 = re$tau2,
             inference_scope = "conditional_exploratory_assuming_independence")
})
res <- do.call(rbind, res)
stopifnot(nrow(d) == 6L, !anyDuplicated(d[c("cohort", "score")]), all(table(d$score) == 2L))
write.table(res, file.path(out_dir, "exploratory_pooled_scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n=== CONDITIONAL EXPLORATORY POOLED (REML) ===\n")
print(res, row.names = FALSE, digits = 3)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
