
#!/usr/bin/env Rscript
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/validation/sex_sensitivity_GSE153855.R
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================


# Exploratory GSE153855 inferred-sex sensitivity analysis.
# Original donor set, normalized expression and signature
# memberships are preserved.
# RNA-based inferred sex patterns are not verified donor sex.

options(stringsAsFactors = FALSE)

rds_file <- paste0(
  "results/validation/common_gene/",
  "GSE153855_primary.rds"
)

sex_file <- paste0(
  "reports/reproducibility/GSE153855_sex_audit/",
  "inferred_donor_sex_patterns.tsv"
)

original_file <- paste0(
  "results/validation/GSE153855/",
  "replication_scores.tsv"
)

out <- "results/validation/GSE153855_sex_sensitivity"

dir.create(
  out,
  recursive = TRUE,
  showWarnings = FALSE
)

obj <- readRDS(rds_file)
z <- obj$z
m <- obj$metadata
g <- obj$membership

sex <- read.delim(sex_file)
original <- read.delim(original_file)

original <- original[
  original$donor_set == "primary_min10", ]

stopifnot(
  nrow(m) == 10,
  ncol(z) == 10,
  !anyDuplicated(m$donor),
  !anyDuplicated(sex$donor),
  !anyDuplicated(rownames(z)),
  identical(colnames(z), as.character(m$donor)),
  all(is.finite(z))
)

i <- match(m$donor, sex$donor)

stopifnot(!anyNA(i))

m$inferred_sex_pattern <- factor(
  sex$inferred_sex_pattern[i],
  levels = c("XX_like", "XY_like")
)

m$dis <- factor(
  m$dis,
  levels = c("ND", "T2D")
)

stopifnot(
  !anyNA(m$dis),
  !anyNA(m$inferred_sex_pattern),
  sum(m$dis == "ND") == 6,
  sum(m$dis == "T2D") == 4
)

stopifnot(
  length(g$up) > 0,
  length(g$down) > 0,
  length(g$up) + length(g$down) == 197,
  length(intersect(g$up, g$down)) == 0,
  length(g$potassium) == 5,
  length(g$proteasome) == 29,
  all(unlist(g) %in% rownames(z))
)

# Reconstruct precisely the original frozen scores.

scores <- list(

  core279_direction_aware =
    colMeans(z[g$up, , drop = FALSE]) -
    colMeans(z[g$down, , drop = FALSE]),

  kchannel5 =
    colMeans(z[g$potassium, , drop = FALSE]),

  proteasome29 =
    colMeans(z[g$proteasome, , drop = FALSE])
)

expected <- c(
  core279_direction_aware = "higher",
  kchannel5 = "higher",
  proteasome29 = "lower"
)

n_genes <- c(
  core279_direction_aware = 197,
  kchannel5 = 5,
  proteasome29 = 29
)

# Check design feasibility.

X <- model.matrix(
  ~ inferred_sex_pattern + dis,
  data = m
)

stopifnot(
  nrow(X) == 10,
  ncol(X) == 3,
  qr(X)$rank == ncol(X)
)

cat("\n=== DONOR DISTRIBUTION ===\n")
print(table(m$dis, m$inferred_sex_pattern))

cat("\nDesign rank:", qr(X)$rank, "\n")
cat("Residual df:", nrow(X) - qr(X)$rank, "\n")
cat("Condition number:", kappa(X, exact = TRUE), "\n")

extract_result <- function(fit, signature, model) {

  cf <- summary(fit)$coefficients
  ci <- confint(fit)

  term <- "disT2D"

  stopifnot(term %in% rownames(cf))

  est <- cf[term, 1]

  data.frame(
    signature = signature,
    model = model,
    n_ND = sum(m$dis == "ND"),
    n_T2D = sum(m$dis == "T2D"),
    genes_used = n_genes[[signature]],
    estimate_T2D_minus_ND = est,
    se = cf[term, 2],
    df = df.residual(fit),
    ci_low = ci[term, 1],
    ci_high = ci[term, 2],
    p_two_sided = cf[term, 4],
    expected = expected[[signature]],
    direction_as_expected =
      sign(est) == ifelse(
        expected[[signature]] == "higher", 1, -1
      )
  )
}

results <- list()
checks <- list()

numeric_fields <- c(
  "estimate_T2D_minus_ND",
  "se",
  "df",
  "ci_low",
  "ci_high",
  "p_two_sided"
)

for (s in names(scores)) {

  m$score <- as.numeric(scores[[s]])

  fit0 <- lm(score ~ dis, data = m)

  r0 <- extract_result(
    fit0, s, "original_unadjusted"
  )

  ref <- original[original$score == s, ]

  stopifnot(
    nrow(ref) == 1,
    ref$genes_used == n_genes[[s]]
  )

  delta <- abs(
    unlist(r0[numeric_fields], use.names = FALSE) -
    unlist(ref[numeric_fields], use.names = FALSE)
  )

  stopifnot(all(delta < 1e-8))

  checks[[s]] <- data.frame(
    signature = s,
    max_absolute_difference = max(delta),
    original_reproduced = TRUE
  )

  cat("PASS: Original score reproduced:", s, "\n")

  fit1 <- lm(
    score ~ inferred_sex_pattern + dis,
    data = m
  )

  r1 <- extract_result(
    fit1, s, "exploratory_inferred_sex_adjusted"
  )

  results[[s]] <- rbind(r0, r1)
}

result_table <- do.call(rbind, results)
checks_table <- do.call(rbind, checks)

donor_scores <- data.frame(
  donor = m$donor,
  disease = m$dis,
  inferred_sex_pattern = m$inferred_sex_pattern,
  as.data.frame(scores)
)

write.table(
  result_table,
  file.path(out, "score_model_comparison.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  checks_table,
  file.path(out, "original_score_reproduction.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  donor_scores,
  file.path(out, "donor_scores.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  data.frame(
    n_donors = nrow(X),
    parameters = ncol(X),
    rank = qr(X)$rank,
    residual_df = nrow(X) - qr(X)$rank,
    condition_number = kappa(X, exact = TRUE),
    reported_sex_verified = FALSE,
    prespecified_analysis = FALSE
  ),
  file.path(out, "design_feasibility.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out, "sessionInfo.txt")
)

cat("\n=== ORIGINAL VERSUS ADJUSTED RESULTS ===\n")

print(result_table, digits = 5, row.names = FALSE)

cat("\nPASS: Exploratory inferred-sex sensitivity analysis\n")
cat("All original unadjusted score estimates reproduced.\n")
cat("Original replication outputs untouched.\n")

