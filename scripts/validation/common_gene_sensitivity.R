# Author: Md Tariqul Islam | Northeastern University
# Affiliation: SCIRED | UAMS | UWF | ADA Forsyth Institute
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Save as scripts/validation/common_gene_sensitivity.R

library(metafor)
gate <- trimws(readLines("config/validation_independence.txt", warn = FALSE))
stopifnot(identical(gate[grepl("^INDEPENDENCE_CONFIRMED=", gate)], "INDEPENDENCE_CONFIRMED=FALSE"),
          identical(gate[grepl("^EXPLORATORY_POOLING_ALLOWED=", gate)], "EXPLORATORY_POOLING_ALLOWED=TRUE"),
          identical(gate[grepl("^PRIMARY_POOLING_ALLOWED=", gate)], "PRIMARY_POOLING_ALLOWED=FALSE"))


options(digits = 16)

base <- "results/validation"
out <- file.path(base, "common_gene")

cohorts <- list(
  GSE153855 = readRDS(
    file.path(out, "GSE153855_primary.rds")
  ),
  `E-MTAB-5061` = readRDS(
    file.path(out, "EMTAB5061_primary.rds")
  )
)

common <- Map(
  intersect,
  cohorts[[1]]$membership,
  cohorts[[2]]$membership
)

stopifnot(
  length(common$up) == 65,
  length(common$down) == 95,
  length(common$potassium) == 3,
  length(common$proteasome) == 29
)

write_tsv <- function(x, filename) {
  write.table(
    x, file.path(out, filename),
    sep = "\t", quote = FALSE,
    row.names = FALSE
  )
}

membership <- do.call(
  rbind,
  lapply(names(common), function(s) {
    data.frame(
      component = s,
      gene_symbol = common[[s]]
    )
  })
)

write_tsv(membership, "common_gene_membership.tsv")

make_scores <- function(z, g) {

  stopifnot(
    all(unlist(g) %in% rownames(z)),
    all(lengths(g) > 0)
  )

  list(
    core279_direction_aware =
      colMeans(z[g$up, , drop = FALSE]) -
      colMeans(z[g$down, , drop = FALSE]),

    kchannel5 =
      colMeans(z[g$potassium, , drop = FALSE]),

    proteasome29 =
      colMeans(z[g$proteasome, , drop = FALSE])
  )
}

fit_cohort <- function(x, cohort, g, analysis) {

  m <- x$metadata

  stopifnot(
    identical(
      as.character(m$donor),
      colnames(x$z)
    ),
    nrow(m) == 10,
    sum(m$dis == "ND") == 6,
    sum(m$dis == "T2D") == 4
  )

  m$dis <- factor(m$dis, levels = c("ND", "T2D"))

  scores <- make_scores(x$z, g)

  counts <- c(
    core279_direction_aware =
      length(g$up) + length(g$down),
    kchannel5 = length(g$potassium),
    proteasome29 = length(g$proteasome)
  )

  do.call(rbind, lapply(names(scores), function(s) {

    m$score <- as.numeric(scores[[s]])

    f <- if (cohort == "GSE153855") {
      lm(score ~ dis, data = m)
    } else {
      lm(score ~ dis + sex + age_z, data = m)
    }

    cf <- summary(f)$coefficients
    ci <- confint(f)

    stopifnot(
      "disT2D" %in% rownames(cf),
      nobs(f) == 10,
      df.residual(f) ==
        if (cohort == "GSE153855") 8 else 6
    )

    data.frame(
      cohort = cohort,
      analysis = analysis,
      score = s,
      genes_used = unname(counts[s]),
      n_ND = sum(m$dis == "ND"),
      n_T2D = sum(m$dis == "T2D"),
      estimate_T2D_minus_ND = cf["disT2D", 1],
      se = cf["disT2D", 2],
      df = df.residual(f),
      ci_low = ci["disT2D", 1],
      ci_high = ci["disT2D", 2],
      p_two_sided = cf["disT2D", 4]
    )
  }))
}

original <- do.call(
  rbind,
  lapply(names(cohorts), function(c) {
    fit_cohort(
      cohorts[[c]], c,
      cohorts[[c]]$membership,
      "original_reconstructed"
    )
  })
)

reference <- read.delim(
  file.path(base, "meta/cohort_inputs.tsv")
)

comparison <- merge(
  original, reference,
  by = c("cohort", "score"),
  suffixes = c("_new", "_ref")
)

stopifnot(
  nrow(comparison) == 6,
  !anyDuplicated(comparison[c("cohort", "score")])
)

for (v in c(
  "genes_used", "n_ND", "n_T2D",
  "estimate_T2D_minus_ND",
  "se", "df", "ci_low", "ci_high",
  "p_two_sided"
)) {

  stopifnot(isTRUE(all.equal(
    comparison[[paste0(v, "_new")]],
    comparison[[paste0(v, "_ref")]],
    tolerance = 1e-9
  )))
}

cat("PASS: All six original models reconstructed\n")

write_tsv(
  comparison,
  "original_reconstruction_audit.tsv"
)

harmonized <- do.call(
  rbind,
  lapply(names(cohorts), function(c) {
    fit_cohort(
      cohorts[[c]], c, common,
      "common_gene_posthoc"
    )
  })
)

write_tsv(harmonized, "cohort_estimates.tsv")

# Internal control: unchanged proteasome membership

p1 <- subset(original, score == "proteasome29")
p2 <- subset(harmonized, score == "proteasome29")

stopifnot(isTRUE(all.equal(
  p1$estimate_T2D_minus_ND,
  p2$estimate_T2D_minus_ND,
  tolerance = 1e-9
)))

cat("PASS: Proteasome internal control\n")

# Common-gene meta-analysis

pooled <- do.call(
  rbind,
  lapply(unique(harmonized$score), function(s) {

    d <- subset(harmonized, score == s)

    stopifnot(
      nrow(d) == 2,
      all(d$se > 0)
    )

    re <- rma(
      yi = d$estimate_T2D_minus_ND,
      sei = d$se,
      method = "REML"
    )

    hk <- rma(
      yi = d$estimate_T2D_minus_ND,
      sei = d$se,
      method = "REML",
      test = "knha"
    )

    mhk <- rma(
      yi = d$estimate_T2D_minus_ND,
      sei = d$se,
      method = "REML",
      test = "adhoc"
    )

    data.frame(
      score = s,
      genes_used = d$genes_used[1],
      k = 2,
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
)

pooled$inference_scope <- "conditional_exploratory_assuming_independence"
write_tsv(pooled, "exploratory_pooled_estimates.tsv")

primary <- read.delim(
  file.path(base, "meta/exploratory_pooled_scores.tsv")
)

comp <- merge(
  primary, pooled,
  by = "score",
  suffixes = c("_primary", "_common")
)

comp$effect_change <-
  comp$estimate - comp$RE_estimate

comp$direction_preserved <-
  sign(comp$estimate) == sign(comp$RE_estimate)

comp$inference_scope <- "conditional_exploratory_assuming_independence"
write_tsv(comp, "exploratory_original_vs_common_gene.tsv")

capture.output(
  sessionInfo(),
  file = file.path(out, "sessionInfo.txt")
)

print(harmonized, digits = 5)
print(pooled, digits = 5)

cat("PASS: Common-gene sensitivity completed\n")
