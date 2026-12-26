#!/usr/bin/env Rscript
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/robustness/check_center_design.R
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================


options(stringsAsFactors = FALSE)

OUT <- "results/robustness/GSE221156/center_feasibility"

read_tsv <- function(path) {
    read.delim(
        path,
        check.names = FALSE,
        na.strings = c("", "NA", "NaN")
    )
}

samples <- read_tsv(
    "metadata/GSE221156_beta_pseudobulk_samples.tsv"
)

primary <- read_tsv(
    "results/expression/GSE221156/primary_samples.tsv"
)

meta <- read_tsv(
    file.path(OUT, "donor_metadata.tsv")
)

stopifnot(
    nrow(samples) == 48L,
    nrow(meta) == 48L,
    !anyDuplicated(samples$donor_id),
    !anyDuplicated(meta$donor_id),
    !anyNA(meta$donor_id)
)

# --------------------------------------------------
# 1. Identify the correct donor identifier
# --------------------------------------------------

keys <- c("donor_id", "cellxgene_donor_id")

mapping <- data.frame(
    key = keys,
    matched = sapply(keys, function(k) {
        sum(samples[[k]] %in% meta$donor_id)
    }),
    unique = sapply(keys, function(k) {
        !anyDuplicated(samples[[k]]) &&
        !anyNA(samples[[k]])
    })
)

print(mapping)

valid_keys <- mapping$key[
    mapping$matched == 48L & mapping$unique
]

stopifnot(length(valid_keys) >= 1L)

if (length(valid_keys) > 1L) {
    stopifnot(
        identical(
            as.character(samples[[valid_keys[1]]]),
            as.character(samples[[valid_keys[2]]])
        )
    )
}

key <- valid_keys[1]

idx <- match(samples[[key]], meta$donor_id)

stopifnot(
    !anyNA(idx),
    !anyDuplicated(idx),
    all(samples$n_beta_cells == meta$n_beta_cells[idx])
)

samples$Center <- meta$Center[idx]

samples$self_reported_ethnicity <-
    meta$self_reported_ethnicity[idx]

samples$h5ad_disease <- meta$disease[idx]

samples$h5ad_sex <- meta$sex[idx]

cat("\nPASS: Exact donor reconciliation using", key, "\n")

# --------------------------------------------------
# 2. Verify disease and sex annotations
# --------------------------------------------------

cat("\n=== DISEASE ANNOTATION CROSS-TAB ===\n")

print(table(
    samples$disease_status,
    samples$h5ad_disease,
    useNA = "ifany"
))

cat("\n=== SEX ANNOTATION CROSS-TAB ===\n")

print(table(
    samples$sex,
    samples$h5ad_sex,
    useNA = "ifany"
))

stopifnot(
    all(
        tolower(trimws(samples$sex)) ==
        tolower(trimws(samples$h5ad_sex))
    )
)

# --------------------------------------------------
# 3. Recover exact primary analysis donors
# --------------------------------------------------

stopifnot(
    "donor_id" %in% names(primary),
    nrow(primary) == 34L,
    !anyDuplicated(primary$donor_id)
)

pidx <- match(primary$donor_id, samples$donor_id)

stopifnot(!anyNA(pidx))

d <- samples[pidx, , drop = FALSE]

stopifnot(
    nrow(d) == 34L,
    sum(d$h5ad_disease == "normal") == 17L,
    sum(d$h5ad_disease ==
        "type 2 diabetes mellitus") == 17L
)

d$disease_status <- factor(
    ifelse(
        d$h5ad_disease == "normal",
        "ND",
        "T2D"
    ),
    levels = c("ND", "T2D")
)

d$chemistry <- factor(d$chemistry)
d$sex <- factor(d$sex)
d$Center <- factor(d$Center)

d$self_reported_ethnicity <-
    factor(d$self_reported_ethnicity)

d$age <- as.numeric(d$age)
d$BMI <- as.numeric(d$BMI)

stopifnot(
    all(is.finite(d$age)),
    all(is.finite(d$BMI)),
    !anyNA(d$chemistry),
    !anyNA(d$sex),
    sd(d$age) > 0,
    sd(d$BMI) > 0
)

# Standardize on the full primary cohort
# for consistent design diagnostics.

d$age_z <- as.numeric(scale(d$age))
d$BMI_z <- as.numeric(scale(d$BMI))

cat("\nPASS: Exact 34 primary donors recovered\n")

# --------------------------------------------------
# 4. Construct complete-case subsets
# --------------------------------------------------

cc <- droplevels(
    d[!is.na(d$Center), , drop = FALSE]
)

stopifnot(
    nrow(cc) == 26L,
    sum(cc$disease_status == "ND") == 14L,
    sum(cc$disease_status == "T2D") == 12L
)

center_tab <- table(
    cc$Center,
    cc$disease_status
)

mixed_centers <- rownames(center_tab)[
    rowSums(center_tab > 0) == 2L
]

mixed <- droplevels(
    cc[cc$Center %in% mixed_centers, , drop = FALSE]
)

eth <- droplevels(
    d[!is.na(d$self_reported_ethnicity), , drop = FALSE]
)

stopifnot(
    nrow(mixed) == 21L,
    nrow(eth) == 17L
)

cat("\n=== CENTER BY DISEASE ===\n")
print(center_tab)

cat("\n=== CENTER BY CHEMISTRY ===\n")
print(table(cc$Center, cc$chemistry))

cat("\n=== CENTER BY DISEASE BY CHEMISTRY ===\n")
print(xtabs(
    ~ Center + disease_status + chemistry,
    data = cc
))

cat("\n=== CENTER AVAILABILITY BY CHEMISTRY ===\n")
print(table(
    is.na(d$Center),
    d$chemistry
))

# --------------------------------------------------
# 5. Define candidate statistical designs
# --------------------------------------------------

f0 <- ~ chemistry + sex + age_z + disease_status

f1 <- ~ chemistry + sex + age_z +
    BMI_z + disease_status

f2 <- ~ chemistry + sex + age_z +
    Center + disease_status

f3 <- ~ chemistry + sex + age_z +
    BMI_z + Center + disease_status

feth <- ~ chemistry + sex + age_z +
    self_reported_ethnicity + disease_status

designs <- list(
    M0 = list(data = d, formula = f0),
    M1 = list(data = d, formula = f1),
    M0_CC = list(data = cc, formula = f0),
    M1_CC = list(data = cc, formula = f1),
    M2_CENTER = list(data = cc, formula = f2),
    M3_CENTER_BMI = list(data = cc, formula = f3),
    M4_MIXED_CENTER = list(data = mixed, formula = f2),
    M5_ETHNICITY = list(data = eth, formula = feth)
)

# --------------------------------------------------
# 6. Audit rank and disease estimability
# --------------------------------------------------

audit_design <- function(name, data, formula) {

    data <- droplevels(data)

    mf <- model.frame(
        formula,
        data = data,
        na.action = na.fail
    )

    X <- model.matrix(formula, data = mf)

    stopifnot(nrow(X) == nrow(data))

    q <- qr(X, tol = 1e-7)

    full_rank <- q$rank == ncol(X)

    disease_col <- which(
        colnames(X) == "disease_statusT2D"
    )

    stopifnot(length(disease_col) == 1L)

    X0 <- X[, -disease_col, drop = FALSE]

    disease_estimable <-
        q$rank > qr(X0, tol = 1e-7)$rank

    aliased <- if (!full_rank) {
        paste(
            colnames(X)[
                q$pivot[
                    seq.int(q$rank + 1L, ncol(X))
                ]
            ],
            collapse = ";"
        )
    } else {
        ""
    }

    condition_number <- if (full_rank) {
        kappa(X, exact = TRUE)
    } else {
        Inf
    }

    # Residual disease variation after adjustment
    # for all other model terms.

    disease_residual <- qr.resid(
        qr(X0),
        X[, disease_col]
    )

    disease_information <- sum(
        disease_residual^2
    )

    data.frame(
        model = name,
        formula = paste(deparse(formula), collapse = ""),
        n_donors = nrow(data),
        n_ND = sum(data$disease_status == "ND"),
        n_T2D = sum(data$disease_status == "T2D"),
        parameters = ncol(X),
        rank = q$rank,
        residual_df = nrow(X) - q$rank,
        full_rank = full_rank,
        disease_estimable = disease_estimable,
        condition_number = condition_number,
        disease_information = disease_information,
        aliased_columns = aliased,
        algebraically_feasible =
            full_rank &&
            disease_estimable &&
            nrow(X) > q$rank
    )
}

audit <- do.call(
    rbind,
    lapply(names(designs), function(name) {

        x <- designs[[name]]

        audit_design(
            name,
            x$data,
            x$formula
        )
    })
)

cat("\n=== DESIGN FEASIBILITY RESULTS ===\n")

print(
    audit[, setdiff(names(audit), "formula")],
    row.names = FALSE
)

# --------------------------------------------------
# 7. Save audit results
# --------------------------------------------------

write.table(
    mapping,
    file.path(OUT, "donor_identifier_mapping.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

write.table(
    audit,
    file.path(OUT, "center_design_feasibility.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

write.table(
    d,
    file.path(OUT, "primary_joined_metadata.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

write.table(
    as.data.frame(center_tab),
    file.path(OUT, "primary_center_disease.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

capture.output(
    sessionInfo(),
    file = file.path(OUT, "design_sessionInfo.txt")
)

cat("\nPASS: Design feasibility audit completed\n")
cat("No differential expression models fitted.\n")
