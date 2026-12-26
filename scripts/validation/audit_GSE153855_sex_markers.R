#!/usr/bin/env Rscript
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/validation/audit_GSE153855_sex_markers.R
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

# V26 exploratory donor expression-marker audit; no sex labels or model fits.
# Run at the repository root; one optional output directory argument.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) <= 1)
out_dir <- if (length(args)) args[[1]] else "reports/reproducibility/GSE153855_sex_audit"
A <- "data/raw/validation/GSE153855/GSE153855_Cell_annotation.txt.gz"
M <- "data/raw/validation/GSE153855/GSE153855_Expression_counts_HQ_allsamples.txt.gz"
stopifnot(file.exists(A), file.exists(M))
strip <- function(f) pipe(paste("gzip -dc", shQuote(f), "| tr -d '\\r'"))
read_text <- function(p, ...) {
  con <- strip(p)
  open(con, open="rt")
  on.exit(close(con))
  read.delim(con, ...)
}
ann <- read_text(A, stringsAsFactors=FALSE, strip.white=TRUE, check.names=FALSE)
raw <- read_text(M, header=FALSE, quote="", check.names=FALSE)
stopifnot("Donor" %in% names(ann), ncol(raw)-1 == nrow(ann),
          !anyNA(ann$Donor), all(nzchar(ann$Donor)))
genes <- as.character(raw[[1]])
counts <- as.matrix(raw[,-1])
stopifnot(is.numeric(counts), all(is.finite(counts)), all(counts>=0))
markers <- c("XIST","RPS4Y1","DDX3Y","KDM5D","UTY","EIF1AY","USP9Y")
present <- intersect(markers, genes)
stopifnot(identical(present, markers), !anyDuplicated(genes[genes %in% present]))
marker_counts <- counts[match(present,genes),,drop=FALSE]
rownames(marker_counts) <- present
library_sizes <- colSums(counts)
donors <- sort(unique(ann$Donor))
stopifnot(length(donors)==11, nrow(ann)==3383)
out <- do.call(rbind,lapply(donors,function(id) {
  i <- which(ann$Donor==id)
  total <- sum(library_sizes[i])
  stopifnot(total>0)
  cpm <- rowSums(marker_counts[,i,drop=FALSE])/total*1e6
  detection <- rowMeans(marker_counts[,i,drop=FALSE]>0)
  data.frame(donor=id,n_cells=length(i),marker=present,
             donor_pseudobulk_CPM=cpm,detection_fraction=detection)
}))
stopifnot(nrow(out)==77, all(is.finite(out$donor_pseudobulk_CPM)),
          all(out$detection_fraction>=0 & out$detection_fraction<=1))
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
write.table(out,file.path(out_dir,"sex_marker_evidence.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)
print(out,digits=4,row.names=FALSE)
cat("PASS: All-cell donor marker evidence regenerated; no labels assigned.\n")
