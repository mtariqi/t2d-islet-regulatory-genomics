#!/usr/bin/env Rscript
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/figures/plot_umap_supp.R
# Description:  Supplementary Figures S2 and S3: donor UMAP stability across neighbourhood sizes and seeds.
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University, Toronto, ON, Canada
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================
#
# Run from the repository root, after scripts/umap_beta_donors.R:
#   Rscript scripts/figures/plot_umap_supp.R
#
# Reads the saved embedding coordinates and redraws all 18 UMAPs in the same
# style as the other manuscript figures (Okabe-Ito palette, chemistry by shape),
# so that supplementary and main figures use one consistent visual language.
# The embeddings themselves are not recomputed here.

suppressPackageStartupMessages(library(ggplot2))

coord_file <- "results/qc/GSE221156/donor_UMAP_coordinates.tsv"
out_dir <- "figures/manuscript"
if (!file.exists(coord_file)) stop("Missing: ", coord_file, call. = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

d <- read.delim(coord_file, check.names = FALSE)
need <- c("subset", "n_neighbors", "seed", "donor_id", "disease_status", "chemistry", "UMAP1", "UMAP2")
miss <- setdiff(need, names(d))
if (length(miss)) stop("Missing columns: ", paste(miss, collapse = ", "), call. = FALSE)

d$disease_status <- factor(d$disease_status, levels = c("ND", "PD", "T2D"))
d$chemistry <- factor(d$chemistry, levels = c("V2", "V3"))
d$neighbours <- factor(sprintf("%d neighbours", d$n_neighbors),
                       levels = sprintf("%d neighbours", sort(unique(d$n_neighbors))))
d$seed_f <- factor(sprintf("seed %d", d$seed),
                   levels = sprintf("seed %d", sort(unique(d$seed))))

pal <- c(ND = "#0072B2", PD = "#009E73", T2D = "#D55E00")   # matches Figures 4B, 5D, S1
shapes <- c(V2 = 17, V3 = 16)

make_panel <- function(sub, subtitle) {
  x <- d[d$subset == sub, ]
  if (!nrow(x)) stop("No rows for subset ", sub, call. = FALSE)
  cat(sub, ":", nrow(x), "points,", length(unique(x$donor_id)), "donors,",
      nrow(unique(x[, c("n_neighbors", "seed")])), "embeddings\n")
  ggplot(x, aes(UMAP1, UMAP2, colour = disease_status, shape = chemistry)) +
    geom_point(size = 1.5, alpha = 0.9) +
    facet_grid(neighbours ~ seed_f, scales = "free") +
    scale_colour_manual(values = pal, name = "Disease") +
    (if (length(unique(x$chemistry)) > 1) scale_shape_manual(values = shapes, name = "Chemistry")
     else scale_shape_manual(values = shapes, guide = "none")) +
    labs(x = "UMAP 1", y = "UMAP 2", subtitle = subtitle) +
    theme_classic(base_size = 8) +
    theme(strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          axis.line = element_line(linewidth = 0.3),
          axis.text = element_text(size = 6),
          panel.spacing = unit(3, "mm"),
          plot.subtitle = element_text(size = 8),
          legend.position = "right",
          legend.key.size = unit(3, "mm"))
}

save_fig <- function(p, name, w = 180, h = 150) {
  f <- file.path(out_dir, name)
  ggsave(paste0(f, ".pdf"), p, width = w, height = h, units = "mm")
  ggsave(paste0(f, ".png"), p, width = w, height = h, units = "mm", dpi = 300)
  ggsave(paste0(f, ".tiff"), p, width = w, height = h, units = "mm", dpi = 300,
         device = "tiff", compression = "lzw")
  message("Wrote ", f, ".{pdf,png,tiff}")
}

save_fig(make_panel("all_donors", "All 48 donors"), "FigureS2_donor_UMAP_all")
save_fig(make_panel("V3_only", "V3-chemistry donors only"), "FigureS3_donor_UMAP_V3")

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_umap_supp.txt"))
