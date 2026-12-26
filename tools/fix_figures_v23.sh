#!/usr/bin/env bash
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics
# Script:       tools/fix_figures_v23.sh
# Description:  Relabel Figure 5 panels (A,B,C,D), add panel C to the STRING
#               network, and change the Figure 6 axis to "score units".
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University, Toronto, ON, Canada
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# ==============================================================================
#
# Run from the repository root:  bash tools/fix_figures_v23.sh
set -e

# --- 1. Figure 5: heatmap B -> C, module score C -> D -------------------------
sed -i 's/labs(x = NULL, y = NULL, tag = "B", caption = "\* FDR < 0.05 in that method and model")/labs(x = NULL, y = NULL, tag = "C", caption = "* FDR < 0.05 in that method and model")/' \
  scripts/figures/make_manuscript_figures.R
sed -i 's/y = "Module score\\n(mean z-scored log2 CPM, 29 genes)", tag = "C"/y = "Module score\\n(mean z-scored log2 CPM, 29 genes)", tag = "D"/' \
  scripts/figures/make_manuscript_figures.R

# --- 2. Figure 6: "z units" -> "score units" ---------------------------------
sed -i 's/Score difference, T2D minus ND (z units, 95% CI)/Score difference, T2D minus ND (score units, 95% CI)/' \
  scripts/figures/make_figure6_replication.R

# --- 3. Regenerate ------------------------------------------------------------
Rscript scripts/figures/make_manuscript_figures.R 2>&1 | tail -3
Rscript scripts/figures/make_figure6_replication.R 2>&1 | tail -2

echo
echo "Check the new tags:"
grep -n 'tag = "[A-D]"' scripts/figures/make_manuscript_figures.R
grep -n "score units" scripts/figures/make_figure6_replication.R

# --- 4. Copy the four changed figures to Downloads for upload -----------------
cp figures/manuscript/Figure5B_proteasome_per_gene_heatmap.png \
   figures/manuscript/Figure5C_proteasome_module_score_by_donor.png \
   figures/manuscript/Figure6_replication_forest.png ~/Downloads/
echo
echo "Copied to ~/Downloads: Figure5B (now C), Figure5C (now D), Figure6."
echo "Figure 4C still needs a C label added by hand (STRING export has none)."
