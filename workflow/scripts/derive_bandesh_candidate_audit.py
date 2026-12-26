# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       workflow/scripts/derive_bandesh_candidate_audit.py
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

"""Regenerate the earlier descriptive, post hoc residual-core audit."""
from pathlib import Path
import pandas as pd
p=Path("results/literature/gene_overlap")
a=pd.read_csv(p/"Core285_vs_Bandesh.tsv",sep="\t")
b=pd.read_csv(p/"Core279_vs_Bandesh.tsv",sep="\t")
n=a.loc[a.mapping_status.eq("comparable") & a.FDR.ge(.05)].copy()
assert len(n)==25 and n.same_direction.eq(True).all()
n["absolute_FC_difference"] = (n.primary_DESeq2_log2FC - n.logFC).abs()
n = n.sort_values(["FDR", "absolute_FC_difference"], kind="stable")
n.to_csv(p/"Core285_comparable_nonsignificant.tsv",sep="\t",index=False)
r=a.loc[a.mapping_status.ne("comparable") | a.FDR.ge(.05)].copy()
r["strict_LODO_supported"]=r.gene_id.isin(b.gene_id)
assert len(r)==30 and r.strict_LODO_supported.sum()==27
r.to_csv(p/"Core285_remaining_candidate_audit.tsv",sep="\t",index=False)

absent = a.loc[a.mapping_status.eq("absent_from_source")].copy()
assert len(absent) == 5
absent.to_csv(p/"Core285_absent_genes.tsv",sep="\t",index=False)
