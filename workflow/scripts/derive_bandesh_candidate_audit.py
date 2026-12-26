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
