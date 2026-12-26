# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       workflow/scripts/check_science.py
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

import csv,json,sys
from pathlib import Path

def rows(path):
    with open(path) as f: return list(csv.DictReader(f, delimiter="\t"))
summary=json.loads(Path("metadata/GSE221156_beta_pseudobulk_summary.json").read_text())
de=next(r for r in rows("results/expression/GSE221156/method_comparison_summary.tsv") if r["analysis"]=="primary")
core=rows("results/expression/GSE221156/robustness/core_supported_genes.tsv")
lodo=rows("results/influence/GSE221156/core285_lodo_assessment.tsv")
actual={k:summary[k] for k in ("n_cells","n_donors","n_genes","total_counts","count_conservation_pass")}
actual.update(joint_DE=int(de["overlap_FDR05"]),core=len(core),strict=sum(r["strict_LODO_supported"]=="TRUE" for r in lodo),all_refits=sum(r["all_refits_significant"]=="TRUE" for r in lodo))
expected=dict(n_cells=99029,n_donors=48,n_genes=26936,total_counts=2081765364,count_conservation_pass=True,joint_DE=913,core=285,strict=279,all_refits=270)
report={"actual":actual,"expected":expected,"pass":actual==expected}
print(json.dumps(report,indent=2))
if not report["pass"]: sys.exit("Benchmark mismatch; investigate rather than forcing agreement")
Path(sys.argv[1]).write_text(json.dumps(report,indent=2)+"\n")
