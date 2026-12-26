#!/usr/bin/env python3
"""Verify frozen V26 checkpoints and regenerate the final additions in isolation."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import numpy as np
import pandas as pd

ROOT=Path.cwd().resolve()
SPEC_PATH=ROOT/"workflow/publication_v26_spec.json"
SPEC=json.loads(SPEC_PATH.read_text())
RTOL=1e-6
ATOL=1e-8
REGEN_ROOT=ROOT/"results/publication_v26_regenerated"

def sha(p):
    with p.open("rb") as f:
        h=hashlib.sha256()
        for block in iter(lambda:f.read(1024*1024),b""): h.update(block)
    return h.hexdigest()

def safe_relative(s):
    p=Path(s)
    if p.is_absolute() or ".." in p.parts: raise ValueError(f"Unsafe path {s}")
    return p

def atomic_json(p,data):
    p.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile("w",dir=p.parent,delete=False) as f:
        json.dump(data,f,indent=2,allow_nan=False);f.write("\n");tmp=Path(f.name)
    tmp.replace(p)

def frozen_check():
    checks={}
    manifests={}
    for manifest in SPEC["frozen_manifests"]:
        m=ROOT/safe_relative(manifest)
        entries=0
        for line in m.read_text().splitlines():
            if not line.strip(): continue
            expected,relative=line.split(maxsplit=1)
            relative=relative.strip()
            path=ROOT/safe_relative(relative)
            if relative in checks and checks[relative]!=expected:
                raise ValueError(f"Conflicting current checkpoint for {relative}")
            if relative not in checks:
                got=sha(path)
                if got!=expected: raise ValueError(f"Frozen checkpoint mismatch: {relative}")
                checks[relative]=got
            entries+=1
        manifests[manifest]={"entries":entries,"sha256":sha(m)}
        print(f"PASS: {manifest} ({entries} entries)")
    # Mapping audit anchors the exact source TSV and frozen signature bytes.
    audit=json.loads((ROOT/"results/literature/gene_overlap/bandesh_mapping_audit.json").read_text())
    for rel,expected in audit["inputs_sha256"].items():
        if sha(ROOT/safe_relative(rel))!=expected: raise ValueError(f"Bandesh input mismatch: {rel}")
    policy={}
    for line in (ROOT/"config/validation_independence.txt").read_text().splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            k,v=line.split("=",1);policy[k.strip()]=v.strip()
    if any(policy.get(k)!=v for k,v in {"INDEPENDENCE_CONFIRMED":"FALSE","PRIMARY_POOLING_ALLOWED":"FALSE","EXPLORATORY_POOLING_ALLOWED":"TRUE"}.items()):
        raise ValueError("Independence/pooling policy differs from corrected V26")
    return {"pass_frozen_integrity":True,"manifest_count":len(manifests),"unique_files_verified":len(checks),
            "manifests":manifests,"primary_pooling_allowed":False,"independence_confirmed":False,
            "independent_replication_established":False,"publication_readiness_certified":False}

def compare_json(a,b,path=""):
    if isinstance(a,bool) or isinstance(b,bool):
        if type(a)!=type(b) or a!=b: raise ValueError(f"JSON mismatch {path}")
    elif isinstance(a,(int,float)) and isinstance(b,(int,float)):
        if isinstance(a,int) and isinstance(b,int):
            if a!=b: raise ValueError(f"JSON count mismatch {path}")
        elif not math.isclose(a,b,rel_tol=RTOL,abs_tol=ATOL):
            raise ValueError(f"JSON numerical mismatch {path}")
    elif isinstance(a,dict) and isinstance(b,dict):
        if a.keys()!=b.keys(): raise ValueError(f"JSON keys mismatch {path}")
        for k in a: compare_json(a[k],b[k],path+"/"+k)
    elif isinstance(a,list) and isinstance(b,list):
        if len(a)!=len(b): raise ValueError(f"JSON list length mismatch {path}")
        for i,(x,y) in enumerate(zip(a,b)): compare_json(x,y,path+f"/{i}")
    elif a!=b or type(a)!=type(b):
        raise ValueError(f"JSON mismatch {path}")

def compare_tsv(a,b):
    old=pd.read_csv(a,sep="\t",dtype=str,keep_default_na=False)
    new=pd.read_csv(b,sep="\t",dtype=str,keep_default_na=False)
    if list(old.columns)!=list(new.columns) or old.shape!=new.shape:
        raise ValueError(f"TSV dimensions/schema mismatch: {a}")
    for col in old:
        x,y=old[col],new[col]
        if x.equals(y): continue
        # Preserve exactly the same missing-value pattern, even when notation differs.
        mx=x.isin(["","NA","NaN"]);my=y.isin(["","NA","NaN"])
        if not mx.equals(my): raise ValueError(f"Missing pattern differs: {a}:{col}")
        xv=pd.to_numeric(x[~mx],errors="coerce");yv=pd.to_numeric(y[~my],errors="coerce")
        if xv.isna().any() or yv.isna().any(): raise ValueError(f"Non-numeric value differs: {a}:{col}")
        u,v=xv.to_numpy(),yv.to_numpy()
        # Integer counts/flags and IDs must not drift.
        if np.isfinite(u).all() and np.isfinite(v).all() and (u==np.floor(u)).all() and (v==np.floor(v)).all():
            if not np.array_equal(u,v): raise ValueError(f"Integer values differ: {a}:{col}")
        elif not np.allclose(u,v,rtol=RTOL,atol=ATOL,equal_nan=False):
            raise ValueError(f"Numeric values differ: {a}:{col}")
        label=col.lower()
        probability=("fdr" in label or "padj" in label or "pvalue" in label or "p_value" in label or label in {"p_two_sided","p_two_sided_unadjusted","p"}) and ((u>=0)&(u<=1)&(v>=0)&(v<=1)).all()
        if probability and not np.allclose(u,v,rtol=RTOL,atol=0.0):
            raise ValueError(f"Probability values differ beyond relative tolerance: {a}:{col}")
        if ("fdr" in label or "padj" in label or label=="p_two_sided") and not np.array_equal(u<.05,v<.05):
            raise ValueError(f"FDR classification differs: {a}:{col}")
        if ("log2fc" in label or "logfc" in label or "estimate_t2d_minus_nd" in label) and not np.array_equal(np.sign(u),np.sign(v)):
            raise ValueError(f"Effect sign differs: {a}:{col}")
    return {"rows":len(old),"columns":len(old.columns)}

def compare_file(a,b):
    h1,h2=sha(a),sha(b)
    rec={"reference_sha256":h1,"regenerated_sha256":h2,"byte_identical":h1==h2}
    if "sessioninfo" in a.name.lower():
        rec["comparison"]="environment_recorded_not_required_identical"
        return rec
    if a.suffix==".tsv":
        rec.update(compare_tsv(a,b));rec["comparison"]="table_pass"
    elif a.suffix==".json":
        compare_json(json.loads(a.read_text()),json.loads(b.read_text()))
        rec["comparison"]="json_pass"
    elif h1!=h2: raise ValueError(f"File differs: {a}")
    else: rec["comparison"]="byte_pass"
    return rec

def run_branch(branch,out):
    spec=SPEC["branches"][branch]
    out=out.resolve()
    if out!=REGEN_ROOT/branch: raise ValueError("Refusing to write outside designated regeneration directory")
    if out.exists(): raise FileExistsError(f"Refusing to overwrite {out}; Snakemake manages reruns")
    REGEN_ROOT.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f"v26_{branch}_",dir=REGEN_ROOT) as temp:
        stage=Path(temp)/"stage"; stage.mkdir()
        publish=Path(temp)/"publish"; publish.mkdir()
        input_hashes={}
        for rel in spec["inputs"]:
            p=safe_relative(rel); original=ROOT/p
            if not original.is_file(): raise FileNotFoundError(original)
            target=stage/p;target.parent.mkdir(parents=True,exist_ok=True)
            target.symlink_to(original)
            input_hashes[rel]=sha(original)
        for executable,script in spec["commands"]:
            exe=sys.executable if executable=="python" else executable
            print(f"RUN {executable} {script}",flush=True)
            subprocess.run([exe,script],cwd=stage,check=True)
        for rel,expected in input_hashes.items():
            if sha(ROOT/rel)!=expected: raise ValueError(f"Input changed during regeneration: {rel}")
        checked={}
        for rel in spec["reference_outputs"]+spec["extra_outputs"]:
            p=safe_relative(rel); generated=stage/p
            if not generated.is_file() or generated.is_symlink(): raise ValueError(f"Missing generated file: {rel}")
            original=ROOT/p
            if rel in spec["reference_outputs"] or original.exists():
                checked[rel]=compare_file(original,generated)
                if rel in spec["extra_outputs"]:checked[rel]["reference_not_checkpoint_anchored"]=True
            else:
                checked[rel]={"comparison":"generated_extra_no_reference","regenerated_sha256":sha(generated)}
            target=publish/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(generated,target)
            print(f"PASS: {rel} ({checked[rel]['comparison']})",flush=True)
        atomic_json(publish/"branch_validation.json",{"branch":branch,"passed":True,"rtol":RTOL,"atol":ATOL,
            "file_results":checked,"input_sha256":input_hashes,"original_outputs_overwritten":False})
        publish.rename(out)
    print(f"PASS: isolated {branch} regeneration")

def final_gate(out):
    frozen=frozen_check()
    branches={}
    for name,spec in SPEC["branches"].items():
        root=REGEN_ROOT/name
        report=json.loads((root/"branch_validation.json").read_text())
        if not report["passed"] or report["branch"]!=name: raise ValueError(f"Branch gate failed: {name}")
        if set(report["input_sha256"])!=set(spec["inputs"]): raise ValueError(f"Incomplete input provenance: {name}")
        for r,h in report["input_sha256"].items():
            if sha(ROOT/r)!=h: raise ValueError(f"Input changed since regeneration: {r}")
        expected=set(spec["reference_outputs"]+spec["extra_outputs"])
        if set(report["file_results"])!=expected: raise ValueError(f"Incomplete branch: {name}")
        for r,rec in report["file_results"].items():
            if sha(root/r)!=rec["regenerated_sha256"]: raise ValueError(f"Regenerated file changed: {r}")
            if "reference_sha256" in rec and sha(ROOT/r)!=rec["reference_sha256"]: raise ValueError(f"Original changed after comparison: {r}")
        branches[name]={"pass":True,"outputs_checked":len(expected),"report_sha256":sha(root/"branch_validation.json")}
    atomic_json(out,{"pass_v26_final_publication_computational_gate":True,"frozen":frozen,"regeneration":branches,
                     "original_outputs_overwritten":False,"formal_statistical_equivalence_established":False,
                     "independent_replication_established":False,"publication_readiness_certified":False})
    print("PASS: V26 frozen checkpoints and isolated final additions")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["frozen","run","final"])
    p.add_argument("--branch",choices=list(SPEC["branches"]))
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    if a.mode=="frozen": atomic_json(a.out,frozen_check())
    elif a.mode=="run":
        if not a.branch: p.error("--branch required for run")
        run_branch(a.branch,a.out)
    else: final_gate(a.out)

if __name__=="__main__":main()
