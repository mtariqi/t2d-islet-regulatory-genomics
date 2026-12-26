# Explicit V26 publication supplement target. The original rule all is unchanged.
import json
from pathlib import Path

PUB_SPEC_PATH = "workflow/publication_v26_spec.json"
PUB_RUNNER = "workflow/scripts/run_publication_v26.py"
PUB_SPEC = json.loads(Path(PUB_SPEC_PATH).read_text())
PUB_FROZEN = "reports/reproducibility/v26_publication_frozen_gate.json"
PUB_FINAL = "reports/reproducibility/v26_final_publication_computational_gate.json"

def publication_frozen_files(wildcards):
    paths = list(PUB_SPEC["frozen_manifests"])
    for m in PUB_SPEC["frozen_manifests"]:
        for line in Path(m).read_text().splitlines():
            if line.strip():
                paths.append(line.split(maxsplit=1)[1].strip())
    paths.append(PUB_SPEC["bandesh_source"])
    return list(dict.fromkeys(paths))

def publication_branch_files(wildcards):
    branch = PUB_SPEC["branches"][wildcards.branch]
    extras = [p for p in branch["extra_outputs"] if Path(p).is_file()]
    return list(dict.fromkeys(branch["inputs"] + branch["reference_outputs"] + extras))

rule publication_v26_frozen_gate:
    input:
        runner=PUB_RUNNER,
        spec=PUB_SPEC_PATH,
        frozen_files=publication_frozen_files
    output:
        PUB_FROZEN
    log:
        "logs/snakemake/publication_v26_frozen.log"
    threads: 1
    resources:
        mem_mb=1000
    shell:
        "python {input.runner:q} frozen --out {output:q} > {log:q} 2>&1"

rule regenerate_publication_v26_branch:
    input:
        runner=PUB_RUNNER,
        spec=PUB_SPEC_PATH,
        gate=PUB_FROZEN,
        sources=publication_branch_files
    output:
        directory("results/publication_v26_regenerated/{branch}")
    wildcard_constraints:
        branch="literature|center|sex"
    log:
        "logs/snakemake/publication_v26_{branch}.log"
    threads: 1
    resources:
        mem_mb=lambda wc: PUB_SPEC["branches"][wc.branch]["memory_mb"]
    shell:
        "python {input.runner:q} run --branch {wildcards.branch:q} --out {output:q} > {log:q} 2>&1"

rule publication_v26_final_gate:
    input:
        runner=PUB_RUNNER,
        spec=PUB_SPEC_PATH,
        gate=PUB_FROZEN,
        branches=expand("results/publication_v26_regenerated/{branch}", branch=list(PUB_SPEC["branches"]))
    output:
        PUB_FINAL
    log:
        "logs/snakemake/publication_v26_final.log"
    threads: 1
    resources:
        mem_mb=1000
    shell:
        "python {input.runner:q} final --out {output:q} > {log:q} 2>&1"

rule publication_v26:
    input:
        PUB_FINAL
