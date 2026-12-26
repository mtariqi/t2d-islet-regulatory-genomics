# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       workflow/scripts/check_source_archive.py
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

import hashlib,sys,tarfile
from pathlib import Path
archive,manifest,output,*files=map(Path,sys.argv[1:])
def digest(f):
 h=hashlib.sha256()
 for b in iter(lambda:f.read(1048576),b''): h.update(b)
 return h.hexdigest()
with archive.open('rb') as f: actual=digest(f)
assert actual==manifest.read_text().split()[0]
with tarfile.open(archive) as t:
 for p in files:
  members=[m for m in t.getmembers() if m.isfile() and Path(m.name).name==p.name]
  assert len(members)==1
  with t.extractfile(members[0]) as a,p.open('rb') as b: assert digest(a)==digest(b),p
output.write_text(actual+'\n')
