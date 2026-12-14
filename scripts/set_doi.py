#!/usr/bin/env python3
"""Replace the Zenodo DOI placeholder everywhere.  python scripts/set_doi.py 10.5281/zenodo.1234567 [github_user]"""
import os, re, sys
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
if len(sys.argv) < 2 or not re.fullmatch(r"10\.\d{4,9}/\S+", sys.argv[1]):
    sys.exit("usage: set_doi.py 10.5281/zenodo.NNNNNNN [github_user]")
doi = sys.argv[1]; user = sys.argv[2] if len(sys.argv) > 2 else None
FILES = ["README.md", "README_ar.md", "CITATION.cff", "paper/main.tex"]
for f in FILES:
    p = os.path.join(ROOT, f); s = open(p, encoding="utf-8").read()
    s = s.replace("10.5281/zenodo.XXXXXXX", doi).replace("10.5281%2Fzenodo.XXXXXXX", doi.replace("/", "%2F"))
    if user:
        s = s.replace("github.com/USER/", "github.com/%s/" % user)
    open(p, "w", encoding="utf-8").write(s); print("updated", f)
