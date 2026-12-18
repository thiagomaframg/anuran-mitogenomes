#!/usr/bin/env python3
"""Confere OZ555990.1 (depositado como Ranoidea cyclorhynchus) contra mitogenomas de Trachinotus (peixe).

Uso: python -I check_ranoidea.py. Baixa para identity_check/ e compara COX1, CYTB e rrnS (MAFFT).
"""
import json
import subprocess
import tempfile
import time
import urllib.parse
import urllib.request
from pathlib import Path
from Bio import SeqIO

HERE = Path(__file__).resolve().parent
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def get(page, **params):
    time.sleep(1)
    url = BASE + page + "?" + urllib.parse.urlencode({**params, "tool": "mitogenome-tree-search"})
    with urllib.request.urlopen(url, timeout=200) as r:
        return r.read()


ids = json.loads(get("esearch.fcgi", db="nuccore", retmax=6, retmode="json",
                     term="Trachinotus[Organism] AND mitochondrion[filter] AND complete genome[Title]"
                     ))["esearchresult"]["idlist"]
gb = HERE / "identity_check" / "trachinotus.gb"
gb.write_bytes(get("efetch.fcgi", db="nuccore", id=",".join(ids), rettype="gbwithparts", retmode="text"))

ALIAS = {"CO1": "COX1", "COI": "COX1", "COB": "CYTB", "CYT B": "CYTB", "RNR1": "rrnS"}


def genes(rec):
    out = {}
    for f in rec.features:
        if f.type in ("CDS", "rRNA"):
            n = f.qualifiers.get("gene", f.qualifiers.get("product", ["?"]))[0]
            n = ALIAS.get(n.upper(), n)
            if "12S" in n or "12s" in n or "small subunit" in n:
                n = "rrnS"
            if n.upper() in ("COX1", "CYTB") or n == "rrnS":
                out[n if n == "rrnS" else n.upper()] = str(f.extract(rec.seq)).upper()
    return out


def identity(a, b):
    with tempfile.NamedTemporaryFile("w", suffix=".fasta") as t:
        t.write(f">a\n{a}\n>b\n{b}\n")
        t.flush()
        res = subprocess.run(["/usr/bin/mafft", "--auto", "--quiet", t.name], capture_output=True, text=True,
                             check=True).stdout
    x, y = ["".join(s.split("\n")[1:]).upper() for s in res.split(">")[1:]]
    pairs = [(i, j) for i, j in zip(x, y) if i in "ACGT" and j in "ACGT"]
    return 100 * sum(i == j for i, j in pairs) / len(pairs)


cand = {r.id: r for r in SeqIO.parse(HERE / "download" / "candidates.gb", "genbank")}
query = genes(cand["OZ555990.1"])
others = {"Nyctimystes kubori (Pelodryadidae)": genes(cand["JX564879.1"])}
for r in SeqIO.parse(gb, "genbank"):
    others[f"{r.annotations['organism']} {r.id}"] = genes(r)
print("identidade (%) com OZ555990.1")
for name, g in others.items():
    print(name, {k: round(identity(query[k], g[k]), 1) for k in query if k in g})
