#!/usr/bin/env python3
"""Baixa os candidatos (efetch) para download/candidates.gb e confere genes e qualidade.

Uso: python -I fetch_and_check.py [--no-fetch]. Saída: candidates_qc.tsv
"""
import csv
import hashlib
import sys
import urllib.parse
import urllib.request
from pathlib import Path
from Bio import SeqIO

HERE = Path(__file__).resolve().parent
GB = HERE / "download" / "candidates.gb"
PCG = "ND1 ND2 COX1 COX2 ATP8 ATP6 COX3 ND3 ND4L ND4 ND5 ND6 CYTB".split()
ALIAS = {"CO1": "COX1", "COI": "COX1", "COXI": "COX1", "CO2": "COX2", "COII": "COX2", "COXII": "COX2",
         "CO3": "COX3", "COIII": "COX3", "COXIII": "COX3", "COB": "CYTB", "CYT B": "CYTB",
         "ATPASE6": "ATP6", "ATPASE8": "ATP8"}

# acessos escolhidos em search.json
IDS = """MG772558.1 JX564887.1 JX564879.1 OZ555990.1
NC_010232.1 NC_026524.1 CM051072.1 CM139149.1 PV748165.1
MW575899.1 MW575903.1 MW575907.1 MW575908.1 MW575911.1 MW575914.1 MW575915.1 MW575919.1
NC_037378.1 NC_056366.1 JX564888.1 NC_030054.1 NC_037379.1 JX564857.1 JX564869.1 JX564866.1 JX564861.1
JX564858.1 NC_030333.1 KT221610.1 PZ530186.1 JX564870.1 CM069431.1 CM116805.1""".split()

if "--no-fetch" not in sys.argv:
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(
        {"db": "nuccore", "id": ",".join(IDS), "rettype": "gbwithparts", "retmode": "text",
         "tool": "mitogenome-tree-search"})
    with urllib.request.urlopen(url, timeout=300) as r:
        GB.write_bytes(r.read())
print("sha256", hashlib.sha256(GB.read_bytes()).hexdigest())

with open(HERE / "candidates_qc.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow("accession organism family length_nt n_pcg missing_pcg n_rrna ambiguous_nt "
               "pcg_internal_stop_or_X unverified".split())
    seen = set()
    for g in SeqIO.parse(GB, "genbank"):
        seen.add(g.id)
        have, bad = set(), []
        for f in g.features:
            if f.type != "CDS":
                continue
            n = f.qualifiers.get("gene", f.qualifiers.get("product", ["?"]))[0].upper().replace("NAD", "ND")
            n = ALIAS.get(n, n)
            have.add(n)
            s = f.extract(g.seq)[int(f.qualifiers.get("codon_start", [1])[0]) - 1:]
            p = str(s[: len(s) // 3 * 3].translate(table=2))
            if "*" in p[:-1] or "X" in p:
                bad.append(n)
        row = [g.id, g.annotations["organism"],
               ",".join(x for x in g.annotations["taxonomy"] if x.endswith(("idae", "inae"))),
               len(g), len(have & set(PCG)),
               ",".join(x for x in PCG if x not in have) if have else "todos",
               sum(f.type == "rRNA" for f in g.features),
               sum(c not in "ACGT" for c in str(g.seq).upper()) if g.seq.defined else "sem sequência",
               ",".join(bad), "UNVERIFIED" if "UNVERIFIED" in g.description else ""]
        w.writerow(row)
        extra = sorted(have - set(PCG))
        print("\t".join(map(str, row)), ("| nomes não reconhecidos: %s" % extra) if extra else "")
    print("não retornados:", set(IDS) - seen)
