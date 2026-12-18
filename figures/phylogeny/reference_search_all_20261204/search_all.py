#!/usr/bin/env python3
"""Todos os registros mitocondriais de Anura (10 a 30 kb) no GenBank, com a família da taxonomia do NCBI.

Uso: python -I search_all.py. Saída: all_anura.tsv
"""
import csv
import json
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
QUERY = "Anura[Organism] AND mitochondrion[filter] AND 10000:30000[SLEN]"


def get(page, **params):
    data = urllib.parse.urlencode({**params, "tool": "mitogenome-tree-search"}).encode()
    for attempt in range(5):
        time.sleep(0.6 + 3 * attempt)
        try:
            with urllib.request.urlopen(BASE + page, data=data, timeout=200) as r:
                return r.read()
        except Exception as e:
            error = e
    raise error


s = json.loads(get("esearch.fcgi", db="nuccore", term=QUERY, retmax=20000, retmode="json"))["esearchresult"]
ids = s["idlist"]
assert len(ids) == int(s["count"]), (len(ids), s["count"])
rows = []
for i in range(0, len(ids), 200):
    res = json.loads(get("esummary.fcgi", db="nuccore", id=",".join(ids[i:i + 200]), retmode="json"))["result"]
    rows += [res[u] for u in res["uids"]]
taxids = sorted({str(r["taxid"]) for r in rows})
family = {}
for i in range(0, len(taxids), 200):
    root = ET.fromstring(get("efetch.fcgi", db="taxonomy", id=",".join(taxids[i:i + 200]), retmode="xml"))
    for tx in root.findall("Taxon"):
        names = [t.findtext("ScientificName") for t in tx.findall("LineageEx/Taxon")
                 if t.findtext("Rank") == "family"]
        for tid in [tx.findtext("TaxId")] + [a.text for a in tx.findall("AkaTaxIds/TaxId")]:
            family[tid] = names[0] if names else "?"
with open(HERE / "all_anura.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow("accession family organism length_nt title created".split())
    for r in rows:
        w.writerow([r["accessionversion"], family.get(str(r["taxid"]), "?"), r["organism"], r["slen"], r["title"],
                    r["createdate"]])
print("registros", len(rows), "espécies", len({r["organism"] for r in rows}))
