#!/usr/bin/env python3
"""Baixa os novos candidatos anotados (um ou dois por gênero ainda ausente) e confere genes, comentário e identidade.

Uso: python -I fetch_and_check.py [--no-fetch]. Saída: candidates_qc.tsv
Identidade: para COX1, CYTB e rrnL, a família do registro mais parecido entre os demais (candidatos + árvore atual).
"""
import csv
import subprocess
import sys
import tempfile
import urllib.parse
import urllib.request
from pathlib import Path
from Bio import SeqIO

HERE = Path(__file__).resolve().parent
PHY = HERE.parent
GB = HERE / "download" / "candidates.gb"
PCG = "ND1 ND2 COX1 COX2 ATP8 ATP6 COX3 ND3 ND4L ND4 ND5 ND6 CYTB".split()
ALIAS = {"CO1": "COX1", "COI": "COX1", "COXI": "COX1", "CO2": "COX2", "COII": "COX2", "COXII": "COX2",
         "CO3": "COX3", "COIII": "COX3", "COXIII": "COX3", "COB": "CYTB", "CYT B": "CYTB",
         "ATPASE6": "ATP6", "ATPASE8": "ATP8"}
GENERA = ("Telmatobius Rhinoderma Eleutherodactylus Calyptocephallela Crinia Limnodynastes Platyplectrum "
          "Dendrobates Phyllobates Ameerega Allobates Rheobates Mannophryne Bufo Leptophryne Duttaphrynus "
          "Anaxyrus").split()

rows = list(csv.DictReader(open(HERE / "all_anura.tsv"), delimiter="\t"))
picked = []
for g in GENERA:
    ok = [r for r in rows if r["organism"].split()[0] == g and "UNVERIFIED" not in r["title"]
          and not r["accession"].startswith(("CM", "OZ"))]
    ok.sort(key=lambda r: ("complete genome" in r["title"], r["accession"].startswith("NC_"), int(r["length_nt"])),
            reverse=True)
    seen = []
    for r in ok:  # Telmatobius: até 3 espécies (uma já falhou na conferência anterior)
        if r["organism"] not in seen and len(seen) < (3 if g == "Telmatobius" else 1):
            seen.append(r["organism"])
            picked.append(r["accession"])

if "--no-fetch" not in sys.argv:
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(
        {"db": "nuccore", "id": ",".join(picked), "rettype": "gbwithparts", "retmode": "text",
         "tool": "mitogenome-tree-search"})
    with urllib.request.urlopen(url, timeout=300) as r:
        GB.write_bytes(r.read())


def genes(rec):
    out, bad = {}, []
    for f in rec.features:
        if f.type == "CDS":
            n = f.qualifiers.get("gene", f.qualifiers.get("product", ["?"]))[0].upper().replace("NAD", "ND")
            n = ALIAS.get(n, n)
            s = f.extract(rec.seq)[int(f.qualifiers.get("codon_start", [1])[0]) - 1:]
            p = str(s[: len(s) // 3 * 3].translate(table=2))
            if "*" in p[:-1] or "X" in p:
                bad.append(n)
        elif f.type == "rRNA":
            t = (f.qualifiers.get("gene", [""])[0] + " " + f.qualifiers.get("product", [""])[0]).lower()
            n = "rrnS" if any(k in t for k in ("12s", "s-rrna", "rrns", "rrn12", "small")) else "rrnL"
        else:
            continue
        out[n] = str(f.extract(rec.seq)).upper()
    return out, bad


recs = list(SeqIO.parse(GB, "genbank"))
pool = {}  # nome -> (família, genes)
info = {}
for r in recs:
    g, bad = genes(r)
    fam = next((x for x in r.annotations["taxonomy"] if x.endswith("idae")), "?")
    pool[r.id] = (fam, g)
    info[r.id] = (r, bad)
# árvore atual, para a conferência de identidade
current = [x.split("\t") for x in (PHY / "run3" / "matrix_qc.tsv").read_text().split("\n")[1:] if x]
acc = {x[2] for x in current if x[1] != "amostra"}
for f in (PHY / "reference_candidates.gb", PHY / "reference_search_20261204" / "download" / "candidates.gb"):
    for r in SeqIO.parse(f, "genbank"):
        if r.id in acc:
            pool[r.id] = (next((x for x in r.annotations["taxonomy"] if x.endswith("idae")), "?"), genes(r)[0])


def nearest(query_id, gene):
    q = pool[query_id][1].get(gene)
    others = {k: v[1][gene] for k, v in pool.items() if k != query_id and gene in v[1]}
    if not q or not others:
        return None
    with tempfile.NamedTemporaryFile("w", suffix=".fasta") as t:
        t.write(f">{query_id}\n{q}\n" + "".join(f">{k}\n{v}\n" for k, v in others.items()))
        t.flush()
        res = subprocess.run(["/usr/bin/mafft", "--auto", "--quiet", "--thread", "4", t.name], capture_output=True,
                             text=True, check=True).stdout
    aln = {}
    for block in res.split(">")[1:]:
        head, *seq = block.split("\n")
        aln[head] = "".join(seq).upper()

    def ident(a, b):
        pairs = [(i, j) for i, j in zip(a, b) if i in "ACGT" and j in "ACGT"]
        return sum(i == j for i, j in pairs) / max(1, len(pairs))

    best = max(others, key=lambda k: ident(aln[query_id], aln[k]))
    return pool[best][0], 100 * ident(aln[query_id], aln[best])


with open(HERE / "candidates_qc.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    head = ("accession organism family length_nt n_pcg n_rrna ambiguous_nt pcg_stop_or_X comment_organism "
            "nearest_COX1 nearest_CYTB nearest_rrnL").split()
    w.writerow(head)
    print("\t".join(head))
    for rid, (r, bad) in info.items():
        fam, g = pool[rid]
        comment = r.annotations.get("comment", "").replace("\n", " ")
        flag = comment[:80] if "mitochondrial genome." in comment else ""
        near = [nearest(rid, x) for x in ("COX1", "CYTB", "rrnL")]
        row = [rid, r.annotations["organism"], fam, len(r), len(set(g) & set(PCG)), len(set(g) & {"rrnS", "rrnL"}),
               sum(c not in "ACGT" for c in str(r.seq).upper()) if r.seq.defined else "sem", ",".join(bad), flag]
        row += [f"{n[0]} {n[1]:.0f}%" if n else "-" for n in near]
        w.writerow(row)
        print("\t".join(map(str, row)))
print("pedidos e não retornados:", set(picked) - set(info))
