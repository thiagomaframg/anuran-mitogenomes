#!/usr/bin/env python3
"""Baixa os Ranoidea externos a Microhylidae (um ou dois por família) e confere genes e identidade. python -I.

Uso: python -I fetch_ranoids.py [--no-fetch]. Saídas: download/ranoids.gb, candidates_qc.tsv
Mesma triagem de reference_search_all_20261204/fetch_and_check.py: para COX1, CYTB e rrnL, a família do registro
mais parecido entre os demais (candidatos + referências da run4).
"""
import csv
import hashlib
import subprocess
import sys
import tempfile
import urllib.parse
import urllib.request
from pathlib import Path
from Bio import SeqIO

HERE = Path(__file__).resolve().parent
PHY = HERE.parent
GB = HERE / "download" / "ranoids.gb"
PCG = "ND1 ND2 COX1 COX2 ATP8 ATP6 COX3 ND3 ND4L ND4 ND5 ND6 CYTB".split()
ALIAS = {"CO1": "COX1", "COI": "COX1", "COXI": "COX1", "CO2": "COX2", "COII": "COX2", "COXII": "COX2",
         "CO3": "COX3", "COIII": "COX3", "COXIII": "COX3", "COB": "CYTB", "CYT B": "CYTB",
         "ATPASE6": "ATP6", "ATPASE8": "ATP8"}
PICKED = ("NC_023380.1 NC_023379.1 NC_023381.1 NC_023382.1 "                 # Afrobatrachia
          "NC_082088.1 NC_044480.1 JX564885.1 JX564883.1 NC_056269.1 NC_014685.1 "
          "NC_027671.1 NC_039758.1 LC739528.1 NC_061400.1").split()          # Natatanura

if "--no-fetch" not in sys.argv:
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(
        {"db": "nuccore", "id": ",".join(PICKED), "rettype": "gbwithparts", "retmode": "text",
         "tool": "mitogenome-tree-search"})
    with urllib.request.urlopen(url, timeout=300) as r:
        GB.write_bytes(r.read())
print("sha256", hashlib.sha256(GB.read_bytes()).hexdigest())


def genes(rec):
    out, bad, dup = {}, [], []
    for f in rec.features:
        if f.type == "CDS":
            n = f.qualifiers.get("gene", f.qualifiers.get("product", ["?"]))[0].upper().replace("NAD", "ND")
            n = ALIAS.get(n, n)
            s = f.extract(rec.seq)[int(f.qualifiers.get("codon_start", [1])[0]) - 1:]
            p = str(s[: len(s) // 3 * 3].translate(table=2))
            if "*" in p[:-1] or "X" in p:
                bad.append(f"{n}({p[:-1].count('*')}*,{p.count('X')}X)")
        elif f.type == "rRNA":
            t = (f.qualifiers.get("gene", [""])[0] + " " + f.qualifiers.get("product", [""])[0]).lower()
            n = "rrnS" if any(k in t for k in ("12s", "s-rrna", "rrns", "rrn12", "small")) else "rrnL"
        else:
            continue
        if n in out:
            dup.append(n)
        out[n] = str(f.extract(rec.seq)).upper()
    return out, bad, dup


def family(r):
    return next((x for x in r.annotations["taxonomy"] if x.endswith("idae")), "?")


pool, info = {}, {}
for r in SeqIO.parse(GB, "genbank"):
    g, bad, dup = genes(r)
    pool[r.id] = (family(r), g)
    info[r.id] = (r, bad, dup)
acc = {x.split("\t")[2] for x in (PHY / "run4" / "matrix_qc.tsv").read_text().split("\n")[1:]
       if x and x.split("\t")[1] != "amostra"}
files = [PHY / "reference_candidates.gb", PHY / "reference_search_20261204/download/candidates.gb",
         PHY / "reference_search_all_20261204/download/candidates.gb"]
for f in files:
    for r in SeqIO.parse(f, "genbank"):
        if r.id in acc and r.id not in pool:
            pool[r.id] = (family(r), genes(r)[0])


def align(gene):
    """Um alinhamento por gene com todos os registros (FFT-NS-i basta para triagem)."""
    seqs = {k: v[1][gene] for k, v in pool.items() if gene in v[1]}
    with tempfile.NamedTemporaryFile("w", suffix=".fasta") as t:
        t.write("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        t.flush()
        res = subprocess.run(["/usr/bin/mafft", "--retree", "2", "--maxiterate", "2", "--quiet", "--thread", "4",
                              t.name], capture_output=True, text=True, check=True).stdout
    aln = {}
    for block in res.split(">")[1:]:
        head, *seq = block.split("\n")
        aln[head] = "".join(seq).upper()
    return aln


ALN = {g: align(g) for g in ("COX1", "CYTB", "rrnL")}


def ident(a, b):
    pairs = [(i, j) for i, j in zip(a, b) if i in "ACGT" and j in "ACGT"]
    return sum(i == j for i, j in pairs) / max(1, len(pairs))


def nearest(query_id, gene):
    aln = ALN[gene]
    if query_id not in aln:
        return None
    best = max((k for k in aln if k != query_id), key=lambda k: ident(aln[query_id], aln[k]))
    return pool[best][0], best, 100 * ident(aln[query_id], aln[best])


with open(HERE / "candidates_qc.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    head = ("accession organism family length_nt n_pcg missing n_rrna ambiguous_nt pcg_stop_or_X duplicated "
            "nearest_COX1 nearest_CYTB nearest_rrnL").split()
    w.writerow(head)
    print("\t".join(head))
    for rid, (r, bad, dup) in info.items():
        fam, g = pool[rid]
        near = [nearest(rid, x) for x in ("COX1", "CYTB", "rrnL")]
        row = [rid, r.annotations["organism"], fam, len(r), len(set(g) & set(PCG)), ",".join(x for x in PCG if x not in g),
               len(set(g) & {"rrnS", "rrnL"}), sum(c not in "ACGT" for c in str(r.seq).upper()) if r.seq.defined else "sem",
               ",".join(bad), ",".join(dup)]
        row += [f"{n[0]} {n[1]} {n[2]:.0f}%" if n else "-" for n in near]
        w.writerow(row)
        print("\t".join(map(str, row)))
print("pedidos e não retornados:", set(PICKED) - set(info))
