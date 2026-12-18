#!/usr/bin/env python3
"""proposal.tsv: referências da run4 além das da run3 (aprovadas pelo responsável em 2026-12-04). python -I."""
import csv
from pathlib import Path
from Bio import SeqIO

HERE = Path(__file__).resolve().parent
EXCLUDE = {"NC_030333.1": "ambiguidades e stops/X em ND2, ATP6 e ND6"}


def row(r, source, path, proposal="incluir", note=""):
    fam = next((x for x in r.annotations["taxonomy"] if x.endswith("idae")), "?")
    return [r.id, r.annotations["organism"], fam, source, str(path.relative_to(HERE)), proposal, note]


rows = []
gb = HERE / "download" / "candidates.gb"
for r in SeqIO.parse(gb, "genbank"):
    rows.append(row(r, "genbank", gb, "excluir" if r.id in EXCLUDE else "incluir", EXCLUDE.get(r.id, "")))
original = {r.id: r for r in SeqIO.parse(HERE / "unannotated" / "download" / "unannotated.gb", "genbank")}
for rid, r in original.items():
    acc = rid.split(".")[0]
    out = HERE / "unannotated" / "work" / acc / f"{acc}_MitoFinder_arwen_Final_Results" / f"{acc}_mtDNA_contig.gb"
    assert str(SeqIO.read(out, "genbank").seq).upper() == str(r.seq).upper(), rid  # mesma sequência
    rows.append(row(r, "mitofinder", out, note="anotado aqui; registro sem anotação no GenBank"))
with open(HERE / "proposal.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow("accession organism family source file proposal note".split())
    w.writerows(rows)
print("incluir:", sum(x[5] == "incluir" for x in rows), "(MitoFinder:", sum(x[3] == "mitofinder" for x in rows), ")")
