#!/usr/bin/env python3
"""Para cada táxon da run4: o táxon mais próximo (distância p, nt12 concatenado e por gene). python -I.

Triagem de erro grosseiro (registro trocado/contaminado) e conferência de pares de mesma espécie ou gênero.
Saída: identity_run4.tsv
"""
import csv
from pathlib import Path
import numpy as np
from Bio import SeqIO

HERE = Path(__file__).resolve().parent
RUN = HERE.parent / "run4"


def load(path):
    return {r.id: np.frombuffer(str(r.seq).upper().encode(), dtype="S1") for r in SeqIO.parse(path, "fasta")}


def dist_matrix(seqs, taxa):
    n = len(next(iter(seqs.values())))
    m = np.array([seqs.get(t, np.full(n, b"-")) for t in taxa])
    onehot = np.stack([(m == b) for b in (b"A", b"C", b"G", b"T")], axis=2).astype(np.float32)
    valid = onehot.sum(axis=2)
    same = np.einsum("isb,jsb->ij", onehot, onehot)
    both = valid @ valid.T
    with np.errstate(invalid="ignore"):
        d = 1 - same / both
    d[both < 100] = np.nan
    np.fill_diagonal(d, np.nan)
    return d


taxa = [r.id for r in SeqIO.parse(RUN / "nt12.fasta", "fasta")]
fam = {}
with open(HERE / "proposal.tsv") as fh:
    fam |= {r["accession"]: r["family"] for r in csv.DictReader(fh, delimiter="\t")}
for f in ("reference_candidates.gb", "reference_search_20261204/download/candidates.gb"):
    for r in SeqIO.parse(HERE.parent / f, "genbank"):
        fam[r.id] = next((x for x in r.annotations["taxonomy"] if x.endswith("idae")), "?")
with open(RUN / "matrix_qc.tsv") as fh:
    meta = {r["taxon"]: r for r in csv.DictReader(fh, delimiter="\t")}
family = {t: ("amostra" if meta[t]["type"] == "amostra" else fam[meta[t]["origin"]]) for t in taxa}

sets = {"nt12": load(RUN / "nt12.fasta")}
for g in ("COX1", "CYTB", "rrnL"):
    sets[g] = load(RUN / "genes" / f"{g}.trimmed.nt.fasta")
D = {k: dist_matrix(v, taxa) for k, v in sets.items()}
with open(HERE / "identity_run4.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["taxon", "family"] + [f"{k}_{x}" for k in D for x in ("nearest", "family", "p")])
    for i, t in enumerate(taxa):
        row = [t, family[t]]
        for k, d in D.items():
            if np.all(np.isnan(d[i])):
                row += ["-", "-", "-"]
                continue
            j = int(np.nanargmin(d[i]))
            row += [taxa[j], family[taxa[j]], f"{d[i, j]:.3f}"]
        w.writerow(row)
