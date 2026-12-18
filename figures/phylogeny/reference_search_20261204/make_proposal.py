#!/usr/bin/env python3
"""Proposta de novas referências (ainda não incorporadas). Entrada: candidates_qc.tsv. Saída: proposal.tsv."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
A = "MG772558.1 JX564887.1 JX564879.1 NC_010232.1".split()
FISH = "OZ555990.1"  # ver check_ranoidea.py
B = ("NC_037378.1 NC_056366.1 JX564888.1 NC_030054.1 NC_037379.1 JX564857.1 JX564869.1 JX564866.1 "
     "JX564861.1 JX564858.1 KT221610.1 PZ530186.1 JX564870.1").split()
SHORT_CYTB = {"JX564887.1", "JX564879.1", "JX564888.1", "JX564857.1", "JX564869.1", "JX564866.1",
              "JX564861.1", "JX564870.1"}

rows = list(csv.DictReader(open(HERE / "candidates_qc.tsv"), delimiter="\t"))
with open(HERE / "proposal.tsv", "w", newline="") as fh:
    cols = list(rows[0]) + ["proposal", "reason_or_note"]
    w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in rows:
        acc, note = r["accession"], []
        if acc in A:
            proposal, note = "incluir (A)", ["Hylidae s.l."]
        elif acc == FISH:
            proposal, note = "excluir", ["registro de peixe: COX1 100% e CYTB 99,8% iguais a Trachinotus baillonii"]
        elif acc in B:
            proposal, note = "incluir (B)", ["outra família de Hyloidea"]
        elif r["n_pcg"] == "0":
            proposal, note = "excluir", ["sem anotação de genes"]
        elif r["pcg_internal_stop_or_X"]:
            proposal, note = "excluir", ["bases ambíguas e stop/X interno em PCGs"]
        else:
            proposal, note = "excluir", ["redundante: já há Hyla chinensis"]
        if acc in SHORT_CYTB:
            note.append("CYTB parcial")
        if proposal != "excluir" and r["ambiguous_nt"] != "0":
            note.append(r["ambiguous_nt"] + " base(s) ambígua(s)")
        w.writerow({**r, "proposal": proposal, "reason_or_note": "; ".join(note)})
