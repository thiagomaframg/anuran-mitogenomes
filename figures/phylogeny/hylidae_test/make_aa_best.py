#!/usr/bin/env python3
"""Grava run3/aa_best.treefile a partir de run3/aa_free_restart.treefile (python -I).

Os rótulos do reinício têm 4 valores: dois herdados da árvore inicial (sem sentido aqui) e, por último, o
SH-aLRT/UFBoot desta busca. Ficam só os dois últimos; o UFBoot é conferido contra o .contree.
"""
import re
from pathlib import Path
from Bio import Phylo

HERE = Path(__file__).resolve().parent
SRC = HERE / "run3" / "aa_free_restart"
DEST = HERE.parent / "run3" / "aa_best.treefile"
text = Path(f"{SRC}.treefile").read_text()
clean = re.sub(r"\)(?:[\d.]+/[\d.]+/)?([\d.]+/[\d.]+):", r")\1:", text)
DEST.write_text(clean)


def splits(path):
    t = Phylo.read(path, "newick")
    taxa = frozenset(c.name for c in t.get_terminals())
    out = {}
    for c in t.get_nonterminals():
        side = frozenset(x.name for x in c.get_terminals())
        if c is not t.root and 1 < len(side) < len(taxa) - 1:
            lab = c.name if c.name else (None if c.confidence is None else f"{c.confidence:g}")
            out[min(side, taxa - side, key=lambda s: (len(s), sorted(s)))] = lab
    return out


a, b = splits(DEST), splits(f"{SRC}.contree")
common = [k for k in a if k in b and a[k] and b[k]]
diff = [(a[k], b[k]) for k in common if abs(float(a[k].split("/")[1]) - float(b[k].split("/")[-1])) > 0]
assert all(a[k] and len(a[k].split("/")) == 2 for k in a), "rótulo inesperado"
print(f"{len(a)} partições; UFBoot conferido em {len(common)}; divergências: {len(diff)} {diff[:5]}")
