#!/usr/bin/env python3
"""Compara a run4 com os três conjuntos da análise de sensibilidade. python -I (ambiente mitocurator).

Saídas: key_clades.tsv (suporte SH-aLRT/UFBoot de clados de interesse, "-" = ausente na árvore) e
global_splits.tsv (partições comparadas com a run4 nos táxons em comum).
"""
import csv
import re
from pathlib import Path
from Bio import Phylo

HERE = Path(__file__).resolve().parent
RUNS = {"run4": HERE.parent / "run4", "poda": HERE / "poda", "ranoides": HERE / "ranoides",
        "poda_ranoides": HERE / "poda_ranoides"}
ANALYSES = ["aa_pmsf_best", "aa_best", "nt12_best"]

G = "Chiasmocleis|Dasypops|Stereocyclops|Elachistocleis|Gastrophryne"
M = "Microhyla_|Kaloula"
OA = "Otophryne|Synapturanus|Adelastes"
HYLINI = "Hyla_|Dryophytes"
DENDRO = "Pseudis|Dendropsophus"
LOPHIO = "Trachycephalus|Nyctimantis|Phyllodytes|Osteocephalus|Tepuihyla|Dryaderces"
COPHO = "Bokermannohyla|Aplastodiscus|Boana|Hyloscirtus"
PP = "Nyctimystes|Phyllomedusa|Pithecopus"
HYLIDAE = "|".join([HYLINI, DENDRO, LOPHIO, COPHO, PP, "Sphaenorhynchus"])
CYCLO = "Thoropa|Cycloramphus"
CLADES = [
    ("Microhylidae", "|".join([G, M, OA])),
    ("Gastrophryninae", G),
    ("Gastrophryninae+Otophryninae+Adelastinae (Portik)", f"{G}|{OA}"),
    ("Gastrophryninae+Microhylinae (run4)", f"{G}|{M}"),
    ("Otophryninae+Adelastinae+Microhylinae", f"{OA}|{M}"),
    ("Otophryninae+Adelastinae", OA),
    ("Chiasmocleis sem gnoma", "Chiasmocleis_(?!gnoma)"),
    ("164+348", "Chiasmocleis_(schubarti|veracruz)"),
    ("Stereocyclops+Elachistocleis+Gastrophryne (Dasypops fora; Portik)", "Stereocyclops|Elachistocleis|Gastrophryne"),
    ("Hylidae", HYLIDAE),
    ("Pelodryadinae+Phyllomedusinae", PP),
    ("Lophiohylini+Dendropsophini+Hylini (Sphaenorhynchus fora; Portik)", "|".join([LOPHIO, DENDRO, HYLINI])),
    ("Dendropsophini+Hylini", f"{DENDRO}|{HYLINI}"),
    ("Lophiohylini", LOPHIO),
    ("Nyctimantis+Trachycephalus", "Nyctimantis|Trachycephalus"),
    ("Cycloramphidae", CYCLO),
    ("Neoaustrarana", f"{CYCLO}|Hylodes|Crossodactylus|Alsodes|Eupsophus|Batrachyla"),
    ("Hylidae+Ceratophryidae+Hemiphractidae (Portik)", f"{HYLIDAE}|Ceratophrys|Gastrotheca|Cryptobatrachus"),
]


def splits(path, keep=None):
    """{lado canônico da partição: rótulo de suporte} nos táxons de keep (todos, se None)."""
    tree = Phylo.read(path, "newick")
    tips = {c.name for c in tree.get_terminals()}
    keep = tips if keep is None else tips & keep
    anchor = min(keep)
    out = {}
    for c in tree.get_nonterminals():
        side = {x.name for x in c.get_terminals()} & keep
        if anchor in side:
            side = keep - side
        if len(side) < 2 or len(keep - side) < 2:
            continue
        lab = str(c.name or c.confidence or "")
        # após a restrição, ramos distintos podem virar a mesma partição: fica o maior suporte
        out[frozenset(side)] = max(out.get(frozenset(side), ""), lab, key=score)
    return out, tips


def score(lab):
    return tuple(float(x) for x in lab.split("/")) if "/" in lab else (-1.0, -1.0)


def strong(lab):
    a, b = score(lab)
    return a >= 80 and b >= 95


rows, glob = [], []
for a in ANALYSES:
    trees = {k: v / f"{a}.treefile" for k, v in RUNS.items()}
    for run, path in trees.items():
        if not path.exists():
            continue
        s, tips = splits(path)
        anchor = min(tips)
        row = {"analysis": a, "run": run, "n_taxa": len(tips)}
        for name, rx in CLADES:
            side = frozenset(t for t in tips if re.match(rx, t))
            side = frozenset(tips - side) if anchor in side else side
            row[name] = s.get(side, "-")
        rows.append(row)
        if run == "run4":
            continue
        _, base_tips = splits(trees["run4"])
        common = tips & base_tips
        x, _ = splits(trees["run4"], common)
        y, _ = splits(path, common)

        def conflicts(p, q):
            full = common
            return bool(p & q) and bool(p - q) and bool(q - p) and bool(full - (p | q))

        bad = [(p, q) for p in x if strong(x[p]) for q in y if strong(y[q]) and conflicts(p, q)]
        glob.append({"analysis": a, "run": run, "common_taxa": len(common), "splits_run4": len(x),
                     "also_in_run": len(set(x) & set(y)), "strong_run4": sum(map(strong, x.values())),
                     "strong_run4_kept_strong": sum(1 for p in x if strong(x[p]) and strong(y.get(p, ""))),
                     "strong_run": sum(map(strong, y.values())),
                     "strong_conflicts": len({p for p, _ in bad})})

for fname, data in (("key_clades.tsv", rows), ("global_splits.tsv", glob)):
    if data:
        with open(HERE / fname, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=data[0].keys(), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(data)

for name, _ in CLADES:
    print(name)
    for r in rows:
        print(f"    {r['analysis']:13s} {r['run']:14s} {r[name]}")
for r in glob:
    print("\t".join(f"{k}={v}" for k, v in r.items()))
