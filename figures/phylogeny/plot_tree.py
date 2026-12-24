#!/usr/bin/env python3
"""Desenha a árvore ML (enraizada em Xenopus laevis) com painel de AT% dos PCGs (calculado).

Uso: python -I figures/phylogeny/plot_tree.py [nt aa nt_no283ND6]   (ambiente conda mitocurator)
Com RUN=run2 no ambiente, lê e grava em run2/.
Saídas em run1/: tree_<prefixo>.{svg,pdf,png}, support_<prefixo>.tsv, comparison.tsv, at_content.tsv
"""
import csv
import os
import sys
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo

HERE = Path(__file__).resolve().parent
RUN = os.environ.get("RUN", "run1")  # RUN=run2: conjunto ampliado
OUT = HERE / RUN
INK, MUTED, GRID, SAMPLE = "#1a1a1a", "#6b6b6b", "#dddddd", "#c2410c"
TITLES = {"nt12": "13 PCGs (codon positions 1 and 2) + 2 rRNAs",
          "nt12_best": "13 PCGs (codon positions 1 and 2) + 2 rRNAs",  # run4: melhor de 5 buscas
          "aa_pmsf": "13 mitochondrial proteins, site mixture model (mtZOA+C20+F+G, PMSF)",
          "aa_pmsf_best": "13 mitochondrial proteins, site mixture model (mtZOA+C20+F+G, PMSF)",  # melhor de 5 buscas
          "nt": "13 PCGs (all codon positions) + 2 rRNAs",
          "aa": "13 mitochondrial proteins (amino acids)",
          "aa_best": "13 mitochondrial proteins (amino acids)",  # run3: ver README
          "nt_no283ND6": "13 PCGs + 2 rRNAs, without ND6 of sample 283"}

# família: amostras pelo manifesto; referências pelo registro do NCBI
FAMILY_SAMPLE = {"079": "Hylidae", "164": "Microhylidae", "211": "Hylidae", "230": "Hylidae",
                 "269": "Microhylidae", "283": "Hylidae", "284": "Hylidae", "322": "Cycloramphidae",
                 "341": "Microhylidae", "342": "Microhylidae", "348": "Microhylidae",
                 "355": "Microhylidae"}
with open(HERE / "reference_table.tsv") as fh:
    FAMILY_REF = {r["accession"].split(".")[0].replace("_", ""): r["ncbi_families"]
                  for r in csv.DictReader(fh, delimiter="\t")}
if RUN != "run1":
    with open(HERE / "reference_search_20261204" / "proposal.tsv") as fh:
        FAMILY_REF |= {r["accession"].split(".")[0].replace("_", ""): r["family"].split(",")[0]
                       for r in csv.DictReader(fh, delimiter="\t")}
OWN = set()  # genes anotados neste estudo (registro sem anotação no GenBank)
if RUN in ("run4", "run5"):
    with open(HERE / "reference_search_all_20261204" / "proposal.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            FAMILY_REF[r["accession"].split(".")[0].replace("_", "")] = r["family"]
            if r["source"] == "mitofinder":
                OWN.add(r["accession"])
with open(OUT / "matrix_qc.tsv") as fh:
    META = {r["taxon"]: r for r in csv.DictReader(fh, delimiter="\t")}


def is_sample(t):
    return META[t]["type"] == "amostra"


def family(t):
    o = META[t]["origin"]
    return FAMILY_SAMPLE[o] if is_sample(t) else FAMILY_REF[o.split(".")[0].replace("_", "")]


def display(t):
    o = META[t]["origin"]
    name = t[: -len(t.split("_")[-1]) - 1]
    if not is_sample(t) and o.startswith("NC_"):
        name = t.split("_NC_")[0]
    name = name.replace("Cryptobatrachus_sp_TNHC_GDC_451", "Cryptobatrachus sp.")
    name = name.replace("Dryaderces_aff_inframaculata_DO_2022", "Dryaderces aff. inframaculata")
    name = name.replace("_sp_AF4400", " sp.").replace("_sp_Neblina", " sp.")
    name = name.replace("_", " ")
    name += "." if name.endswith(" sp") else ""
    return name, (f"sample {o}" if is_sample(t) else o + (" †" if o in OWN else ""))


def pair(label):
    """SH-aLRT / UFBoot de um rótulo do IQ-TREE."""
    a, b = label.split("/")
    return float(a), float(b)


def load(prefix):
    tree = Phylo.read(OUT / f"{prefix}.treefile", "newick")
    taxa = frozenset(c.name for c in tree.get_terminals())

    def key(clade):
        side = frozenset(c.name for c in clade.get_terminals())
        return min(side, taxa - side, key=lambda s: (len(s), sorted(s)))

    support = {}
    for c in tree.get_nonterminals():
        lab = c.name if c.name else None
        if lab and "/" in lab:
            support[key(c)] = pair(lab)
    return tree, taxa, key, support


def place_labels(fig, ax, items):
    """Suportes fracos: escolhe, para cada nó, a posição sem sobrepor ramos ou outros rótulos.

    Chamar depois de fixar os limites dos eixos. Usa uma linha-guia quando o rótulo se afasta do nó.
    """
    renderer = fig.canvas.get_renderer()
    segments = []
    for line in ax.lines:
        xy = line.get_transform().transform(line.get_xydata())
        if len(xy) == 1:  # marcador do nó
            xy = [xy[0] - 4, xy[0] + 4]
        if line.get_linestyle() != "-" and len(line.get_xydata()) > 1:
            continue  # pontilhado até o nome
        segments.append((min(xy[0][0], xy[1][0]) - 1, min(xy[0][1], xy[1][1]) - 1,
                         max(xy[0][0], xy[1][0]) + 1, max(xy[0][1], xy[1][1]) + 1))
    boxes = []

    def hits(box, others):
        return sum(box.x0 < o[2] and box.x1 > o[0] and box.y0 < o[3] and box.y1 > o[1]
                   for o in others)

    offsets = [(-3, 2, 0), (-3, -2, 0), (3, 2, 0), (3, -2, 0)]
    for r in (12, 22, 34, 48, 64):  # com linha-guia
        offsets += [(-r, 0, 1), (-r, r / 2, 1), (-r, -r / 2, 1), (-r, r, 1), (-r, -r, 1)]
    for px, py, text in sorted(items, key=lambda i: i[0]):
        best = None
        for dx, dy, leader in offsets:
            t = ax.annotate(text, (px, py), xytext=(dx, dy), textcoords="offset points",
                            ha="right" if dx < 0 else "left",
                            va="center" if leader else ("bottom" if dy > 0 else "top"),
                            fontsize=6.5, color=INK)
            box = t.get_window_extent(renderer)
            score = 10 * hits(box, boxes) + hits(box, segments)
            t.remove()
            if best is None or score < best[0]:
                best = (score, dx, dy, leader, box)
            if score == 0:
                break
        _, dx, dy, leader, box = best
        ax.annotate(text, (px, py), xytext=(dx, dy), textcoords="offset points",
                    ha="right" if dx < 0 else "left",
                    va="center" if leader else ("bottom" if dy > 0 else "top"),
                    fontsize=6.5, color=INK,
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5, shrinkA=0, shrinkB=2)
                    if leader else None)
        boxes.append((box.x0, box.y0, box.x1, box.y1))


def draw(prefix):
    tree, taxa, key, support = load(prefix)
    outgroup = next(t for t in taxa if t.startswith("Xenopus"))
    unrooted_length = tree.total_branch_length()
    out_length = next(c for c in tree.get_terminals() if c.name == outgroup).branch_length
    # raiz no meio do ramo de Xenopus
    tree.root_with_outgroup(outgroup, outgroup_branch_length=out_length / 2)
    assert abs(tree.total_branch_length() - unrooted_length) < 1e-6
    assert frozenset(c.name for c in tree.get_terminals()) == taxa
    tree.ladderize()
    leaves = tree.get_terminals()
    n = len(leaves)
    y = {c: n - 1 - i for i, c in enumerate(leaves)}
    for c in tree.get_nonterminals(order="postorder"):
        y[c] = (min(y[k] for k in c.clades) + max(y[k] for k in c.clades)) / 2
    x = tree.depths()
    xmax = max(x[c] for c in leaves)

    height = 11 * max(1, n / 38)  # polegadas; margens fixas em polegadas
    fig = plt.figure(figsize=(13, height))
    box = [0.88 / height, 1 - (0.88 + 0.77) / height]
    ax = fig.add_axes([0.02, box[0], 0.76, box[1]])
    bx = fig.add_axes([0.82, box[0], 0.15, box[1]], sharey=ax)

    seen, weak = set(), []
    for c in tree.find_clades():
        for k in c.clades:
            ax.plot([x[c], x[k]], [y[k], y[k]], color=INK, lw=1.1, solid_capstyle="round")
        if c.clades:
            ax.plot([x[c], x[c]], [min(y[k] for k in c.clades), max(y[k] for k in c.clades)],
                    color=INK, lw=1.1)
        if c.clades and c is not tree.root:
            s = key(c)
            if s in support and s not in seen:
                seen.add(s)
                a, b = support[s]
                if a >= 80 and b >= 95:
                    ax.plot(x[c], y[c], "o", ms=4.5, color=INK, mec="white", mew=0.6, zorder=3)
                else:
                    weak.append((x[c], y[c], f"{a:.0f}/{b:.0f}"))
                    ax.plot(x[c], y[c], "o", ms=3.5, color="white", mec=INK, mew=0.8, zorder=3)
    assert seen == set(support), "suporte perdido no enraizamento"

    for c in leaves:
        t = c.name
        ax.plot([x[c], xmax * 1.02], [y[c], y[c]], color=GRID, lw=0.6, ls=(0, (1, 2)), zorder=0)
        name, tag = display(t)
        col = SAMPLE if is_sample(t) else INK
        weight = "bold" if is_sample(t) else "normal"
        txt = ax.text(xmax * 1.03, y[c], name, va="center", fontsize=8.5, style="italic",
                      color=col, fontweight=weight)
        ax.annotate(f"  {tag}", xycoords=txt, xy=(1, 0), va="bottom", fontsize=7,
                    color=col, fontweight=weight)

    # barras de família (blocos contíguos de folhas)
    xf = xmax * 1.62
    runs = []
    for c in leaves:
        f = family(c.name)
        if runs and runs[-1][0] == f:
            runs[-1][1].append(y[c])
        else:
            runs.append((f, [y[c]]))
    for f, ys in runs:
        ax.plot([xf, xf], [min(ys) - 0.3, max(ys) + 0.3], color=MUTED, lw=2, solid_capstyle="butt")
        ax.text(xf + xmax * 0.015, (min(ys) + max(ys)) / 2, f, va="center", fontsize=8, color=INK)

    ax.set_xlim(-xmax * 0.01, xmax * 1.86)
    ax.set_ylim(-1.8, n - 0.2)
    ax.axis("off")
    step = 0.1 if xmax < 1.5 else 0.5
    ax.plot([0, step], [-1.2, -1.2], color=INK, lw=1.5)
    ax.text(0, -1.45, f"{step} substitutions/site", ha="left", va="top", fontsize=7.5)

    place_labels(fig, ax, weak)

    for c in leaves:
        t = c.name
        bx.plot(AT[t], y[c], "o", ms=5, color=SAMPLE if is_sample(t) else MUTED)
    bx.set_title("AT% of PCGs (computed)", fontsize=8.5, color=INK)
    bx.tick_params(axis="y", left=False, labelleft=False)
    bx.tick_params(axis="x", labelsize=7.5, color=MUTED)
    bx.grid(axis="x", color=GRID, lw=0.6)
    for side in ("left", "right", "top"):
        bx.spines[side].set_visible(False)

    fig.text(0.02, 1 - 0.275 / height, f"Maximum-likelihood mitochondrial tree: {TITLES[prefix]}",
             fontsize=12, color=INK)
    fig.text(0.02, 1 - 0.495 / height, "Project samples in bold colour; accession = GenBank reference. "
             "Rooted on Xenopus laevis.", fontsize=8.5, color=MUTED)
    fig.text(0.02, (0.2 if OWN else 0.132) / height,
             "Filled dot: SH-aLRT ≥ 80 and UFBoot ≥ 95; open dot: weaker node, labelled "
             "SH-aLRT/UFBoot (1000 replicates). Sample 283: genes from two unlinked contigs.\n"
             "Sample identifications not yet checked against vouchers. Families: samples as in the "
             "project manifest, references as in the NCBI record (which lists Odontophrynus in "
             "Alsodidae).\nSingle locus (mitochondrial genome): this is not a species tree.",
             fontsize=7.5, color=MUTED)
    if OWN:
        fig.text(0.02, 0.07 / height, "† Genes annotated in this study with MitoFinder (GenBank record without "
                 "annotation).", fontsize=7.5, color=MUTED)
    if prefix.startswith("nt") and prefix not in ("nt12", "nt12_best"):
        fig.text(0.02, 1 - 0.627 / height, "Third codon positions are saturated: do not interpret the branch "
                 "lengths of this analysis.", fontsize=8.5, color=SAMPLE)
    for ext in ("svg", "pdf", "png"):
        fig.savefig(OUT / f"tree_{prefix}.{ext}", dpi=300)
    plt.close(fig)

    with open(OUT / f"support_{prefix}.tsv", "w") as fh:
        fh.write("smaller_side_of_split\tsh_alrt\tufboot\n")
        for s, (a, b) in sorted(support.items(), key=lambda kv: kv[1]):
            fh.write(f"{','.join(sorted(s))}\t{a}\t{b}\n")
    return support


if __name__ == "__main__":
    prefixes = sys.argv[1:] or ["nt12", "aa", "nt", "nt_no283ND6"]
    with open(OUT / "at_content.tsv") as fh:
        AT = {r["taxon"]: float(r["at_pct_pcg"]) for r in csv.DictReader(fh, delimiter="\t")}
    all_support = {p: draw(p) for p in prefixes}
    base = prefixes[0]
    with open(OUT / "comparison.tsv", "w") as fh:
        fh.write("split_smaller_side\t" + "\t".join(f"{p}_alrt/ufb" for p in prefixes) + "\n")
        for s in sorted(set().union(*all_support.values()), key=lambda s: (len(s), sorted(s))):
            vals = [("/".join(f"{v:g}" for v in all_support[p][s]) if s in all_support[p]
                     else "absent") for p in prefixes]
            fh.write(",".join(sorted(s)) + "\t" + "\t".join(vals) + "\n")
    for p in prefixes[1:]:
        a, b = set(all_support[base]), set(all_support[p])
        print(f"{base} x {p}: {len(a & b)} partições em comum; só {base}: {len(a - b)}; só {p}: {len(b - a)}")
