"""Figura 1: pipeline, conforme os Métodos do manuscrito. Uso (raiz, conda mitocurator): python manuscript/20261224/scripts/fig1_workflow.py
Saídas: manuscript/20261224/figures/Fig1_workflow.{png,pdf,svg}. Coordenadas em polegadas."""
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle
OUT = Path(__file__).resolve().parents[1] / "figures"
plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none", "pdf.fonttype": 42})
INK, MUTED, LINE, BLUE, ORANGE = "#191919", "#555555", "#8a8a8a", "#0072B2", "#D55E00"
FW, FH, Y0 = 7.6, 8.05, .4
fig = plt.figure(figsize=(FW, FH - Y0)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, FW); ax.set_ylim(Y0, FH); ax.axis("off")
checks = []
def box(x0, x1, y1, h, title, lines=(), fc="#eaf3f9", ec=BLUE, dashed=False, italic=(), indent=0):
    ax.add_patch(FancyBboxPatch((x0 + .05, y1 - h + .05), x1 - x0 - .1, h - .1, boxstyle="round,pad=0.05,rounding_size=0.06", fc=fc, ec=ec, lw=.9, ls=(0, (4, 2.5)) if dashed else "-", zorder=2))
    y = y1 - .17
    for k, (t, kw) in enumerate([(title, dict(fontsize=8.4, weight="bold"))] + [(l, dict(fontsize=7.4)) for l in lines]):
        s = ax.text(x0 + .1 + indent, y, t, ha="left", va="center", color=INK, zorder=3, style="italic" if t in italic else "normal", **kw); checks.append((s, x0, x1, y1 - h, y1)); y -= .155 if k else .175
def arrow(p, q, c=LINE, ls="-"): ax.annotate("", q, p, arrowprops=dict(arrowstyle="-|>", color=c, lw=1.3, ls=ls, shrinkA=0, shrinkB=0, mutation_scale=10), zorder=1)
def stage(n, y, title):
    ax.add_patch(Circle((.2, y), .135, fc=BLUE, ec="none")); ax.text(.2, y - .005, str(n), color="white", weight="bold", fontsize=9, ha="center", va="center")
    s = ax.text(.42, y, title, fontsize=8.8, weight="bold", va="center", color=INK, linespacing=1.15); checks.append((s, .4, 1.68, 0, FH))
M0, M1, R0, R1 = 1.7, 5.3, 5.5, 7.55; MID = (M0 + M1) / 2; A1, B0 = MID - .06, MID + .06; ac, bc = (M0 + A1) / 2, (B0 + M1) / 2
ax.text((R0 + R1) / 2, 7.12, "Sample-specific procedures", fontsize=8.4, color=ORANGE, weight="bold", ha="center", va="center")
OR = dict(fc="#fdf1ea", ec=ORANGE, dashed=True)
y = 8.0; stage(1, y - .4, "Sequencing data")
box(M0, M1, y, .82, "Illumina whole-genome reads (PE150), 12 species", ["Quality-filtered FASTQ files from the sequencing provider", "Quality metrics: FastQC, MultiQC, fastp", "No additional trimming"])
arrow((ac, 7.18), (ac, 6.98)); arrow((bc, 7.18), (bc, 6.98))
stage(2, 6.62, "Input\nstrategies")
box(M0, A1, 6.98, .72, "Reference-enriched", ["filter_reads.pl; reference", "used only to recruit reads"]); box(B0, M1, 6.98, .72, "Unfiltered", ["All provider reads"])
arrow((ac, 6.26), (ac, 6.06)); arrow((bc, 6.26), (bc, 6.06))
stage(3, 5.7, "De novo\nassembly")
box(M0, A1, 6.06, .72, "From enriched reads", ["NOVOPlasty (3 seeds,", "6 k-mers); GetOrganelle"]); box(B0, M1, 6.06, .72, "From unfiltered reads", ["NOVOPlasty (3 seeds,", "6 k-mers)"])
box(R0, R1, 6.98, 1.64, "Alternative assemblies", ["N. brunoi:", "MitoFinder with MEGAHIT", "", "P. maculosus:", "sample-derived baits,", "Bowtie2 and SPAdes"], italic=("N. brunoi:", "P. maculosus:"), **OR)
arrow((ac, 5.34), (ac, 5.14)); arrow((bc, 5.34), (bc, 5.14)); arrow((R0 + .35, 5.34), (M1 + .01, 4.98), ORANGE)
stage(4, 4.62, "Selection and\nread-based\nvalidation")
box(M0, M1, 5.14, 1.03, "Candidates tested against the original reads", ["Gene content, sequence consistency and read depth", "Read mapping: minimap2, SAMtools; repeats: TRF", "Original terminal junction: spanning reads and pairs,", "with an internal junction as positive control"])
box(R0, R1, 5.02, .91, "Control-region reassembly", ["SPAdes and read-based", "extension, no reference", "as template (five species)"], **OR)
arrow((R0, 4.45), (M1, 4.45), ORANGE); arrow((M1, 4.68), (R0, 4.68), ORANGE)
# desfechos
stage(5, 3.24, "Structural\nrepresentation")
W = (R1 - M0 - .24) / 3; X = [M0 + k * (W + .12) for k in range(3)]; ytop, H = 3.83, 1.18; cx = [x + W / 2 for x in X]
ax.plot([cx[0], cx[2]], [3.97, 3.97], color=LINE, lw=1.3, zorder=1); ax.plot([MID, MID], [4.11, 3.97], color=LINE, lw=1.3, zorder=1)
for c in cx: arrow((c, 3.97), (c, ytop))
box(X[0], X[0] + W, ytop, H, "Circular", ["Terminal junction", "supported by reads", "", "5 species"], indent=.0)
box(X[1], X[1] + W, ytop, H, "Circular, not complete", ["Repeat copy number", "undetermined", "", "1 species"])
box(X[2], X[2] + W, ytop, H, "Partial, linear record", ["Topology unresolved;", "not circularized", "", "6 species (one", "as two contigs)"], fc="#f3f3f3", ec="#6b6b6b")
def ring(x, y, a0, a1, c, **k): t = np.radians(np.linspace(a0, a1, 80)); ax.plot(x + .15 * np.sin(t), y + .15 * np.cos(t), color=c, lw=3.2, solid_capstyle="butt", zorder=4, **k)
iy = 3.0; ring(X[0] + W - .3, iy, 0, 360, BLUE); ring(X[1] + W - .3, iy, 25, 335, BLUE); ring(X[1] + W - .3, iy, -25, 25, ORANGE)
ax.plot([X[2] + W - .6, X[2] + W - .14], [iy, iy], color="#6b6b6b", lw=3.2, solid_capstyle="butt", zorder=4)
yb = ytop - H
for c in cx: ax.plot([c, c], [yb, 2.51], color=LINE, lw=1.3, zorder=1)
ax.plot([cx[0], cx[2]], [2.51, 2.51], color=LINE, lw=1.3, zorder=1); arrow(((M0 + (M0 + R1) / 2 - .1) / 2, 2.51), ((M0 + (M0 + R1) / 2 - .1) / 2, 2.37))
stage(6, 1.88, "Annotation\nand manual\ncuration")
HX = (M0 + R1) / 2
box(M0, HX - .1, 2.37, .98, "Annotation", ["MitoFinder (genetic code 2)", "tRNAs: MiTFi, ARWEN, tRNAscan-SE", "Circular sequences start at rrnS (12S)"]); box(HX + .1, R1, 2.37, .98, "Manual curation", ["Artemis, homologous proteins, pileups", "MitoCurator suggestions, each verified", "Sequence changes only with read support", "Record check: table2asn"])
arrow((HX - .1, 1.88), (HX + .1, 1.88))
stage(7, .82, "Curated dataset\nand analyses")
arrow(((HX + .1 + R1) / 2, 1.39), ((HX + .1 + R1) / 2, 1.17))
box(M0, R1, 1.17, .72, "12 species, 13 records: 13 protein-coding, 2 rRNA and 22 tRNA genes per species", ["Composition, codon usage, identity and dN/dS; maximum-likelihood phylogeny", "with 80 reference mitogenomes (MAFFT, trimAl, IQ-TREE)"])
fig.canvas.draw(); inv = ax.transData.inverted()
bad = []
for s, x0, x1, y0, y1 in checks:
    if s.get_text():
        b = s.get_window_extent().transformed(inv)
        if not (b.x0 >= x0 and b.x1 <= x1 - .02 and b.y0 >= y0 and b.y1 <= y1): bad.append((s.get_text(), round(b.x1 - x1, 2), round(b.y0 - y0, 2)))
assert not bad, bad
for e in ("png", "pdf", "svg"): fig.savefig(OUT / f"Fig1_workflow.{e}", dpi=400, facecolor="white", bbox_inches="tight", pad_inches=.04)
