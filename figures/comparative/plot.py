#!/usr/bin/env python3
"""Figuras comparativas a partir de figures/comparative/tables/ (rótulos em inglês).

Uso (conda mitocurator): python -I figures/comparative/plot.py
Saídas: figures/comparative/fig*.{svg,pdf,png}
"""
import csv
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

HERE = Path(__file__).resolve().parent
INK, MUTED, GRID = "#1a1a1a", "#6b6b6b", "#dddddd"
FAM_C = {"Microhylidae": "#2a78d6", "Hylidae": "#eb6834", "all12": "#1baf7a"}
FAM_M = {"Microhylidae": "o", "Hylidae": "s", "all12": "D"}
SEQ = LinearSegmentedColormap.from_list("seq", ["#eef5fd", "#b7d3f6", "#6da7ec", "#2a78d6", "#0d366b"])
DIV = LinearSegmentedColormap.from_list("div", ["#2a78d6", "#f0efec", "#e34948"])
VOUCHER = "Sample identifications not yet checked against vouchers."
plt.rcParams.update({"font.size": 8, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "svg.hashsalt": "comparative"})


def read(name):
    with open(HERE / "tables" / name) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


SAMPLES = read("samples.tsv")
ORDER = [r["sample"] for r in SAMPLES]
LABEL = {r["sample"]: f"{r['taxon']} ({r['sample']})" for r in SAMPLES}
FAMILIES = [r["family"] for r in SAMPLES]
BREAKS = [i for i in range(1, len(ORDER)) if FAMILIES[i] != FAMILIES[i - 1]]
GENES = ["rrnS", "rrnL"] + "ND1 ND2 COX1 COX2 ATP8 ATP6 COX3 ND3 ND4L ND4 ND5 ND6 CYTB".split()
PCG = GENES[2:]


def save(fig, name, title, note):
    h = fig.get_size_inches()[1]
    fig.text(0.01, 1 - 0.12 / h, title, fontsize=12, va="top")
    fig.text(0.01, 0.08 / h, note, fontsize=7, color=MUTED, va="bottom", linespacing=1.5)
    for ext in ("svg", "pdf", "png"):
        fig.savefig(HERE / f"{name}.{ext}", dpi=300)
    plt.close(fig)


def species_axis(ax, axis):
    ticks = range(len(ORDER))
    labels = [LABEL[s] for s in ORDER]
    if axis == "y":
        ax.set_yticks(ticks, labels, style="italic")
    else:
        ax.set_xticks(ticks, labels, style="italic", rotation=45, ha="right", rotation_mode="anchor")


def cells(ax, data, cmap, norm, fmt=None, size=6):
    im = ax.imshow(data, cmap=cmap, norm=norm, aspect="auto")
    if fmt:
        for (i, j), v in np.ndenumerate(data):
            if np.isfinite(v):
                r, g, b, _ = cmap(norm(v))
                dark = 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.5
                ax.text(j, i, fmt.format(v), ha="center", va="center", fontsize=size,
                        color="white" if dark else INK)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    return im


# --- 1. identidade ------------------------------------------------------------------------------
def fig_identity():
    m = np.full((12, 12), np.nan)
    for r in read("pairwise_identity.tsv"):
        i, j = sorted((ORDER.index(r["sample_a"]), ORDER.index(r["sample_b"])))
        m[j, i] = float(r["nt_identity_pct"])  # abaixo da diagonal
        m[i, j] = float(r["aa_identity_pct"])  # acima
    fig = plt.figure(figsize=(9.5, 8.2))
    ax = fig.add_axes([0.27, 0.27, 0.60, 0.65])
    norm = plt.Normalize(np.floor(np.nanmin(m)), 100)
    im = cells(ax, m, SEQ, norm, "{:.1f}", 6.5)
    species_axis(ax, "x")
    species_axis(ax, "y")
    for b in BREAKS:
        ax.axhline(b - 0.5, color=INK, lw=0.8)
        ax.axvline(b - 0.5, color=INK, lw=0.8)
    cax = fig.add_axes([0.89, 0.37, 0.018, 0.45])
    fig.colorbar(im, cax=cax).set_label("identity (%)")
    save(fig, "fig1_pairwise_identity", "Pairwise identity among the 12 samples",
         "Below diagonal: nucleotides (13 PCGs + 2 rRNAs). Above diagonal: amino acids (13 proteins). "
         "Gaps and ambiguities excluded pairwise.\nLines separate families. " + VOUCHER)


# --- 2. variabilidade ---------------------------------------------------------------------------
def fig_variability():
    rows = read("gene_variability.tsv")
    fig = plt.figure(figsize=(11, 9))
    axes = [fig.add_axes([0.07, y, 0.91, 0.215]) for y in (0.70, 0.43, 0.11)]
    for ax, key, genes, label in ((axes[0], "mean_p_nt", GENES, "nucleotide p-distance"),
                                  (axes[1], "mean_p_aa", GENES, "amino acid p-distance")):
        for k, fam in enumerate(("Microhylidae", "Hylidae")):
            pts = [(genes.index(r["gene"]) + (k - 0.5) * 0.22, float(r[key]))
                   for r in rows if r["family"] == fam and r[key]]
            ax.plot(*zip(*pts), FAM_M[fam], ms=6, color=FAM_C[fam],
                    label=f"{fam} (n = {6 if fam == 'Microhylidae' else 5})")
        ax.set_xticks(range(len(genes)), genes)
        ax.set_xlim(-0.6, len(genes) - 0.4)
        ax.set_ylim(0, None)
        ax.set_ylabel(f"mean pairwise\n{label}")
    axes[0].legend(frameon=False, ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0))
    axes[1].text(0.015, 0.45, "rRNA genes are\nnot translated", transform=axes[1].transAxes,
                 fontsize=7, color=MUTED)

    ax = axes[2]
    win = read("sliding_window.tsv")
    x = [int(r["window_center"]) for r in win]
    for fam, ls in (("Microhylidae", "-"), ("Hylidae", "-")):
        ax.plot(x, [float(r[fam]) for r in win], lw=1.4, ls=ls, color=FAM_C[fam])
    bounds = read("alignment_genes.tsv")
    top = ax.get_ylim()[1]
    for i, r in enumerate(bounds):
        a, b = int(r["start"]), int(r["end"])
        ax.axvline(a, color=GRID, lw=0.7, zorder=0)
        ax.text((a + b) / 2, top * (1.02 if i % 2 == 0 or b - a > 500 else 1.10), r["gene"],
                ha="center", va="bottom", fontsize=6.5)
    ax.set_xlim(1, int(bounds[-1]["end"]))
    ax.set_ylim(0, top)
    ax.set_ylabel("mean pairwise\nnucleotide p-distance")
    ax.set_xlabel("position in the concatenated alignment (bp); window 300 bp, step 30 bp")
    for a_ in axes:
        a_.grid(axis="y", color=GRID, lw=0.6)
        a_.set_axisbelow(True)
        for s in ("top", "right"):
            a_.spines[s].set_visible(False)
    save(fig, "fig2_gene_variability", "Variability within families, by gene and along the genes",
         "Untrimmed alignments, gaps and ambiguities excluded pairwise. The concatenation keeps "
         "mitochondrial gene order from rrnS and omits tRNAs and non-coding regions:\npositions are "
         "not genome coordinates. Thoropa (322) is the only member of its family and is not shown. "
         + VOUCHER)


# --- 3. dN/dS -----------------------------------------------------------------------------------
def fig_dnds():
    rows = read("dnds.tsv")
    fig = plt.figure(figsize=(11, 7))
    a = fig.add_axes([0.08, 0.50, 0.90, 0.37])
    b = fig.add_axes([0.08, 0.16, 0.90, 0.25])
    names = {"all12": "all 12 samples", "Microhylidae": "Microhylidae (n = 6)",
             "Hylidae": "Hylidae (n = 5)"}
    for k, key in enumerate(("all12", "Microhylidae", "Hylidae")):
        sub = {r["gene"]: r for r in rows if r["set"] == key}
        x = [i + (k - 1) * 0.22 for i in range(len(PCG))]
        a.plot(x, [float(sub[g]["omega"]) for g in PCG], FAM_M[key], ms=6, color=FAM_C[key],
               label=names[key])
        b.plot(x, [float(sub[g]["max_branch_dS"]) for g in PCG], FAM_M[key], ms=5, color=FAM_C[key])
    a.set_ylabel("dN/dS (ω), one ratio per gene")
    b.set_ylabel("largest branch dS")
    b.axhline(1, color=MUTED, lw=0.9, ls="--")
    b.text(len(PCG) - 0.45, 1.05, "dS = 1", ha="right", va="bottom", fontsize=7, color=MUTED)
    for ax in (a, b):
        ax.set_xticks(range(len(PCG)), PCG)
        ax.set_xlim(-0.6, len(PCG) - 0.4)
        ax.set_ylim(0, None)
        ax.grid(axis="y", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    a.legend(frameon=False, ncol=3, loc="lower left", bbox_to_anchor=(0, 1.0))
    save(fig, "fig3_dnds", "Selective constraint on the 13 protein-coding genes",
         "PAML 4.10.10 codeml, model M0 (one ω per gene), vertebrate mitochondrial code, F3x4, "
         "topology of the codon-position 1+2 tree. All estimates are far below 1.\nSynonymous sites "
         "are saturated (lower panel): treat ω as approximate and do not read small differences. "
         "It is not a test of positive selection. " + VOUCHER)


# --- 4. composição ------------------------------------------------------------------------------
def fig_composition():
    rows = {(r["sample"], r["region"]): r for r in read("composition.tsv")}
    regions = GENES + ["13 PCGs", "PCG pos3"]
    labels = GENES + ["13 PCGs", "PCGs, 3rd pos."]
    fig = plt.figure(figsize=(12, 13))
    panels = (("at_pct", "AT content (%)", "{:.0f}"), ("at_skew", "AT skew  (A−T)/(A+T)", "{:.2f}"),
              ("gc_skew", "GC skew  (G−C)/(G+C)", "{:.2f}"))
    for k, (key, title, fmt) in enumerate(panels):
        ax = fig.add_axes([0.20, 0.685 - k * 0.265, 0.70, 0.235])
        m = np.array([[float(rows[s, g][key]) for g in regions] for s in ORDER])
        if key == "at_pct":
            cmap, norm = SEQ, plt.Normalize(m.min(), m.max())
        else:
            lim = np.abs(m).max()
            cmap, norm = DIV, TwoSlopeNorm(0, -lim, lim)
        im = cells(ax, m, cmap, norm, fmt, 6)
        species_axis(ax, "y")
        ax.set_xticks(range(len(regions)), labels if k == 2 else [""] * len(regions),
                      rotation=45, ha="right", rotation_mode="anchor")
        ax.set_title(title, loc="left", fontsize=9)
        for b in BREAKS:
            ax.axhline(b - 0.5, color=INK, lw=0.8)
        ax.axvline(len(GENES) - 0.5, color=INK, lw=0.8)
        fig.colorbar(im, cax=fig.add_axes([0.915, 0.685 - k * 0.265, 0.012, 0.235]))
    save(fig, "fig4_composition", "Base composition by gene (computed)",
         "Each gene on its coding strand, annotated limits, stop codons removed. ND6 is encoded on "
         "the opposite strand from the other 12 PCGs, so its skews are inverted.\nShort genes (ATP8, "
         "ND4L) give noisy values. " + VOUCHER)


# --- 5. uso de códons ---------------------------------------------------------------------------
THREE = dict(zip("A C D E F G H I K L1 L2 M N P Q R S1 S2 T V W Y".split(),
                 "Ala Cys Asp Glu Phe Gly His Ile Lys Leu1 Leu2 Met Asn Pro Gln Arg Ser1 Ser2 Thr "
                 "Val Trp Tyr".split()))


def fig_rscu():
    rows = read("rscu.tsv")
    codons = list(dict.fromkeys((r["amino_acid"], r["codon"]) for r in rows))
    val = {(r["sample"], r["codon"]): float(r["rscu"]) if r["rscu"] else np.nan for r in rows}
    m = np.array([[val[s, c] for s in ORDER] for _, c in codons])
    fig = plt.figure(figsize=(8.5, 14))
    ax = fig.add_axes([0.20, 0.20, 0.66, 0.755])
    im = cells(ax, m, SEQ, plt.Normalize(0, np.nanmax(m)), "{:.1f}", 5.5)
    ax.set_yticks(range(len(codons)), [f"{THREE[a]}  {c}" for a, c in codons], fontsize=7,
                  family="monospace")
    species_axis(ax, "x")
    for i in range(1, len(codons)):
        if codons[i][0] != codons[i - 1][0]:
            ax.axhline(i - 0.5, color=INK, lw=0.6)
    for b in BREAKS:
        ax.axvline(b - 0.5, color=INK, lw=0.8)
    fig.colorbar(im, cax=fig.add_axes([0.89, 0.50, 0.02, 0.22])).set_label("RSCU")
    save(fig, "fig5_codon_usage", "Relative synonymous codon usage (13 PCGs)",
         "Vertebrate mitochondrial code; Leu and Ser split into their two codon\nfamilies. Stop, "
         "incomplete and ambiguous codons excluded. RSCU = 1: no bias.\n" + VOUCHER)


def fig_start_stop():
    rows = {(r["sample"], r["gene"]): r for r in read("start_stop.tsv")}
    fig = plt.figure(figsize=(12, 8))
    kinds = ("start", "stop")
    for k, kind in enumerate(kinds):
        ax = fig.add_axes([0.20, 0.54 - k * 0.37, 0.78, 0.32])
        text = [[rows[s, g][kind].rstrip("-") + ("--" if rows[s, g][kind].endswith("--") else
                 "-" if rows[s, g][kind].endswith("-") else "") for g in PCG] for s in ORDER]
        usual = "ATG" if kind == "start" else None
        # realce: início diferente de ATG; término completo (os incompletos ficam sem cor)
        shade = np.array([[0.0 if (t == usual if kind == "start" else "-" in t) else 1.0
                           for t in line] for line in text])
        ax.imshow(shade, cmap=LinearSegmentedColormap.from_list("b", ["#f7f7f5", "#b7d3f6"]),
                  vmin=0, vmax=1, aspect="auto")
        for i, line in enumerate(text):
            for j, t in enumerate(line):
                ax.text(j, i, t, ha="center", va="center", fontsize=7, family="monospace")
        species_axis(ax, "y")
        ax.set_xticks(range(len(PCG)), PCG if k == 1 else [""] * len(PCG))
        ax.tick_params(length=0)
        for s in ax.spines.values():
            s.set_visible(False)
        for b in BREAKS:
            ax.axhline(b - 0.5, color=INK, lw=0.8)
        ax.set_title("Start codon (shaded: not ATG)" if kind == "start" else
                     "Stop codon (shaded: complete; T-- and TA- completed by polyadenylation)",
                     loc="left", fontsize=9)
    save(fig, "fig6_start_stop_codons", "Start and stop codons as annotated",
         "From the current GenBank files; some limits are still pending manual review (see "
         "figures/phylogeny/inclusion_table.tsv). " + VOUCHER)


for f in (fig_identity, fig_variability, fig_dnds, fig_composition, fig_rscu, fig_start_stop):
    f()
print("ok")
