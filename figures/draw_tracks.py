#!/usr/bin/env python
"""Mapas circulares com três anéis internos: conteúdo GC, GC skew e profundidade de reads.

Uso (na raiz do mitogenome_pipeline), depois de figures/coverage.py:
    python figures/draw_tracks.py [amostras...]

O anel de genes é o de figures/draw_maps.py (mesma geometria e gids). Saídas em figures/maps_tracks/.
"""
import csv
import math
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch, Polygon

import draw_maps as dm

OUT = dm.ROOT / "figures" / os.environ.get("TRACKS_DIR", "maps_tracks")
WINDOW, STEP = 200, 10
GC_C, POS_C, NEG_C = "#444444", "#e34948", "#2a78d6"
COV_C, COV_LOW_C = "#8d99a8", "#f2c94c"
R_GC, R_SKEW, HALF = 0.690, 0.565, 0.058  # raio da linha de base e meia-altura
R_COV0, R_COV1 = 0.385, 0.492


def windows(seq):
    """Centros (bp), conteúdo GC e GC skew em janelas circulares."""
    n = len(seq)
    ext = seq[-WINDOW // 2:] + seq + seq[:WINDOW // 2]
    centers, gc, skew = [], [], []
    for c in range(0, n, STEP):
        w = ext[c: c + WINDOW]
        g, cc = w.count("G"), w.count("C")
        acgt = g + cc + w.count("A") + w.count("T")
        centers.append(c)
        gc.append((g + cc) / acgt)
        skew.append((g - cc) / (g + cc) if g + cc else 0.0)
    return np.array(centers), np.array(gc), np.array(skew)


def depth_of(sample, n):
    with open(OUT / "depth" / f"{sample}_depth.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == n, sample
    return (np.array([int(r["depth"]) for r in rows]),
            np.array([int(r["depth_mapq20"]) for r in rows]))


def ring(ax, n, centers_bp, base, radii, color, zorder=2, gid=None):
    """Área entre a linha de base e os raios dados, fechada ao redor do círculo."""
    ang = 2 * math.pi * np.append(centers_bp, centers_bp[0] + n) / n
    rad = np.append(radii, radii[0])
    outer = np.column_stack([rad * np.sin(ang), rad * np.cos(ang)])
    inner = np.column_stack([base * np.sin(ang), base * np.cos(ang)])[::-1]
    ax.add_patch(Polygon(np.vstack([outer, inner]), closed=True, fc=color, ec="none",
                         zorder=zorder, gid=gid))


def circle(ax, r, **kw):
    a = np.linspace(0, 2 * math.pi, 721)
    ax.plot(r * np.sin(a), r * np.cos(a), **kw)


def draw(sample, rec, feats, scale):
    n = len(rec)
    seq = str(rec.seq).upper()
    fig = dm.draw_circular(sample, rec, feats, "en")
    fig.set_size_inches(10.0, 11.6)
    ax = fig.axes[0]
    ax.set_position([0.0, 0.135, 1.0, 0.862])
    for t in [t for t in ax.texts if t.get_position()[0] == 0 and t.get_position()[1] in (0.17, 0.055, -0.065)]:
        t.remove()
    for t in list(fig.texts):
        t.remove()

    centers, gc, skew = windows(seq)
    mean_gc = (seq.count("G") + seq.count("C")) / sum(seq.count(b) for b in "ACGT")
    dev = gc - mean_gc
    for base, values, limit, up, down, name in (
        (R_GC, dev, scale["gc"], GC_C, GC_C, "gc"),
        (R_SKEW, skew, scale["skew"], POS_C, NEG_C, "skew"),
    ):
        circle(ax, base, color=dm.LINE, lw=0.5, zorder=3)
        radii = base + HALF * values / limit
        ring(ax, n, centers, base, np.maximum(radii, base), up, gid=f"track-{name}-up")
        ring(ax, n, centers, base, np.minimum(radii, base), down, gid=f"track-{name}-down")

    depth, uniq = depth_of(sample, n)
    top = peak = int(depth.max())
    if peak > 5 * np.median(depth):  # repetição com cópias colapsadas (164): escala cortada em 3x a mediana
        top = int(3 * np.median(depth))
    bp = np.arange(n)
    radii = R_COV0 + (R_COV1 - R_COV0) * np.minimum(depth, top) / top
    ring(ax, n, bp, R_COV0, radii, COV_C, gid="track-depth")
    if (uniq == 0).any():
        ring(ax, n, bp, R_COV0, np.where(uniq == 0, radii, R_COV0), COV_LOW_C, zorder=2.5,
             gid="track-depth-nomapq")
    circle(ax, R_COV0, color=dm.LINE, lw=0.5, zorder=3)
    median = float(np.median(depth))
    circle(ax, R_COV0 + (R_COV1 - R_COV0) * median / top, color=dm.INK, lw=0.6,
           ls=(0, (3, 3)), zorder=3)

    genus, species = rec.annotations["organism"].split(" ", 1)
    for y, text, size, color, style in (
        (0.15, genus, 13, dm.INK, "italic"), (0.065, species, 13, dm.INK, "italic"),
        (-0.04, f"sample {sample}", 9.5, dm.MUTED, "normal"),
        (-0.135, dm.fmt_bp(n, "en"), 11.5, dm.INK, "normal"),
    ):
        ax.text(0, y, text, fontsize=size, color=color, style=style, ha="center", va="center")

    # legenda dos genes refeita em coordenadas da figura, para não colidir com a dos anéis
    ax.get_legend().remove()
    present = {f["cat"] for f in feats}
    genes = [Patch(facecolor=dm.COLORS[c], edgecolor=dm.INK if c == "misc" else "none",
                   linewidth=0.6, label=dm.TEXT["en"][c]) for c in dm.COLORS if c in present]
    fig.legend(handles=genes, loc="lower center", bbox_to_anchor=(0.5, 0.139), ncol=3,
               frameon=False, fontsize=8, labelcolor=dm.INK, handlelength=1.2)

    handles = [Patch(color=GC_C, label="GC content (out: above mean; in: below)"),
               Patch(color=POS_C, label="GC skew > 0"), Patch(color=NEG_C, label="GC skew < 0"),
               Patch(color=COV_C, label="Read depth")]
    if (uniq == 0).any():
        handles.append(Patch(color=COV_LOW_C, label="Depth without any read of MAPQ ≥ 20"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.092), ncol=3,
               frameon=False, fontsize=8, labelcolor=dm.INK, handlelength=1.2)
    notes = [
        "Rings from outside in: genes (+ strand), genes (− strand), position scale, GC content, GC skew, read depth.",
        f"GC content (mean {100 * mean_gc:.1f}%; ring half-height = ±{100 * scale['gc']:.0f} points) and GC skew "
        f"(G−C)/(G+C) of the + strand (half-height = ±{scale['skew']:.2f}):",
        f"computed from the sequence, {WINDOW} bp circular window, step {STEP} bp. Same scales in all circular maps.",
        f"Read depth per position: ring height = {top}×; dashed line = median {median:.0f}×; minimum "
        f"{int(depth.min())}×. "
        + (f"Peak at the collapsed repeat cut at the ring edge (maximum {peak}×)." if peak > top
           else "Reads counted individually, ≤3% mismatches."),
        dm.CAVEATS["en"].get(sample, "Circular junction supported by reads."),
        "Stretches without a gene block: no feature annotated in the GenBank record.",
    ]
    for i, line in enumerate(notes):
        fig.text(0.5, 0.074 - 0.0146 * i, line, fontsize=7.4, color=dm.MUTED, ha="center")
    return fig


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    every = sorted(dm.CIRCULAR)
    loaded = {s: dm.load(s, "en") for s in every}
    # escalas comuns a todas as amostras circulares
    stats = [windows(str(loaded[s][0].seq).upper()) for s in every]
    max_dev = max(np.abs(gc - np.mean(gc)).max() for _, gc, _ in stats)
    scale = {"gc": math.ceil(max_dev * 20 + 0.2) / 20,
             "skew": math.ceil(max(np.abs(k).max() for _, _, k in stats) * 10) / 10}
    for sample in sys.argv[1:] or every:
        rec, feats, row = loaded[sample]
        seq = str(rec.seq).upper()
        _, gc, skew = windows(seq)
        mean_gc = (seq.count("G") + seq.count("C")) / sum(seq.count(b) for b in "ACGT")
        assert np.abs(gc - mean_gc).max() <= scale["gc"] and np.abs(skew).max() <= scale["skew"]
        fig = draw(sample, rec, feats, scale)
        stem = OUT / f"{sample}_{rec.annotations['organism'].replace(' ', '_')}_circular_en"
        fig.savefig(f"{stem}.svg", metadata={"Date": None})
        fig.savefig(f"{stem}.pdf", metadata={"CreationDate": None})
        fig.savefig(f"{stem}.png", dpi=300)
        plt.close(fig)
        print(f"{sample}\tGC {100 * mean_gc:.1f}%\tskew {skew.min():.2f}..{skew.max():.2f}\t{stem.name}")
    print("escalas:", scale)


if __name__ == "__main__":
    main()
