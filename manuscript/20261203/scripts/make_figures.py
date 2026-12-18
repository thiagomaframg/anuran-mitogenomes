"""Figuras do manuscrito (sem títulos e rodapés internos), a partir dos scripts de figures/.

Não altera nada em figures/ nem nos GenBank. Executar na raiz do mitogenome_pipeline:
    /home/thiagomafra/bin/anaconda3/envs/mitocurator/bin/python manuscript/20261203/scripts/make_figures.py
"""
import csv
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Polygon
from PIL import Image, ImageChops

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[3]
FIG = ROOT / "figures"
OUT = ROOT / "manuscript" / "20261203" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(FIG))
import draw_maps as dm  # noqa: E402
import draw_tracks as dt  # noqa: E402
Image.MAX_IMAGE_PIXELS = None


def crop(path, pad=20):
    im = Image.open(path).convert("RGB")
    box = ImageChops.difference(im, Image.new("RGB", im.size, "white")).getbbox()
    box = (max(box[0] - pad, 0), max(box[1] - pad, 0), min(box[2] + pad, im.width), min(box[3] + pad, im.height))
    im.crop(box).save(path, dpi=(300, 300))


def circular():
    samples = sorted(dm.CIRCULAR)
    loaded = {s: dm.load(s, "en") for s in samples}
    stats = [dt.windows(str(loaded[s][0].seq).upper()) for s in samples]
    import math
    import numpy as np
    max_dev = max(np.abs(gc - np.mean(gc)).max() for _, gc, _ in stats)
    scale = {"gc": math.ceil(max_dev * 20 + 0.2) / 20,
             "skew": math.ceil(max(np.abs(k).max() for _, _, k in stats) * 10) / 10}
    panels, legend_img = [], None
    for s in samples:
        rec, feats, _ = loaded[s]
        fig = dt.draw(s, rec, feats, scale)
        for t in list(fig.texts):
            t.remove()
        full = OUT / f"FigS_map_{s}.png"
        fig.savefig(full, dpi=300)
        crop(full)
        if s == "079":  # única com a classe extra de profundidade
            for ax in fig.axes:
                ax.set_visible(False)
            legend_img = OUT / "_legend.png"
            fig.savefig(legend_img, dpi=300)
            crop(legend_img)
            for ax in fig.axes:
                ax.set_visible(True)
        for leg in list(fig.legends):
            leg.remove()
        panel = OUT / f"_panel_{s}.png"
        fig.savefig(panel, dpi=300)
        crop(panel)
        panels.append(panel)
        plt.close(fig)
    fig, axes = plt.subplots(3, 2, figsize=(10, 14.4))
    for letter, ax, p in zip("ABCDE", axes.flat, panels):
        ax.imshow(Image.open(p), interpolation="lanczos")
        ax.text(0, 1.0, letter, transform=ax.transAxes, fontsize=16, fontweight="bold", va="top")
    axes.flat[5].imshow(Image.open(legend_img), interpolation="lanczos")
    for ax in axes.flat:
        ax.axis("off")
    fig.subplots_adjust(0, 0, 1, 1, 0.01, 0.01)
    fig.savefig(OUT / "Fig2_circular_maps.png", dpi=300)
    plt.close(fig)
    crop(OUT / "Fig2_circular_maps.png")
    for p in panels + [legend_img]:
        p.unlink()


def linear_overview():
    order = ["079", "230", "211", "283A", "283B", "284", "322", "269", "164", "348", "341", "342", "355"]
    names = {"283A": "Phyllodytes maculosus (283, block A)", "283B": "Phyllodytes maculosus (283, block B)"}
    fig, ax = plt.subplots(figsize=(13, 8.2))
    present = set()
    for row, s in enumerate(order):
        rec, feats, _ = dm.load(s, "en")
        rrns = [f for f in rec.features if f.type == "rRNA" and f.qualifiers.get("gene", [""])[0] == "rrnS"]
        off = int(rrns[0].location.start) if rrns else 0
        y = -row
        circ = s in dm.CIRCULAR
        ax.plot([-off, len(rec) - off], [y, y], color="#b5b5b5", lw=1.4, zorder=1)
        for f in rec.features:
            if f.type not in ("CDS", "rRNA", "tRNA", "misc_feature"):
                continue
            gene = f.qualifiers.get("gene", [""])[0]
            cat = dm.category(f.type, gene)
            present.add(cat)
            a, b = int(f.location.start) - off, int(f.location.end) - off
            head = min(180, (b - a) * 0.45)
            h = 0.30
            pts = ([(a, y - h), (b - head, y - h), (b, y), (b - head, y + h), (a, y + h)] if f.location.strand != -1
                   else [(b, y - h), (a + head, y - h), (a, y), (a + head, y + h), (b, y + h)])
            ax.add_patch(Polygon(pts, closed=True, fc=dm.COLORS[cat], zorder=2,
                                 ec="#191919" if cat == "misc" else "white", lw=0.4))
            if f.type != "tRNA" and f.type != "misc_feature" and b - a > 420:
                ax.text((a + b) / 2, y, gene, ha="center", va="center", fontsize=5.6, color="white", zorder=3)
        organism = rec.annotations["organism"]
        label = names.get(s, f"{organism} ({s.lstrip('0') if s != '079' else '79'})")
        ax.text(-1800, y, label, ha="right", va="center", fontsize=8.5, style="italic")
        ax.text(len(rec) - off + 250, y, f"{len(rec):,} bp{' (circular)' if circ else ''}",
                ha="left", va="center", fontsize=7.8, fontweight="bold" if circ else "normal")
    ax.set_xlim(-1750, 23600)
    ax.set_ylim(-len(order) + 0.4, 0.7)
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.set_xticks(range(0, 22001, 2000), [str(v // 1000) for v in range(0, 22001, 2000)])
    ax.set_xlabel("position relative to the 5' end of rrnS (kb); block B has no rrnS and is drawn from its own first base")
    handles = [Patch(color=dm.COLORS[c], label=dm.TEXT["en"][c]) for c in dm.COLORS if c in present and c != "misc"]
    handles.append(Patch(fc="white", ec="#191919", label="second ND6-like ORF (not annotated as CDS)"))
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.45, -0.09), ncol=4, frameon=False, fontsize=8)
    fig.subplots_adjust(left=0.22, right=0.99, top=0.99, bottom=0.17)
    fig.savefig(OUT / "Fig3_gene_organization.png", dpi=300)
    plt.close(fig)
    crop(OUT / "Fig3_gene_organization.png")


def phylogeny():
    path = FIG / "phylogeny" / "plot_tree.py"
    src = path.read_text()
    start, end = src.index("    fig.text(0.02, 0.975"), src.index('    for ext in ("svg", "pdf", "png"):')
    src = src[:start] + src[end:]
    src = src.replace('fig.savefig(OUT / f"tree_{prefix}.{ext}", dpi=300)', 'fig.savefig(NEW / f"tree_{prefix}.{ext}", dpi=300)')
    src = src.replace('open(OUT / f"support_{prefix}.tsv", "w")', 'open("/dev/null", "w")')
    src = src.replace('("svg", "pdf", "png")', '("png",)')
    ns = {"__file__": str(path), "__name__": "tree", "NEW": OUT}
    exec(compile(src, str(path), "exec"), ns)
    with open(ns["OUT"] / "at_content.tsv") as fh:
        ns["AT"] = {r["taxon"]: float(r["at_pct_pcg"]) for r in csv.DictReader(fh, delimiter="\t")}
    for prefix, name in (("nt12", "Fig4_phylogeny_nt12"), ("aa", "FigS_tree_aa"), ("nt", "FigS_tree_nt")):
        ns["draw"](prefix)
        (OUT / f"tree_{prefix}.png").replace(OUT / f"{name}.png")
        crop(OUT / f"{name}.png")


def comparative():
    path = FIG / "comparative" / "plot.py"
    src = path.read_text()
    new_save = '''def save(fig, name, title, note):
    fig.savefig(NEW / f"{RENAME[name]}.png", dpi=300)
    plt.close(fig)
'''
    src = re.sub(r"def save\(fig, name, title, note\):.*?plt\.close\(fig\)\n", lambda m: new_save, src, flags=re.S)
    rename = {"fig1_pairwise_identity": "Fig5_pairwise_identity", "fig4_composition": "Fig6_composition",
              "fig2_gene_variability": "Fig7_gene_variability", "fig3_dnds": "FigS_dnds",
              "fig5_codon_usage": "FigS_codon_usage", "fig6_start_stop_codons": "FigS_start_stop"}
    ns = {"__file__": str(path), "__name__": "comp", "NEW": OUT, "RENAME": rename}
    exec(compile(src, str(path), "exec"), ns)
    for n in rename.values():
        crop(OUT / f"{n}.png")


if __name__ == "__main__":
    circular()
    linear_overview()
    phylogeny()
    comparative()
    print("\n".join(sorted(p.name for p in OUT.glob("*.png"))))
