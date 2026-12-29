"""Todas as figuras do manuscrito (sem títulos e rodapés internos), com os GenBank atuais em 2026-12-24.

Junta os scripts de 20261203 (mapas, organização, comparativas) e 20261204 (árvores). Não altera figures/ nem os GenBank.
Executar antes coverage.py (TRACKS_DIR=maps_tracks_20261224), run_run5.sh e comparative_run5.py. Raiz do mitogenome_pipeline:
    /home/thiagomafra/bin/anaconda3/envs/mitocurator/bin/python manuscript/20261224/scripts/make_figures.py [mapas|resto]
"""
import os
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
NEW = ROOT / "manuscript" / "20261224"
OUT = NEW / "figures"
OUT.mkdir(parents=True, exist_ok=True)
os.environ["TRACKS_DIR"] = "maps_tracks_20261224"
sys.path.insert(0, str(FIG))
import draw_maps as dm  # noqa: E402
import draw_tracks as dt  # noqa: E402
Image.MAX_IMAGE_PIXELS = None
# paleta para daltonismo, a mesma da Figura 2 (figures/circos_20261224/cvd.py)
dm.COLORS.update({"I": "#0072B2", "III": "#F0E442", "IV": "#D55E00", "ATP": "#56B4E9", "rRNA": "#CC79A7", "tRNA": "#4d4d4d"})


def crop(path, pad=20):
    im = Image.open(path).convert("RGB")
    box = ImageChops.difference(im, Image.new("RGB", im.size, "white")).getbbox()
    box = (max(box[0] - pad, 0), max(box[1] - pad, 0), min(box[2] + pad, im.width), min(box[3] + pad, im.height))
    im.crop(box).save(path, dpi=(300, 300))


def circular():
    samples = sorted(dm.CIRCULAR, key=lambda s: (s == "164", s))  # 164 por último: fechada, mas não completa
    loaded = {s: dm.load(s, "en") for s in samples}
    stats = [dt.windows(str(loaded[s][0].seq).upper()) for s in samples]
    import math
    import numpy as np
    max_dev = max(np.abs(gc - np.mean(gc)).max() for _, gc, _ in stats)
    scale = {"gc": math.ceil(max_dev * 20 + 0.2) / 20,
             "skew": math.ceil(max(np.abs(k).max() for _, _, k in stats) * 10) / 10}
    for s in samples:
        rec, feats, _ = loaded[s]
        fig = dt.draw(s, rec, feats, scale)
        for t in list(fig.texts):
            t.remove()
        full = OUT / f"FigS{7 + samples.index(s)}_map_{s}.png"
        fig.savefig(full, dpi=300)
        crop(full)
        plt.close(fig)
        d = dt.depth_of(s, len(rec))[0]
        print(full.name, "escalas", scale, "mediana", np.median(d), "máximo", d.max(), "mínimo", d.min())


def concentric():
    """Figura 2: anéis concêntricos (figures/circos_20261224/draw_concentric.py, formato do manuscrito)."""
    import subprocess
    out = OUT / "Fig2_circular_comparison.png"
    subprocess.run([sys.executable, str(FIG / "circos_20261224/draw_concentric.py"), str(out)], check=True, cwd=ROOT)
    crop(out)


def linear_overview():
    order = ["079", "230", "211", "284", "322", "269", "164", "348", "341", "342", "355", "283A", "283B"]  # dois contigs por último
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
                ax.text((a + b) / 2, y, gene, ha="center", va="center", fontsize=5.6, color="#191919" if cat in ("III", "ATP") else "white", zorder=3)
        organism = rec.annotations["organism"]
        label = names.get(s, f"{organism} ({s.lstrip('0') if s != '079' else '79'})")
        ax.text(-1800, y, label, ha="right", va="center", fontsize=8.5, style="italic")
        ax.text(len(rec) - off + 250, y, f"{len(rec):,} bp{' (circular)' if circ else ''}{'*' if s == '164' else ''}",
                ha="left", va="center", fontsize=7.8, fontweight="bold" if circ else "normal")
    ax.set_xlim(-1750, 21700)
    ax.set_ylim(-len(order) + 0.4, 0.7)
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.set_xticks(range(0, 18001, 2000), [str(v // 1000) for v in range(0, 18001, 2000)])
    ax.set_xlabel("position relative to the 5' end of rrnS (kb); block B has no rrnS and is drawn from its own first base\n"
                  "* circular closure supported, but repeat copy number undetermined (not a complete genome)")
    handles = [Patch(color=dm.COLORS[c], label=dm.TEXT["en"][c]) for c in dm.COLORS if c in present and c != "misc"]
    handles.append(Patch(fc="white", ec="#191919", label="second ND6-like ORF (not annotated as CDS)"))
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.45, -0.11), ncol=4, frameon=False, fontsize=8)
    fig.subplots_adjust(left=0.22, right=0.99, top=0.99, bottom=0.17)
    fig.savefig(OUT / "Fig3_gene_organization.png", dpi=300)
    plt.close(fig)
    crop(OUT / "Fig3_gene_organization.png")


TREES = {"aa_pmsf_best": "Fig7_phylogeny_aa_pmsf", "nt12_best": "FigS4_tree_nt12",
         "aa_best": "FigS5_tree_aa", "nt": "FigS6_tree_nt"}


def phylogeny():
    """plot_tree.py em formato de página (10 x 14,3 pol.), sem títulos, rodapés e painel de AT."""
    path = FIG / "phylogeny" / "plot_tree.py"
    src = path.read_text()
    start = src.index("    for c in leaves:\n        t = c.name\n        bx.plot(")
    end = src.index('    for ext in ("svg", "pdf", "png"):')
    src = src[:start] + src[end:]
    for old, new in (("height = 11 * max(1, n / 38)", "height = 14.3"),
                     ("figsize=(13, height)", "figsize=(10, height)"),
                     ("fig.add_axes([0.02, box[0], 0.76, box[1]])", "fig.add_axes([0.005, 0.012, 0.99, 0.988])"),
                     ("    bx = fig.add_axes([0.82, box[0], 0.15, box[1]], sharey=ax)\n", ""),
                     ("xmax * 1.86", "xmax * 1.95"),
                     ('fig.savefig(OUT / f"tree_{prefix}.{ext}", dpi=300)', 'fig.savefig(NEW / f"tree_{prefix}.{ext}", dpi=300)'),
                     ('open(OUT / f"support_{prefix}.tsv", "w")', 'open("/dev/null", "w")'),
                     ('("svg", "pdf", "png")', '("png",)')):
        assert src.count(old) == 1, old
        src = src.replace(old, new)
    os.environ["RUN"] = "run5"
    ns = {"__file__": str(path), "__name__": "tree", "NEW": OUT}
    exec(compile(src, str(path), "exec"), ns)
    for prefix, name in TREES.items():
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
    old = "HERE = Path(__file__).resolve().parent\n"
    assert src.count(old) == 1
    src = src.replace(old, "HERE = TABLES\n")
    src = re.sub(r"def save\(fig, name, title, note\):.*?plt\.close\(fig\)\n", lambda m: new_save, src, flags=re.S)
    rename = {"fig1_pairwise_identity": "Fig4_pairwise_identity", "fig4_composition": "Fig5_composition",
              "fig2_gene_variability": "Fig6_gene_variability", "fig3_dnds": "FigS3_dnds",
              "fig5_codon_usage": "FigS2_codon_usage", "fig6_start_stop_codons": "FigS1_start_stop"}
    ns = {"__file__": str(path), "__name__": "comp", "NEW": OUT, "RENAME": rename, "TABLES": NEW / "comparative"}
    exec(compile(src, str(path), "exec"), ns)
    for n in rename.values():
        crop(OUT / f"{n}.png")


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "tudo"
    if part in ("tudo", "mapas"):
        circular()
        concentric()
        linear_overview()
    if part in ("tudo", "resto"):
        phylogeny()
        comparative()
    print("\n".join(sorted(p.name for p in OUT.glob("*.png"))))
