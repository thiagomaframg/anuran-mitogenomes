"""Figuras da versão 2026-12-04: só mudam as árvores (run4, 92 táxons) e o ω (topologia nova).

As demais são copiadas de manuscript/20261203/figures, sem alteração. Não altera nada em figures/ nem em 20261203.
Executar antes comparative_run4.py. Uso (raiz do mitogenome_pipeline):
    /home/thiagomafra/bin/anaconda3/envs/mitocurator/bin/python manuscript/20261204/scripts/make_figures.py
"""
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image, ImageChops

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[3]
FIG = ROOT / "figures"
NEW = ROOT / "manuscript" / "20261204"
OUT = NEW / "figures"
OUT.mkdir(parents=True, exist_ok=True)
Image.MAX_IMAGE_PIXELS = None
TREES = {"aa_pmsf_best": "Fig4_phylogeny_aa_pmsf", "nt12_best": "FigS_tree_nt12",
         "aa_best": "FigS_tree_aa", "nt": "FigS_tree_nt"}


def crop(path, pad=20):
    im = Image.open(path).convert("RGB")
    box = ImageChops.difference(im, Image.new("RGB", im.size, "white")).getbbox()
    box = (max(box[0] - pad, 0), max(box[1] - pad, 0), min(box[2] + pad, im.width), min(box[3] + pad, im.height))
    im.crop(box).save(path, dpi=(300, 300))


def unchanged():
    redone = set(TREES.values()) | {"FigS_dnds", "Fig4_phylogeny_nt12"}
    for p in (ROOT / "manuscript" / "20261203" / "figures").glob("*.png"):
        if p.stem not in redone:
            shutil.copy2(p, OUT / p.name)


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
    os.environ["RUN"] = "run4"
    ns = {"__file__": str(path), "__name__": "tree", "NEW": OUT}
    exec(compile(src, str(path), "exec"), ns)
    for prefix, name in TREES.items():
        ns["draw"](prefix)
        (OUT / f"tree_{prefix}.png").replace(OUT / f"{name}.png")
        crop(OUT / f"{name}.png")


def dnds():
    path = FIG / "comparative" / "plot.py"
    src = path.read_text()
    old = "HERE = Path(__file__).resolve().parent\n"
    assert src.count(old) == 1
    src = src.replace(old, "HERE = TABLES\n")
    save = '''def save(fig, name, title, note):
    if name == "fig3_dnds":
        fig.savefig(NEW / "FigS_dnds.png", dpi=300)
    plt.close(fig)
'''
    src, n = re.subn(r"def save\(fig, name, title, note\):.*?plt\.close\(fig\)\n", lambda m: save, src, flags=re.S)
    assert n == 1
    ns = {"__file__": str(path), "__name__": "comp", "NEW": OUT, "TABLES": NEW / "comparative"}
    exec(compile(src, str(path), "exec"), ns)
    crop(OUT / "FigS_dnds.png")


if __name__ == "__main__":
    unchanged()
    phylogeny()
    dnds()
    print("\n".join(sorted(p.name for p in OUT.glob("*.png"))))
