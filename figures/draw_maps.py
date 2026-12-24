#!/usr/bin/env python
"""Mapas gênicos dos mitogenomas, a partir dos GenBank de CURRENT_VERSIONS.tsv.

Uso (na raiz do mitogenome_pipeline):
    python figures/draw_maps.py --out figures/prototipos 341 269

Só são desenhadas as features CDS, rRNA, tRNA e misc_feature anotadas no GenBank.
Os arquivos de entrada são apenas lidos; o sha256 é conferido antes.
"""
import argparse
import csv
import hashlib
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Polygon
from Bio import SeqIO

ROOT = Path(__file__).resolve().parent.parent
VERSIONS = ROOT / "curated_versions" / "CURRENT_VERSIONS.tsv"

# Circular somente onde a junção é sustentada por reads (e o GenBank declara).
# 164: fechamento sustentado dos dois lados da repetição, mas número de cópias não determinado (não é completa).
CIRCULAR = {"079", "164", "269", "341", "342", "355"}

COLORS = {
    "I": "#257de0",
    "III": "#f2a600",
    "IV": "#f47230",
    "ATP": "#00b894",
    "rRNA": "#6a4ce2",
    "tRNA": "#9a9a9a",
    "misc": "#ffffff",
}
INK, MUTED, LINE = "#191919", "#666666", "#b5b5b5"

TEXT = {
    "pt": {
        "I": "Complexo I (NADH desidrogenase)",
        "III": "Complexo III (citocromo b)",
        "IV": "Complexo IV (citocromo c oxidase)",
        "ATP": "ATP sintase",
        "rRNA": "rRNA",
        "tRNA": "tRNA",
        "misc": "misc_feature (não anotada como CDS)",
        "sample": "amostra {s}",
        "plus": "fita +",
        "minus": "fita −",
        "strand_circ": "Anel externo: fita + (sentido horário). Anel interno: fita − (anti-horário).",
        "gap": "Trechos sem bloco: sem feature anotada no GenBank.",
        "circ": "Junção circular sustentada por reads.",
        "lin": "Representação linear do arquivo; não afirma que a molécula é linear (topologia não resolvida).",
        "kb": "posição (kb)",
        "nd6like": "tipo ND6",
    },
    "en": {
        "I": "Complex I (NADH dehydrogenase)",
        "III": "Complex III (cytochrome b)",
        "IV": "Complex IV (cytochrome c oxidase)",
        "ATP": "ATP synthase",
        "rRNA": "rRNA",
        "tRNA": "tRNA",
        "misc": "misc_feature (not annotated as CDS)",
        "sample": "sample {s}",
        "plus": "+ strand",
        "minus": "− strand",
        "strand_circ": "Outer ring: + strand (clockwise). Inner ring: − strand (counterclockwise).",
        "gap": "Stretches without a block: no feature annotated in the GenBank record.",
        "circ": "Circular junction supported by reads.",
        "lin": "Linear representation of the file; it does not claim the molecule is linear (topology unresolved).",
        "kb": "position (kb)",
        "nd6like": "ND6-like",
    },
}

# Ressalvas escritas na própria figura (READMEs de curated_versions/).
CAVEATS = {
    "pt": {
        "164": "Fechamento sustentado por reads dos dois lados da repetição; número de cópias não determinado (~26 kb estimados): não é completa.",
        "211": "Parcial; número de cópias das repetições não determinado.",
        "230": "Parcial; número de cópias das repetições não determinado; cobertura baixa perto das pontas.",
        "284": "Parcial; tamanho não determinado (~18,7 kb estimados); junção em 16867|16868 montada à mão a partir de pares.",
        "322": "Parcial; lacuna na região controle sem read nem par que a cruze.",
        "348": "Parcial; número de cópias das repetições não determinado.",
        "283A": "Contig A de dois; ligação e ordem em relação ao contig B não demonstradas. Termina em repetição de 17 bp de cópias não determinadas.",
        "283B": "Contig B de dois; ligação e ordem em relação ao contig A não demonstradas.",
    },
    "en": {
        "164": "Circular closure supported by reads on both sides of the control-region repeat; repeat copy number undetermined (~26 kb estimated): not a complete genome.",
        "211": "Partial; repeat copy number undetermined.",
        "230": "Partial; repeat copy number undetermined; low read support near the ends.",
        "284": "Partial; total size undetermined (~18.7 kb estimated); junction at 16867|16868 joined manually from read pairs.",
        "322": "Partial; control-region gap not crossed by any read or read pair.",
        "348": "Partial; repeat copy number undetermined.",
        "283A": "Contig A of two; linkage and order relative to contig B not demonstrated. Ends in a 17-bp repeat of undetermined copy number.",
        "283B": "Contig B of two; linkage and order relative to contig A not demonstrated.",
    },
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "svg.fonttype": "none",
    "svg.hashsalt": "mitogenome-maps",
    "pdf.fonttype": 42,
})


def category(ftype, gene):
    if ftype in ("rRNA", "tRNA"):
        return ftype
    if ftype == "misc_feature":
        return "misc"
    if gene.startswith("ND"):
        return "I"
    if gene == "CYTB":
        return "III"
    if gene.startswith("COX"):
        return "IV"
    if gene.startswith("ATP"):
        return "ATP"
    raise ValueError(f"gene sem categoria: {gene}")


def load(sample, lang):
    with open(VERSIONS) as fh:
        rows = {r["sample"]: r for r in csv.DictReader(fh, delimiter="\t")}
    row = rows[sample]
    path = ROOT / row["current_file"]
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != row["sha256"]:
        raise SystemExit(f"{sample}: sha256 de {path} difere de CURRENT_VERSIONS.tsv")
    rec = SeqIO.read(path, "genbank")
    topology = rec.annotations.get("topology")
    expected = "circular" if sample in CIRCULAR else "linear"
    if topology != expected:
        raise SystemExit(f"{sample}: topologia no GenBank é {topology}, esperada {expected}")
    feats = []
    for f in rec.features:
        if f.type not in ("CDS", "rRNA", "tRNA", "misc_feature"):
            continue
        if len(f.location.parts) != 1:
            raise SystemExit(f"{sample}: feature em várias partes não tratada: {f.location}")
        gene = f.qualifiers.get("gene", ["misc"])[0]
        label = gene
        if gene == "rrnS":
            label = "rrnS (12S)"
        elif gene == "rrnL":
            label = "rrnL (16S)"
        elif f.type == "misc_feature":
            label = TEXT[lang]["nd6like"] if sample == "283B" else "misc"
        feats.append(dict(
            type=f.type, gene=gene, label=label, cat=category(f.type, gene),
            start=int(f.location.start), end=int(f.location.end), strand=f.location.strand,
        ))
    return rec, feats, row


def fmt_bp(n, lang):
    s = f"{n:,}"
    return (s.replace(",", ".") if lang == "pt" else s) + " bp"


def spread(positions, gap, lo=None, hi=None):
    """Afasta rótulos (já ordenados) mantendo cada grupo centrado no alvo."""
    clusters = [[p, 1] for p in positions]  # [centro, n]
    merged = True
    while merged:
        merged = False
        for i in range(len(clusters) - 1):
            (c1, n1), (c2, n2) = clusters[i], clusters[i + 1]
            if c2 - c1 < gap * (n1 + n2) / 2:
                clusters[i:i + 2] = [[(c1 * n1 + c2 * n2) / (n1 + n2), n1 + n2]]
                merged = True
                break
    out = []
    for c, n in clusters:
        first = c - gap * (n - 1) / 2
        if lo is not None:
            first = max(first, lo)
        if hi is not None:
            first = min(first, hi - gap * (n - 1))
        out.extend(first + gap * k for k in range(n))
    return out


def gid(prefix, f):
    strand = "p" if f["strand"] == 1 else "m"
    return f"{prefix}-{f['type']}-{f['gene']}-{f['start'] + 1}-{f['end']}-{strand}"


def legend(ax, feats, lang, **kw):
    present = {f["cat"] for f in feats}
    handles = [
        Patch(facecolor=COLORS[c], edgecolor=INK if c == "misc" else "none",
              linewidth=0.6, label=TEXT[lang][c])
        for c in COLORS if c in present
    ]
    ax.legend(handles=handles, frameon=False, fontsize=8, labelcolor=INK,
              handlelength=1.2, handleheight=1.0, **kw)


# ---------------------------------------------------------------- circular

def draw_circular(sample, rec, feats, lang):
    n = len(rec)
    t = TEXT[lang]
    fig = plt.figure(figsize=(8.6, 9.6))
    ax = fig.add_axes([0.0, 0.09, 1.0, 0.91])
    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(-1.5, 1.5)
    ax.set_aspect("equal")
    ax.axis("off")

    def xy(bp, r):
        a = 2 * math.pi * bp / n  # 0 no topo, sentido horário
        return r * math.sin(a), r * math.cos(a)

    r_plus, r_mid, r_minus = (1.005, 1.095), 1.0, (0.905, 0.995)

    circle = [xy(n * k / 720, r_mid) for k in range(720)]
    ax.add_patch(Polygon(circle, closed=True, fill=False, ec=LINE, lw=0.9,
                         zorder=1, gid="backbone"))

    for f in feats:
        r0, r1 = r_plus if f["strand"] == 1 else r_minus
        s, e = f["start"], f["end"]
        head = min(0.5 * (e - s), n * 0.006)
        if f["strand"] == 1:
            base, tip = e - head, e
            body = (s, base)
        else:
            base, tip = s + head, s
            body = (base, e)
        k = max(2, int((body[1] - body[0]) / n * 720) + 2)
        arc = [body[0] + (body[1] - body[0]) * i / (k - 1) for i in range(k)]
        rm = (r0 + r1) / 2
        if f["strand"] == 1:
            pts = [xy(b, r1) for b in arc] + [xy(tip, rm)] + [xy(b, r0) for b in arc[::-1]]
        else:
            pts = [xy(tip, rm)] + [xy(b, r1) for b in arc] + [xy(b, r0) for b in arc[::-1]]
        ax.add_patch(Polygon(pts, closed=True, fc=COLORS[f["cat"]],
                             ec=INK if f["cat"] == "misc" else "white",
                             lw=0.35, zorder=3, gid=gid("feat", f)))

    # Rótulos radiais, com linha-guia.
    ordered = sorted(feats, key=lambda f: f["start"] + f["end"])
    mids = [(f["start"] + f["end"]) / 2 / n * 360 for f in ordered]
    placed = spread(mids, 3.4)
    for f, mid, ang in zip(ordered, mids, placed):
        outer = r_plus[1] if f["strand"] == 1 else r_minus[1]
        p0 = xy(mid / 360 * n, outer + 0.004)
        p1 = xy(mid / 360 * n, 1.125)
        p2 = xy(ang / 360 * n, 1.17)
        ax.plot(*zip(p0, p1, p2), color=LINE, lw=0.5, zorder=2)
        tx, ty = xy(ang / 360 * n, 1.182)
        a = ang % 360
        right = a < 180
        ax.text(tx, ty, f["label"], fontsize=7.4, color=INK,
                rotation=(90 - a) if right else (270 - a), rotation_mode="anchor",
                ha="left" if right else "right", va="center")

    # Escala interna, a partir da posição 1.
    r_scale = 0.855
    ax.add_patch(Polygon([xy(n * k / 720, r_scale) for k in range(720)], closed=True,
                         fill=False, ec=MUTED, lw=0.6))
    for bp in range(0, n, 500):
        major = bp % 1000 == 0
        ax.plot(*zip(xy(bp, r_scale), xy(bp, r_scale - (0.028 if major else 0.014))),
                color=MUTED, lw=0.6)
        too_close = n - bp < 700
        if major and bp % 2000 == 0 and not too_close:
            label = "1" if bp == 0 else f"{bp // 1000} kb"
            x, y = xy(bp, r_scale - 0.075)
            ax.text(x, y, label, fontsize=7, color=MUTED, ha="center", va="center")

    ax.text(0, 0.17, rec.annotations["organism"], fontsize=15, style="italic",
            color=INK, ha="center", va="center")
    ax.text(0, 0.055, t["sample"].format(s=sample), fontsize=9.5, color=MUTED,
            ha="center", va="center")
    ax.text(0, -0.065, fmt_bp(n, lang), fontsize=12, color=INK, ha="center", va="center")

    legend(ax, feats, lang, loc="lower center", bbox_to_anchor=(0.5, -0.035), ncol=3)
    notes = [CAVEATS[lang].get(sample, t["circ"]), t["strand_circ"], t["gap"]]
    for i, line in enumerate(notes):
        fig.text(0.5, 0.047 - 0.018 * i, line, fontsize=7.4, color=MUTED, ha="center")
    return fig


# ---------------------------------------------------------------- linear

BP_PER_INCH = 1500  # mesma escala em todos os mapas lineares


def draw_linear(sample, rec, feats, lang):
    n = len(rec)
    t = TEXT[lang]
    margin_l, margin_r = 0.75, 0.35
    map_w = n / BP_PER_INCH
    fig_w = max(map_w + margin_l + margin_r, 8.6)
    fig_h = 4.35
    fig = plt.figure(figsize=(fig_w, fig_h))
    # Eixo em polegadas: x do mapa = bp / BP_PER_INCH.
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, fig_w)
    ax.set_ylim(0, fig_h)
    ax.axis("off")

    def x(bp):
        return margin_l + bp / BP_PER_INCH

    y0, h = 2.62, 0.25
    y_plus, y_minus = (y0 + 0.012, y0 + h), (y0 - h, y0 - 0.012)

    ax.add_patch(Polygon([(x(0), y0), (x(n), y0)], closed=False, fill=False,
                         ec=MUTED, lw=0.9, zorder=1, gid="backbone"))
    for bp in (0, n):
        ax.plot([x(bp)] * 2, [y0 - 0.1, y0 + 0.1], color=MUTED, lw=1.0, zorder=1)

    for f in feats:
        lo, hi = y_plus if f["strand"] == 1 else y_minus
        s, e = x(f["start"]), x(f["end"])
        head = min(0.5 * (e - s), 0.07)
        ym = (lo + hi) / 2
        if f["strand"] == 1:
            pts = [(s, lo), (s, hi), (e - head, hi), (e, ym), (e - head, lo)]
        else:
            pts = [(s, ym), (s + head, hi), (e, hi), (e, lo), (s + head, lo)]
        ax.add_patch(Polygon(pts, closed=True, fc=COLORS[f["cat"]],
                             ec=INK if f["cat"] == "misc" else "white",
                             lw=0.35, zorder=3, gid=gid("feat", f)))

    # Rótulos verticais: fita + acima, fita − abaixo.
    for strand, edge, elbow, text_y, va in (
        (1, y_plus[1], y_plus[1] + 0.07, y_plus[1] + 0.2, "bottom"),
        (-1, y_minus[0], y_minus[0] - 0.07, y_minus[0] - 0.2, "top"),
    ):
        group = sorted((f for f in feats if f["strand"] == strand),
                       key=lambda f: f["start"] + f["end"])
        mids = [x((f["start"] + f["end"]) / 2) for f in group]
        placed = spread(mids, 0.125, lo=x(0), hi=x(n) + 0.125)
        for f, mid, pos in zip(group, mids, placed):
            ax.plot([mid, mid, pos], [edge, elbow, text_y - 0.02 * strand],
                    color=LINE, lw=0.5, zorder=2)
            ax.text(pos, text_y, f["label"], rotation=90, fontsize=7.4, color=INK,
                    ha="center", va=va)

    ax.text(margin_l - 0.1, sum(y_plus) / 2, t["plus"], fontsize=8, color=MUTED,
            ha="right", va="center")
    ax.text(margin_l - 0.1, sum(y_minus) / 2, t["minus"], fontsize=8, color=MUTED,
            ha="right", va="center")

    # Escala.
    y_s = 1.45
    ax.plot([x(0), x(n)], [y_s, y_s], color=MUTED, lw=0.6)
    for bp in range(0, n + 1, 500):
        major = bp % 1000 == 0
        ax.plot([x(bp)] * 2, [y_s, y_s - (0.07 if major else 0.035)], color=MUTED, lw=0.6)
        if major and bp % 2000 == 0:
            ax.text(x(bp), y_s - 0.1, "1" if bp == 0 else str(bp // 1000),
                    fontsize=7, color=MUTED, ha="center", va="top")
    ax.text((x(0) + x(n)) / 2, y_s - 0.25, t["kb"], fontsize=7, color=MUTED,
            ha="center", va="top")

    title = ax.text(margin_l, fig_h - 0.28, rec.annotations["organism"], fontsize=14,
                    style="italic", color=INK, ha="left", va="center")
    fig.canvas.draw()
    right = title.get_window_extent().x1 / fig.dpi
    ax.text(right + 0.12, fig_h - 0.29,
            f"{t['sample'].format(s=sample)}  ·  {fmt_bp(n, lang)}",
            fontsize=10, color=MUTED, ha="left", va="center")

    legend(ax, feats, lang, loc="lower left", ncol=3,
           bbox_to_anchor=(margin_l - 0.08, 0.55), bbox_transform=ax.transData)
    notes = [t["lin"]]
    if sample in CAVEATS[lang]:
        notes.append(CAVEATS[lang][sample])
    notes.append(t["gap"])
    ax.text(margin_l, 0.50, "\n".join(notes), fontsize=7.4, color=MUTED,
            ha="left", va="top", linespacing=1.4)
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("samples", nargs="*", help="códigos (padrão: os 13 registros)")
    ap.add_argument("--out", default="figures/maps")
    ap.add_argument("--lang", choices=sorted(TEXT), default="pt")
    args = ap.parse_args()
    with open(VERSIONS) as fh:
        samples = args.samples or [r["sample"] for r in csv.DictReader(fh, delimiter="\t")]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    for sample in samples:
        rec, feats, row = load(sample, args.lang)
        circular = sample in CIRCULAR
        draw = draw_circular if circular else draw_linear
        fig = draw(sample, rec, feats, args.lang)
        species = rec.annotations["organism"].replace(" ", "_")
        stem = out / f"{sample}_{species}_{'circular' if circular else 'linear'}_{args.lang}"
        fig.savefig(f"{stem}.svg", metadata={"Date": None})
        fig.savefig(f"{stem}.pdf", metadata={"CreationDate": None})
        fig.savefig(f"{stem}.png", dpi=300)
        plt.close(fig)
        print(f"{sample}\t{len(rec)} bp\t{len(feats)} features\t{row['current_file']}\t{stem}")


if __name__ == "__main__":
    main()
