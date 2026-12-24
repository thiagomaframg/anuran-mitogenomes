"""Figura no estilo Circos com as seis sequências circulares. Só lê GenBank atuais, alinhamentos e profundidade.
Uso (raiz, conda mitocurator): python figures/circos_20261224/draw_circos.py"""
import csv, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.patches import PathPatch, Patch
from matplotlib.path import Path as MP
from Bio import SeqIO
ROOT = Path(__file__).resolve().parents[2]; OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "figures")); import draw_maps as dm
# Paleta para daltonismo, derivada da Okabe-Ito e conferida em cvd.py (menor separação simulada 9,6; a dos mapas chega a 1,3)
COL = {"I": "#0072B2", "III": "#F0E442", "IV": "#D55E00", "ATP": "#56B4E9", "rRNA": "#CC79A7", "tRNA": "#4d4d4d"}
RAMP = ["#edf1f3", "#8fa3ae", "#0f2a3a"]   # identidade: um só matiz, claro -> escuro
plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
ORDER = ["079", "269", "164", "341", "342", "355"]   # ordem da árvore: Hylidae, depois Microhylidae
PCG = "ND1 ND2 COX1 COX2 ATP8 ATP6 COX3 ND3 ND4L ND4 ND5 ND6 CYTB".split(); RR = ["rrnS", "rrnL"]
CPX = {g: "I" if g.startswith("ND") else "IV" if g.startswith("COX") else "ATP" if g.startswith("ATP") else "III" if g == "CYTB" else "rRNA" for g in PCG + RR}
cur = {r["sample"]: ROOT / r["current_file"] for r in csv.DictReader(open(ROOT / "curated_versions/CURRENT_VERSIONS.tsv"), delimiter="\t")}
rec = {s: SeqIO.read(cur[s], "genbank") for s in ORDER}
assert all(r.annotations["topology"] == "circular" for r in rec.values())
feat = {s: {f.qualifiers["gene"][0]: f for f in rec[s].features if f.type in ("CDS", "rRNA", "tRNA")} for s in ORDER}
assert all(len(feat[s]) == 37 for s in ORDER)
def aln(p): return {r.id.rsplit("_", 1)[1]: str(r.seq).upper() for r in SeqIO.parse(p, "fasta")}
G = ROOT / "figures/phylogeny/run1_20261224/genes"; NT = {}
for g in PCG:
    a = aln(G / f"{g}.aa.aln.fasta"); NT[g] = {}
    for s in ORDER:
        c = str(feat[s][g].extract(rec[s].seq)).upper(); k = 0; o = []
        for x in a[s]:
            if x == "-": o.append("---")
            else: o.append(c[k:k + 3]); k += 3
        assert 0 <= len(c) - k <= 3; NT[g][s] = "".join(o)
for g in RR: NT[g] = aln(G / f"{g}.nt.aln.fasta")
def ident(x, y):
    p = [(a, b) for a, b in zip(x, y) if a in "ACGT" and b in "ACGT"]
    return sum(a == b for a, b in p), len(p)
# ---- conferência contra a tabela do artigo
tab = {frozenset((r["sample_a"].zfill(3), r["sample_b"].zfill(3))): r for r in csv.DictReader(open(ROOT / "manuscript/20261224/comparative/tables/pairwise_identity.tsv"), delimiter="\t")}
pairs = [(ORDER[i], ORDER[(i + 1) % 6]) for i in range(6)]; rows = []
for a, b in pairs:
    v = {g: ident(NT[g][a], NT[g][b]) for g in RR + PCG}; m, n = map(sum, zip(*v.values())); t = tab[frozenset((a, b))]
    assert n == int(t["nt_sites"]) and abs(100 * m / n - float(t["nt_identity_pct"])) < 0.006, (a, b, 100 * m / n, n, t)
    rows += [(a, b, g, round(100 * x / y, 2), y) for g, (x, y) in v.items()]
with open(OUT / "identity_links.tsv", "w") as fh:
    print("sample_a", "sample_b", "gene", "nt_identity_pct", "sites", sep="\t", file=fh)
    for r in rows: print(*r, sep="\t", file=fh)
ID = {(a, b, g): v for a, b, g, v, _ in rows}
# ---- geometria (graus horários a partir do topo)
GAP = 5.0; L = {s: len(rec[s]) for s in ORDER}; K = (360 - 6 * GAP) / sum(L.values()); T0 = {}; x = GAP / 2
for s in ORDER: T0[s] = x; x += L[s] * K + GAP
ang = lambda s, p: np.radians(T0[s] + np.asarray(p, float) * K)
xy = lambda t, r: (r * np.sin(t), r * np.cos(t))
fig, ax = plt.subplots(figsize=(12, 12.9)); ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.5, 1.27)
def band(s, a, b, r0, r1, **k):
    n = max(2, int((b - a) / 40)); t = ang(s, np.linspace(a, b, n)); X, Y = xy(t, r1); U, V = xy(t[::-1], r0)
    ax.fill(np.r_[X, U], np.r_[Y, V], lw=0, **k)
def arrow(s, a, b, r0, r1, strand, color):
    h = min(150, (b - a) * .5); m = (r0 + r1) / 2; body = np.linspace(a, b - h, 40) if strand > 0 else np.linspace(a + h, b, 40)
    tip = b if strand > 0 else a
    P = [(p, r1) for p in body] + ([(tip, m)] if strand > 0 else []) + [(p, r0) for p in body[::-1]] + ([(tip, m)] if strand < 0 else [])
    q = [xy(ang(s, p), r) for p, r in P]; ax.fill(*zip(*q), color=color, lw=0)
R = dict(gp=(.955, 1.0), gm=(.905, .95), gc=(.80, .885), dp=(.70, .78)); LINK = .685
W, S = 200, 20
for s in ORDER:
    n = L[s]; q = np.frombuffer(str(rec[s].seq).upper().encode(), "S1"); pos = np.arange(0, n + 1, S)
    gc = np.isin(q, [b"G", b"C"]).astype(float); ok = np.isin(q, [b"A", b"C", b"G", b"T"]).astype(float)
    def win(v): c = np.r_[0, np.cumsum(np.r_[v[-W:], v, v[:W]])]; i = pos + W; return c[i + W // 2] - c[i - W // 2]
    f = win(gc) / win(ok); mean = gc.sum() / ok.sum(); r0, r1 = R["gc"]; mid = (r0 + r1) / 2; hw = (r1 - r0) / 2
    r = mid + hw * np.clip((f - mean) / .30, -1, 1); t = ang(s, np.minimum(pos, n))
    band(s, 0, n, r0, r1, color="#f6f6f4"); X, Y = xy(t, r); U, V = xy(t[::-1], mid); ax.fill(np.r_[X, U], np.r_[Y, V], color="#444444", lw=0)
    d = np.array([[int(v) for v in l.split("\t")[1:3]] for l in open(ROOT / f"figures/maps_tracks_20261224/depth/{s}_depth.tsv").read().splitlines()[1:]])
    assert len(d) == n; med = np.median(d[:, 0]); r0, r1 = R["dp"]; band(s, 0, n, r0, r1, color="#f6f6f4")
    p = np.arange(0, n, 10); t = ang(s, p); z = np.minimum(d[p, 0] / med, 3) / 3; X, Y = xy(t, r0 + (r1 - r0) * z); U, V = xy(t[::-1], r0)
    ax.fill(np.r_[X, U], np.r_[Y, V], color="#a3a3a3", lw=0); t = ang(s, np.linspace(0, n, 200)); ax.plot(*xy(t, r0 + (r1 - r0) / 3), color=dm.INK, lw=.5, ls=(0, (3, 2)))
    print(s, n, "mediana", med, "máximo", d[:, 0].max())
    ax.plot(*xy(t, .9525), color=dm.LINE, lw=1)
    for g, ft in feat[s].items():
        a, b, st = int(ft.location.start), int(ft.location.end), ft.location.strand; rr = R["gp"] if st > 0 else R["gm"]
        if ft.type == "tRNA": band(s, a, b, *rr, color=COL["tRNA"]); continue
        arrow(s, a, b, *rr, st, COL[CPX[g]])
        c = (a + b) / 2; deg = (T0[s] + c * K) % 360; fl = deg > 180
        X, Y = xy(ang(s, c), 1.055); ax.text(X, Y, g, fontsize=6.6, color=dm.INK, ha="right" if fl else "left", va="center", rotation=(270 - deg) if fl else (90 - deg), rotation_mode="anchor")
    ax.plot(*xy(t, 1.02), color="#777777", lw=.7)
    for k in range(0, n + 1, 1000):
        ax.plot(*zip(xy(ang(s, k), 1.02), xy(ang(s, k), 1.034 if k % 5000 else 1.045)), color="#777777", lw=.6)
        if k % 5000 == 0 and k: pass
    m = T0[s] + n * K / 2; low = 90 < m < 270; name = rec[s].annotations["organism"]; star = "*" if s == "164" else ""
    rot = 180 - m if low else -m
    for dr, txt, kw in ((0, name + star, dict(style="italic", weight="bold", fontsize=11.5)), (1, f"sample {s} · {n:,} bp", dict(fontsize=8.5, color=dm.MUTED))):
        r = 1.185 + (dr * .042 if low else (.042 - dr * .042)); X, Y = xy(np.radians(m), r); ax.text(X, Y, txt, rotation=rot, ha="center", va="center", **kw)
# ---- fitas
cm = LinearSegmentedColormap.from_list("id", RAMP); vals = [r[3] for r in rows]; lo, hi = 5 * np.floor(min(vals) / 5), 5 * np.ceil(max(vals) / 5); nm = Normalize(lo, hi)
for (a, b, g), v in sorted(ID.items(), key=lambda k: k[1]):
    A, B = feat[a][g].location, feat[b][g].location
    a0, a1, b0, b1 = ang(a, A.start), ang(a, A.end), ang(b, B.start), ang(b, B.end); C = MP.CURVE4; V = [xy(a0, LINK)]; cod = [MP.MOVETO]
    def arc(u, v_):
        for t in np.linspace(u, v_, 12)[1:]: V.append(xy(t, LINK)); cod.append(MP.LINETO)
    def curve(u, v_):
        V.extend([xy(u, LINK * .42), xy(v_, LINK * .42), xy(v_, LINK)]); cod.extend([C] * 3)
    arc(a0, a1); curve(a1, b1); arc(b1, b0); curve(b0, a0)
    ax.add_patch(PathPatch(MP(V, cod), fc=cm(nm(v)), ec="white", lw=.35, alpha=.82))
hs = [Patch(color=COL[k], label=l) for k, l in (("I", "Complex I (NADH dehydrogenase)"), ("III", "Complex III (cytochrome b)"), ("IV", "Complex IV (cytochrome c oxidase)"), ("ATP", "ATP synthase"), ("rRNA", "rRNA"), ("tRNA", "tRNA"))]
hs += [Patch(color="#444444", label="GC content (out: above mean; ±30 points)"), Patch(color="#a3a3a3", label="Read depth (0–3× the median; dashed: median)")]
ax.legend(handles=hs, loc="upper left", bbox_to_anchor=(-1.27, -1.255), bbox_transform=ax.transData, ncol=2, frameon=False, fontsize=8.5, columnspacing=1.6)
cax = ax.inset_axes([.52, -1.345, .62, .028], transform=ax.transData); cb = fig.colorbar(ScalarMappable(nm, cm), cax=cax, orientation="horizontal"); cb.outline.set_visible(False)
cb.ax.tick_params(labelsize=8, length=2); cax.set_title("Nucleotide identity of each gene between neighbouring genomes (%)", fontsize=8.5)
fig.text(.5, .012, "Each circular sequence is cut at the first base of rrnS (12S) for display. Ticks every 1 kb.\n* Circular closure supported, but repeat copy number undetermined (not a complete genome); its depth peak is cut at 3× the median.", ha="center", fontsize=8, color=dm.MUTED)
fig.subplots_adjust(0, .04, 1, 1)
for e in ("png", "pdf", "svg"): fig.savefig(OUT / f"circos_v1_setores_cvd.{e}", dpi=250, facecolor="white")
print("identidade", min(vals), max(vals), "escala", lo, hi)
