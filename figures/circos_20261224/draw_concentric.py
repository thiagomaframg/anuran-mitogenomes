"""Versão 2: seis genomas em anéis concêntricos alinhados pelo início do rrnS, com a identidade de cada gene entre anéis vizinhos.
Usa os dados já conferidos em draw_circos.py. Uso (raiz, conda mitocurator): python figures/circos_20261224/draw_concentric.py [saida.png]
Com saida.png: formato do manuscrito (letras maiores, sem o rodapé, que vai na legenda)."""
import sys
import numpy as np
import draw_circos as D
from draw_circos import plt, COL, CPX, RAMP, ORDER, L, feat, rec, dm, OUT, Patch, ScalarMappable
K = 270 / max(L.values()); H, STEP = .056, .137
R1 = {s: 1.0 - i * STEP for i, s in enumerate(ORDER)}
ang = lambda p: np.radians(np.asarray(p, float) * K); xy = lambda t, r: (r * np.sin(t), r * np.cos(t))
MS = len(sys.argv) > 1; fig, ax = plt.subplots(figsize=(8, 8.9) if MS else (11.5, 12.6)); ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-1.16, 1.16); ax.set_ylim(*((-1.45, 1.13) if MS else (-1.42, 1.13)))
for A, B in zip(ORDER, ORDER[1:]):
    r0, r1 = R1[A] - H - .006, R1[B] + .006
    for g in D.RR + D.PCG:
        a0, a1, b0, b1 = (int(v) for x in (feat[A][g], feat[B][g]) for v in (x.location.start, x.location.end)); u = np.linspace(0, 1, 30)
        e = [xy(ang(a0 + (b0 - a0) * u), r0 + (r1 - r0) * u), xy(ang(np.linspace(b0, b1, 40)), r1),
             xy(ang(b1 + (a1 - b1) * u), r1 + (r0 - r1) * u), xy(ang(np.linspace(a1, a0, 40)), r0)]
        ax.fill(np.concatenate([x[0] for x in e]), np.concatenate([x[1] for x in e]), color=D.cm(D.nm(D.ID[A, B, g])), lw=0)
for s in ORDER:
    r = R1[s]; m = r - H / 2; n = L[s]; ax.plot(*xy(ang(np.linspace(0, n, 500)), m), color="#8a8a8a", lw=1.1, zorder=2)
    for g, f in feat[s].items():
        a, b, st = int(f.location.start), int(f.location.end), f.location.strand
        if f.type == "tRNA":
            p = np.linspace(a, b, 8); lo, hi = (m, r) if st > 0 else (r - H, m); q = np.r_[p, p[::-1]]; ax.fill(*xy(ang(q), np.r_[np.full(8, lo), np.full(8, hi)]), color=COL["tRNA"], lw=0, zorder=3); continue
        h = min(140, (b - a) * .45); p = np.linspace(a, b - h, 50) if st > 0 else np.linspace(b, a + h, 50); tip = b if st > 0 else a
        ax.fill(*xy(ang(np.r_[p, tip, p[::-1]]), np.r_[np.full(50, r), m, np.full(50, r - H)]), fc=COL[CPX[g]], ec=dm.INK, lw=.9, zorder=4)
        if s == ORDER[0]:
            deg = (a + b) / 2 * K; fl = deg > 180; X, Y = xy(ang((a + b) / 2), 1.022)
            ax.text(X, Y, g, fontsize=9, ha="right" if fl else "left", va="center", rotation=(270 - deg) if fl else (90 - deg), rotation_mode="anchor", color=dm.INK)
    c0, c1 = int(feat[s]["CYTB"].location.end), int(feat[s]["trnL1"].location.start); c = (c0 + c1) / 2
    X, Y = xy(ang(c), m); ax.text(X, Y, f"{c1 - c0:,}", fontsize=7.5, color=dm.INK, ha="center", va="center", rotation=180 - c * K, zorder=6, bbox=dict(fc="white", ec="none", pad=.8))
    ax.text(-.035, m + (.018 if MS else .011), rec[s].annotations["organism"] + ("*" if s == "164" else ""), ha="right", va="center", fontsize=10.5, style="italic", weight="bold", color=dm.INK)
    ax.text(-.035, m - (.026 if MS else .021), f"sample {s} · {n:,} bp", ha="right", va="center", fontsize=8.3, color=dm.MUTED)
hs = [Patch(color=COL[k], label=l) for k, l in (("I", "Complex I (NADH dehydrogenase)"), ("III", "Complex III (cytochrome b)"), ("IV", "Complex IV (cytochrome c oxidase)"), ("ATP", "ATP synthase"), ("rRNA", "rRNA"), ("tRNA", "tRNA (outer half: + strand; inner half: − strand)"))]
ax.legend(handles=hs, loc="upper left", bbox_to_anchor=(-1.14, -1.12), bbox_transform=ax.transData, frameon=False, fontsize=9)
cax = ax.inset_axes([.36, -1.24, .72, .03], transform=ax.transData); cb = fig.colorbar(ScalarMappable(D.nm, D.cm), cax=cax, orientation="horizontal"); cb.outline.set_visible(False); cb.ax.tick_params(labelsize=8.5, length=2)
cax.set_title("Nucleotide identity of each gene" + ("\n" if MS else " ") + "between adjacent rings (%)", fontsize=9)
if not MS: fig.text(.5, .012, "All genomes start at the first base of rrnS (12S) and share one length scale; circular molecules are drawn open. Arrows: gene orientation.\n"
         "Numbers: non-coding segment between CYTB and trnL1 (bp). * Circular closure supported, but repeat copy number undetermined (not a complete genome).", ha="center", fontsize=8, color=dm.MUTED)
fig.subplots_adjust(0, 0 if MS else .045, 1, 1)
if MS: fig.savefig(sys.argv[1], dpi=300, facecolor="white"); sys.exit()
for e in ("png", "pdf", "svg"): fig.savefig(OUT / f"circos_v2_concentrico_cvd.{e}", dpi=250, facecolor="white")
