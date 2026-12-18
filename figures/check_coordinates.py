#!/usr/bin/env python
"""Confere os mapas: lê a geometria dos SVG, converte em bp e compara com o GenBank.

Uso (na raiz do mitogenome_pipeline):
    python figures/check_coordinates.py figures/prototipos

Para cada figura verifica: conjunto de features, início, fim (tolerância 0,5 bp),
fita (lado do eixo/anel) e sentido da seta. Sai com código 1 se algo divergir.
"""
import csv
import hashlib
import math
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

from Bio import SeqIO

ROOT = Path(__file__).resolve().parent.parent
NS = "{http://www.w3.org/2000/svg}"
TOL = 0.5


def vertices(group):
    d = group.find(f"{NS}path").get("d")
    nums = [float(v) for v in re.findall(r"-?\d+(?:\.\d+)?", d)]
    return list(zip(nums[::2], nums[1::2]))


def check(svg, rec):
    n = len(rec)
    circular = "_circular_" in svg.name
    groups = {g.get("id"): g for g in ET.parse(svg).iter(f"{NS}g") if g.get("id")}
    base = vertices(groups["backbone"])
    xs, ys = [p[0] for p in base], [p[1] for p in base]

    expected = {}
    for f in rec.features:
        if f.type in ("CDS", "rRNA", "tRNA", "misc_feature"):
            gene = f.qualifiers.get("gene", ["misc"])[0]
            strand = "p" if f.location.strand == 1 else "m"
            key = f"feat-{f.type}-{gene}-{int(f.location.start) + 1}-{int(f.location.end)}-{strand}"
            expected[key] = (f.type, gene, int(f.location.start), int(f.location.end), f.location.strand)
    drawn = {k for k in groups if k.startswith("feat-")}
    errors = [f"falta na figura: {k}" for k in set(expected) - drawn]
    errors += [f"sobra na figura: {k}" for k in drawn - set(expected)]

    rows = []
    for key in sorted(set(expected) & drawn, key=lambda k: expected[k][2]):
        ftype, gene, start, end, strand = expected[key]
        pts = vertices(groups[key])
        if pts[-1] == pts[0]:
            pts = pts[:-1]
        if circular:
            cx, cy = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
            radius = (max(xs) - min(xs)) / 2
            bps = [math.atan2(x - cx, cy - y) / (2 * math.pi) * n % n for x, y in pts]
            ref = bps[0]
            bps = [ref + ((b - ref + n / 2) % n - n / 2) for b in bps]
            side = 1 if sum(math.hypot(x - cx, y - cy) for x, y in pts) / len(pts) > radius else -1
        else:
            x0, x1 = min(xs), max(xs)
            bps = [(x - x0) / (x1 - x0) * n for x, _ in pts]
            side = 1 if sum(y for _, y in pts) / len(pts) < ys[0] else -1  # y do SVG cresce para baixo
        lo, hi = min(bps), max(bps)
        if circular and lo < -TOL:
            lo, hi = lo + n, hi + n
        # A ponta da seta é o único vértice na sua extremidade.
        n_lo = sum(abs(b - min(bps)) < TOL for b in bps)
        n_hi = sum(abs(b - max(bps)) < TOL for b in bps)
        arrow = 1 if n_hi < n_lo else -1 if n_lo < n_hi else 0
        ok = abs(lo - start) <= TOL and abs(hi - end) <= TOL and side == strand and arrow == strand
        if not ok:
            errors.append(f"{key}: figura {lo + 1:.1f}..{hi:.1f} lado {side} seta {arrow}")
        rows.append((ftype, gene, start + 1, end, "+" if strand == 1 else "-",
                     f"{lo + 1:.2f}", f"{hi:.2f}", "OK" if ok else "ERRO"))
    return rows, errors


def main():
    folder = Path(sys.argv[1])
    with open(ROOT / "curated_versions" / "CURRENT_VERSIONS.tsv") as fh:
        versions = {r["sample"]: r for r in csv.DictReader(fh, delimiter="\t")}
    failed = False
    report = folder / "coordinate_check.tsv"
    with open(report, "w", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow("sample genbank type gene start end strand figure_start figure_end status".split())
        for svg in sorted(folder.glob("*.svg")):
            sample = svg.name.split("_")[0]
            path = ROOT / versions[sample]["current_file"]
            if hashlib.sha256(path.read_bytes()).hexdigest() != versions[sample]["sha256"]:
                raise SystemExit(f"{sample}: sha256 difere de CURRENT_VERSIONS.tsv")
            rows, errors = check(svg, SeqIO.read(path, "genbank"))
            for r in rows:
                w.writerow([sample, versions[sample]["current_file"], *r])
            print(f"{svg.name}: {len(rows)} features, {len(errors)} divergências")
            for e in errors:
                print("   ", e)
            failed = failed or bool(errors) or not rows
    print(f"relatório: {report}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
