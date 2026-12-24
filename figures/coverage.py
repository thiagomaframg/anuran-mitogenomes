#!/usr/bin/env python
"""Profundidade de reads por posição nos mitogenomas circulares. Só lê GenBank e FASTQ.

Uso (na raiz do mitogenome_pipeline):  python figures/coverage.py [amostras...]

Para não criar queda artificial nas pontas, cada amostra é mapeada duas vezes: na sequência na ordem do
GenBank e rotacionada em L//2. A metade central de cada referência fornece a profundidade das posições
correspondentes, de modo que nenhum valor vem de perto de uma ponta (distância mínima L/4).
Saídas em figures/maps_tracks/depth/: <amostra>_depth.tsv e depth_summary.tsv
"""
import csv
import hashlib
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from Bio import SeqIO

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "figures" / os.environ.get("TRACKS_DIR", "maps_tracks") / "depth"
MINIMAP2 = "/opt/apps/minimap2/minimap2"
SAMPLES = ["079", "164", "269", "341", "342", "355"]
MAX_MISMATCH = 0.03  # NM / colunas do alinhamento (M, I, D)
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def inputs(sample):
    with open(ROOT / "curated_versions/CURRENT_VERSIONS.tsv") as fh:
        row = next(r for r in csv.DictReader(fh, delimiter="\t") if r["sample"] == sample)
    path = ROOT / row["current_file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"], sample
    rec = SeqIO.read(path, "genbank")
    assert rec.annotations["topology"] == "circular", sample
    with open(ROOT / "metadata/sample_manifest.tsv") as fh:
        m = next(r for r in csv.DictReader(fh, delimiter="\t") if int(r["biological_code"]) == int(sample))
    assert m["species"] == rec.annotations["organism"], sample
    return str(rec.seq).upper(), m["R1"], m["R2"]


def depth(seq, r1, r2, workdir, tag):
    """(profundidade total, profundidade MAPQ>=20) por posição de seq, e número de alinhamentos usados."""
    ref = Path(workdir) / f"{tag}.fasta"
    ref.write_text(f">{tag}\n{seq}\n")
    total, uniq = np.zeros(len(seq), int), np.zeros(len(seq), int)
    used = 0
    cmd = [MINIMAP2, "-ax", "sr", "-t", "8", "--sam-hit-only", "--secondary=no", str(ref), r1, r2]
    with open(Path(workdir) / f"{tag}.log", "w") as log:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=log, text=True)
        for line in proc.stdout:
            if line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            if int(f[1]) & (0x4 | 0x100):
                continue
            ops = [(int(n), o) for n, o in CIGAR.findall(f[5])]
            columns = sum(n for n, o in ops if o in "MID=X")
            nm = next(int(x[5:]) for x in f[11:] if x.startswith("NM:i:"))
            if nm > MAX_MISMATCH * columns:
                continue
            used += 1
            pos, mapq = int(f[3]) - 1, int(f[4])
            for n, o in ops:
                if o in "M=X":
                    total[pos:pos + n] += 1
                    if mapq >= 20:
                        uniq[pos:pos + n] += 1
                if o in "MDN=X":
                    pos += n
        if proc.wait():
            raise SystemExit(f"{tag}: minimap2 falhou (ver log)")
    return total, uniq, used


def run(sample):
    seq, r1, r2 = inputs(sample)
    n, shift = len(seq), len(seq) // 2
    with tempfile.TemporaryDirectory() as tmp:
        a = depth(seq, r1, r2, tmp, f"{sample}_orig")
        b = depth(seq[shift:] + seq[:shift], r1, r2, tmp, f"{sample}_rot")
    central = np.zeros(n, bool)
    central[n // 4: 3 * n // 4] = True
    total = np.where(central, a[0], np.roll(b[0], shift))
    uniq = np.where(central, a[1], np.roll(b[1], shift))
    with open(OUT / f"{sample}_depth.tsv", "w") as fh:
        fh.write("position\tdepth\tdepth_mapq20\n")
        for i in range(n):
            fh.write(f"{i + 1}\t{total[i]}\t{uniq[i]}\n")
    i = int(total.argmin())
    return (sample, n, a[2], float(np.median(total)), float(total.mean()), int(total.min()), i + 1,
            int(uniq.min()), int((uniq == 0).sum()), int(total[0]), int(total[-1]))


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    samples = sys.argv[1:] or SAMPLES
    with ThreadPoolExecutor(5) as pool:
        rows = list(pool.map(run, samples))
    header = ("sample length alignments_used median_depth mean_depth min_depth min_depth_position "
              "min_depth_mapq20 positions_without_mapq20 depth_pos1 depth_last").split()
    text = "\t".join(header) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows)
    (OUT / "depth_summary.tsv").write_text(text)
    print(text, end="")
