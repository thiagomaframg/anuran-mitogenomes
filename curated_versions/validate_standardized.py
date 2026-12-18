"""Compara as cópias padronizadas com as entradas e roda o table2asn nelas. Uso: python ... PASTA (na raiz do pipeline)."""
import collections, csv, re, subprocess, sys
from pathlib import Path
from Bio import SeqIO

folder = Path(sys.argv[1])
total = collections.defaultdict(collections.Counter)
samples = []
for row in csv.DictReader(open(folder / "entradas.tsv"), delimiter="\t"):
    n = row["sample"]
    samples.append(n)
    base = next(folder.glob(f"{n}_*_std.gb")).stem
    old, new = SeqIO.read(row["current_file"], "genbank"), SeqIO.read(folder / f"{base}.gb", "genbank")
    locs = lambda r: sorted((f.type, str(f.location)) for f in r.features if f.type in ("CDS", "tRNA", "rRNA"))
    r = subprocess.run(["/home/thiagomafra/bin/table2asn", "-i", f"{base}.fsa", "-f", f"{base}.tbl", "-o", f"{base}.sqn",
                        "-V", "vb", "-Z"], cwd=folder, capture_output=True, text=True, timeout=300)
    (folder / f"{base}.log").write_text(r.stdout + r.stderr)
    gbf = SeqIO.read(folder / f"{base}.gbf", "genbank")
    tr = lambda rec: {str(f.location): f.qualifiers.get("translation", [""])[0] for f in rec.features if f.type == "CDS"}
    a, b = tr(new), tr(gbf)
    print(f"{n}: sequência idêntica {old.seq == new.seq} | coordenadas idênticas {locs(old) == locs(new)} "
          f"| traduções iguais ao table2asn {sum(a[k] == b.get(k) for k in a)}/{len(a)} "
          f"| qualificadores recusados {(r.stdout + r.stderr).count('Qualifier had bad value')} | exit {r.returncode}")
    for line in (folder / f"{base}.val").read_text().splitlines():
        m = re.match(r"(\w+): valid \[([\w.]+)\]", line)
        if m:
            total[(m[1], m[2])][n] += 1
with open(folder / "resumo_table2asn.tsv", "w") as fh:
    fh.write("nivel\tcodigo\t" + "\t".join(samples) + "\n")
    for (level, code), c in sorted(total.items()):
        fh.write(f"{level}\t{code}\t" + "\t".join(str(c[s]) for s in samples) + "\n")
print((folder / "resumo_table2asn.tsv").read_text())
