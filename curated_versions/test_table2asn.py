"""Valida os arquivos atuais (CURRENT_VERSIONS.tsv) com o table2asn, localmente, sem consulta taxonômica nem submissão.
Cada GenBank vira .fsa + .tbl com os qualificadores como estão no arquivo (só /translation e /transl_table são omitidos;
o código genético vai no defline). Executar na raiz do mitogenome_pipeline: python curated_versions/test_table2asn.py PASTA"""
import collections, csv, re, subprocess, sys
from pathlib import Path
from Bio import SeqIO

T2A = "/home/thiagomafra/bin/table2asn"
out = Path(sys.argv[1])
if out.exists():
    sys.exit(f"{out} já existe; não sobrescrevo")
out.mkdir(parents=True)
species = {}
for row in csv.reader(open("metadata/sample_manifest.tsv"), delimiter="\t"):
    m = re.search(r"R00(\d\d)$", row[3]) if len(row) > 3 else None
    if m:
        species[row[2].lstrip("0")] = row[0]

for row in csv.DictReader(open("curated_versions/CURRENT_VERSIONS.tsv"), delimiter="\t"):
    n = row["sample"]
    rec = SeqIO.read(row["current_file"], "genbank")
    org = species[n.lstrip("0")]
    mods = f"[organism={org}] [location=mitochondrion] [mgcode=2]"
    if rec.annotations.get("topology") == "circular":
        mods += " [topology=circular]"
    (out / f"{n}.fsa").write_text(f">s{n} {mods}\n{rec.seq}\n")
    lines = [f">Feature s{n}"]
    for f in rec.features:
        if f.type == "source":
            continue
        a, b = int(f.location.start) + 1, int(f.location.end)
        if f.location.strand == -1:
            a, b = b, a
        lines.append(f"{a}\t{b}\t{f.type}")
        for key, values in f.qualifiers.items():
            if key in ("translation", "transl_table"):
                continue
            for v in values:
                lines.append(f"\t\t\t{key}\t{v}")
    (out / f"{n}.tbl").write_text("\n".join(lines) + "\n")
    r = subprocess.run([T2A, "-i", f"{n}.fsa", "-f", f"{n}.tbl", "-o", f"{n}.sqn", "-V", "vb", "-Z"],
                       cwd=out, capture_output=True, text=True, timeout=300)
    (out / f"{n}.log").write_text(r.stdout + r.stderr)
    print(n, org, "exit", r.returncode)

# resumo: código do apontamento x amostra
table, samples = collections.defaultdict(collections.Counter), []
for val in sorted(out.glob("*.val")):
    samples.append(val.stem)
    for line in val.read_text().splitlines():
        m = re.match(r"(\w+): valid \[([\w.]+)\]", line)
        if m:
            table[(m[1], m[2])][val.stem] += 1
with open(out / "resumo.tsv", "w") as fh:
    fh.write("nivel\tcodigo\t" + "\t".join(samples) + "\n")
    for (level, code), c in sorted(table.items()):
        fh.write(f"{level}\t{code}\t" + "\t".join(str(c[s]) for s in samples) + "\n")
print((out / "resumo.tsv").read_text())
