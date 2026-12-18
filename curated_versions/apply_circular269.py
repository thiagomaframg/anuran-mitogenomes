"""Cria a versão circular da 269, começando em rrnS, em uma nova cópia (.gb, .tbl, .fsa); valida e roda table2asn.
Evidência: ../figures/rotation_check/269_junction_test/ (junção terminal do contig C010 SUPPORTED/HIGH).
Rotação exata: posição 1 nova = posição 72 da versão anterior. Nenhuma base ou feature muda.
Executar na raiz do mitogenome_pipeline: python curated_versions/apply_circular269.py"""
import collections, hashlib, re, subprocess, sys
from pathlib import Path
from Bio import SeqIO
from Bio.SeqFeature import FeatureLocation, SeqFeature

SHIFT = 71
src = Path("curated_versions/269_trna_20261203")
out = Path("curated_versions/269_circular_20261203")
old_base, base = "269_Chiasmocleis_gnoma_std_v2", "269_Chiasmocleis_gnoma_std_v3"
if out.exists():
    sys.exit(f"{out} já existe; não sobrescrevo")

old = SeqIO.read(src / f"{old_base}.gb", "genbank")
n = len(old)
feats = [f for f in old.features if f.type != "source"]
assert all(not (f.location.start < SHIFT < f.location.end) for f in feats), "feature cortada pela nova origem"
move = lambda p: (p - SHIFT - 1) % n + 1  # coordenada 1-based

new = old[:0]
new.seq = old.seq[SHIFT:] + old.seq[:SHIFT]
new.id, new.name, new.description = old.id, old.name, old.description.rstrip(".")
new.annotations = dict(old.annotations, topology="circular")
rotated = []
for f in feats:
    a, b = int(f.location.start) + 1, int(f.location.end)
    quals = {k: list(v) for k, v in f.qualifiers.items()}
    if "transl_except" in quals:
        quals["transl_except"] = [re.sub(r"\d+(?=[\d.,)]*\W*aa:)", lambda m: str(move(int(m[0]))), v)
                                  for v in quals["transl_except"]]
    rotated.append(SeqFeature(FeatureLocation(move(a) - 1, move(b), strand=f.location.strand), type=f.type, qualifiers=quals))
rotated.sort(key=lambda f: (int(f.location.start), int(f.location.end), f.type != "gene"))
source = old.features[0]
assert source.type == "source"
new.features = [source] + rotated

# .tbl: mesmas entradas, com as coordenadas deslocadas e na nova ordem
lines = (src / f"{old_base}.tbl").read_text().splitlines()
header, blocks = lines[0], []
for line in lines[1:]:
    m = re.fullmatch(r"(\d+)\t(\d+)\t(\w+)", line)
    if m:
        a, b = move(int(m[1])), move(int(m[2]))
        blocks.append([(min(a, b), max(a, b), m[3] != "gene"), f"{a}\t{b}\t{m[3]}"])
    else:
        if "transl_except" in line:
            line = re.sub(r"\d+(?=[\d.,)]*\W*aa:)", lambda x: str(move(int(x[0]))), line)
        blocks[-1].append(line)
blocks.sort(key=lambda x: x[0])
tbl = "\n".join([header] + [l for x in blocks for l in x[1:]]) + "\n"

fsa = (src / f"{old_base}.fsa").read_text().splitlines()
assert fsa[0].startswith(">sample269 ") and "topology" not in fsa[0]
assert "".join(fsa[1:]) == str(old.seq)

out.mkdir()
SeqIO.write(new, out / f"{base}.gb", "genbank")
(out / f"{base}.tbl").write_text(tbl)
(out / f"{base}.fsa").write_text(f"{fsa[0]} [topology=circular]\n{new.seq}\n")
(out / "coordinate_map.tsv").write_text(
    "gene\ttype\tstrand\told\tnew\n" + "".join(
        f"{f.qualifiers['gene'][0]}\t{f.type}\t{'+' if f.location.strand == 1 else '-'}\t"
        f"{int(f.location.start) + 1}..{int(f.location.end)}\t"
        f"{move(int(f.location.start) + 1)}..{move(int(f.location.end))}\n" for f in feats if f.type != "gene"))

# validação
chk = SeqIO.read(out / f"{base}.gb", "genbank")


def extracted(rec):
    return collections.Counter(
        (f.type, f.qualifiers["gene"][0], f.location.strand, str(f.extract(rec.seq)),
         tuple(f.qualifiers.get("product", [])), tuple(f.qualifiers.get("translation", [])))
        for f in rec.features if f.type != "source")


tr = lambda x: {f.qualifiers.get("gene", [""])[0]: f.qualifiers.get("translation", [""])[0]
                for f in x.features if f.type == "CDS"}
report = [f"permutação circular exata: {str(chk.seq) == str(old.seq[SHIFT:] + old.seq[:SHIFT])}",
          f"composição idêntica: {collections.Counter(chk.seq) == collections.Counter(old.seq)}",
          f"features (sem source): {len(chk.features) - 1} (antes {len(feats)})",
          f"sequência extraída, fita, produto e tradução de cada feature idênticos: {extracted(chk) == extracted(old)}",
          f"primeira feature: {chk.features[1].qualifiers['gene'][0]} {chk.features[1].location}",
          f"topologia: {chk.annotations['topology']}"]
for f in chk.features:
    if f.type == "CDS":
        for v in f.qualifiers.get("transl_except", []):
            nums = [int(x) for x in re.findall(r"\d+", v.split("aa:")[0])]
            assert all(int(f.location.start) < x <= int(f.location.end) for x in nums), (f.qualifiers["gene"], v)
report.append("posições de transl_except dentro do respectivo CDS: True")

r = subprocess.run(["/home/thiagomafra/bin/table2asn", "-i", f"{base}.fsa", "-f", f"{base}.tbl", "-o", f"{base}.sqn",
                    "-V", "vb", "-Z"], cwd=out, capture_output=True, text=True, timeout=300)
(out / f"{base}.log").write_text(r.stdout + r.stderr)
gbf = SeqIO.read(out / f"{base}.gbf", "genbank")
locs = lambda x: sorted((f.type, str(f.location)) for f in x.features if f.type in ("gene", "CDS", "tRNA", "rRNA"))
codes = lambda p: dict(collections.Counter(re.findall(r"(\w+): valid \[([\w.]+)\]", p.read_text())))
a, b = tr(chk), tr(gbf)
report += [f"table2asn exit: {r.returncode}; qualificadores recusados: {(r.stdout + r.stderr).count('Qualifier had bad value')}",
           f"coordenadas do .tbl (via .gbf) iguais às do .gb: {locs(gbf) == locs(chk)}",
           f"traduções iguais ao table2asn: {sum(v == b.get(k) for k, v in a.items())}/{len(a)}",
           f"apontamentos antes: {codes(src / f'{old_base}.val')}",
           f"apontamentos depois: {codes(out / f'{base}.val')}"]
(out / "validacao.txt").write_text("\n".join(report) + "\n")
print("\n".join(report))
print("sha256", hashlib.sha256((out / f"{base}.gb").read_bytes()).hexdigest())
