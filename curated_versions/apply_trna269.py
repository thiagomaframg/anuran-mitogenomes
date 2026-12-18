"""Aplica os limites do MiTFi a 7 tRNAs da 269 em uma nova cópia (.gb, .tbl, .fsa); valida e roda table2asn.
Evidência: revisao_trna269_20261203/. Sequência, anticódons e demais features não mudam.
Executar na raiz do mitogenome_pipeline: python curated_versions/apply_trna269.py"""
import collections, hashlib, re, shutil, subprocess, sys
from pathlib import Path
from Bio import SeqIO
from Bio.SeqFeature import FeatureLocation

NEW = {"trnM": (3837, 3906), "trnA": (5013, 5081), "trnC": (5187, 5251), "trnS2": (6865, 6935),
       "trnK": (7695, 7763), "trnG": (9385, 9453), "trnS1": (11574, 11640)}
src = Path("curated_versions/padronizado_20261203")
out = Path("curated_versions/269_trna_20261203")
old_base, base = "269_Chiasmocleis_gnoma_std", "269_Chiasmocleis_gnoma_std_v2"
if out.exists():
    sys.exit(f"{out} já existe; não sobrescrevo")
out.mkdir()

rec = SeqIO.read(src / f"{old_base}.gb", "genbank")
tbl = (src / f"{old_base}.tbl").read_text()
changes, done = ["gene\tstrand\told\tnew"], collections.Counter()
for f in rec.features:
    gene = f.qualifiers.get("gene", [""])[0]
    if f.type not in ("gene", "tRNA") or gene not in NEW:
        continue
    a, b, s = int(f.location.start) + 1, int(f.location.end), f.location.strand
    na, nb = NEW[gene]
    f.location = FeatureLocation(na - 1, nb, strand=s)
    done[gene] += 1
    if f.type == "tRNA":
        changes.append(f"{gene}\t{'+' if s == 1 else '-'}\t{a}..{b}\t{na}..{nb}")
    x, y, nx, ny = (a, b, na, nb) if s == 1 else (b, a, nb, na)
    old_line, new_line = f"\n{x}\t{y}\t{f.type}\n", f"\n{nx}\t{ny}\t{f.type}\n"
    assert tbl.count(old_line) == 1, (gene, f.type)
    tbl = tbl.replace(old_line, new_line)
assert done == collections.Counter({g: 2 for g in NEW}), done
SeqIO.write(rec, out / f"{base}.gb", "genbank")
(out / f"{base}.tbl").write_text(tbl)
shutil.copyfile(src / f"{old_base}.fsa", out / f"{base}.fsa")
(out / "changes.tsv").write_text("\n".join(changes) + "\n")

# validação: só as 14 features previstas mudaram; coordenadas batem com o MiTFi
old, new = SeqIO.read(src / f"{old_base}.gb", "genbank"), SeqIO.read(out / f"{base}.gb", "genbank")
key = lambda f: (f.type, f.qualifiers.get("gene", [""])[0])
o, n = {key(f): f for f in old.features}, {key(f): f for f in new.features}
changed = [k for k in o if str(o[k].location) != str(n[k].location)]
mitfi = set()
for line in (src / "mitfi/269.txt").read_text().splitlines():
    if line.startswith(">"):
        p = line[1:].split("|")
        mitfi.add((int(p[1]), int(p[2]), 1 if p[8] == "plus" else -1))
trnas = [f for f in new.features if f.type == "tRNA"]
match = sum((int(f.location.start) + 1, int(f.location.end), f.location.strand) in mitfi for f in trnas)
report = [f"sequência idêntica: {old.seq == new.seq}",
          f"mesmas features: {o.keys() == n.keys() and len(old.features) == len(new.features)}",
          f"qualificadores idênticos: {all(o[k].qualifiers == n[k].qualifiers for k in o)}",
          f"localizações alteradas: {len(changed)} (esperado 14); tipos {sorted({k[0] for k in changed})}",
          f"tRNAs iguais ao MiTFi: {match}/{len(trnas)}"]

r = subprocess.run(["/home/thiagomafra/bin/table2asn", "-i", f"{base}.fsa", "-f", f"{base}.tbl", "-o", f"{base}.sqn",
                    "-V", "vb", "-Z"], cwd=out, capture_output=True, text=True, timeout=300)
(out / f"{base}.log").write_text(r.stdout + r.stderr)
gbf = SeqIO.read(out / f"{base}.gbf", "genbank")
locs = lambda x: sorted((f.type, str(f.location)) for f in x.features if f.type in ("gene", "CDS", "tRNA", "rRNA"))
tr = lambda x: {str(f.location): f.qualifiers.get("translation", [""])[0] for f in x.features if f.type == "CDS"}
codes = lambda p: collections.Counter(re.findall(r"(\w+): valid \[([\w.]+)\]", p.read_text()))
report += [f"table2asn exit: {r.returncode}; qualificadores recusados: {(r.stdout + r.stderr).count('Qualifier had bad value')}",
           f"coordenadas do .tbl (via .gbf) iguais às do .gb: {locs(gbf) == locs(new)}",
           f"traduções iguais ao table2asn: {sum(v == tr(gbf).get(k) for k, v in tr(new).items())}/{len(tr(new))}",
           f"apontamentos antes: {dict(codes(src / f'{old_base}.val'))}",
           f"apontamentos depois: {dict(codes(out / f'{base}.val'))}"]
(out / "validacao.txt").write_text("\n".join(report) + "\n")
print("\n".join(changes))
print("\n".join(report))
print("sha256", hashlib.sha256((out / f"{base}.gb").read_bytes()).hexdigest())
