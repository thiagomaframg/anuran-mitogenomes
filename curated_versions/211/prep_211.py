"""211: transforma as 37 features 'gene' (GFF do MitoFinder) em CDS/tRNA/rRNA, sem mudar coordenadas ou sequência.
Roda ARWEN e tRNAscan-SE e compara as coordenadas com a referência OP572192.1.
Executar na raiz: python curated_versions/211/prep_211.py"""
import subprocess, sys
from pathlib import Path
from Bio import SeqIO

W = Path("curated_versions/211")
src = "artemis_ready/mitogenomas_12amostras_curadoria_Artemis_20261007/211_Trachycephalus_mesophaeus.gb"
rec = SeqIO.read(src, "genbank")
rec.annotations.update(molecule_type="DNA", topology="linear", organism="Trachycephalus mesophaeus")
rec.name = "sample211"
for f in rec.features:
    g = f.qualifiers["gene"][0]
    f.type = "tRNA" if g.startswith("tRNA") else "rRNA" if g.startswith("rrn") else "CDS"
    f.qualifiers = {"gene": [g], "product": [g]}
if (W / "211_input_types.gb").exists():
    sys.exit("entrada já existe")
SeqIO.write(rec, W / "211_input_types.gb", "genbank")
(W / "211.fasta").write_text(f">s211\n{rec.seq}\n")
subprocess.run(["arwen", "-gcvert", "-w", "-o", str(W / "arwen.txt"), str(W / "211.fasta")], check=True, capture_output=True)
subprocess.run(["tRNAscan-SE", "-M", "vert", "-Q", "-o", str(W / "trnascan.txt"), str(W / "211.fasta")], check=True, capture_output=True)
print("len", len(rec.seq), "ambíguas", [(i + 1, b) for i, b in enumerate(str(rec.seq).upper()) if b not in "ACGT"])
for f in rec.features:
    a, b = int(f.location.start) + 1, int(f.location.end)
    s = "+" if f.location.strand == 1 else "-"
    x = ""
    if f.type == "CDS":
        q = str(f.extract(rec.seq)).upper(); m = len(q) % 3
        p = str(q[:len(q) - m])
        from Bio.Seq import Seq
        t = str(Seq(p).translate(table=2))
        x = f"len={len(q)} mod={m} ini={q[:3]} fim={q[-6:]} aa={len(t.rstrip('*'))} stops_int={t.rstrip('*').count('*')}"
    print(f"{f.qualifiers['gene'][0]:10s} {f.type:5s} {a:6d} {b:6d} {s} {x}")
ref = SeqIO.read("references/co784_mitofinder/OP572192.1.gb", "genbank")
print("\nREF OP572192.1")
for f in ref.features:
    if f.type == "CDS":
        print(f.qualifiers.get("gene", ["?"])[0], len(f.qualifiers.get("translation", [""])[0]), str(f.location), f.extract(ref.seq)[:3])
    elif f.type == "rRNA":
        print(f.qualifiers.get("product", ["?"])[0], len(f.location))
