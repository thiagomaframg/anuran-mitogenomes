"""211: aplica os limites de ND1, COX3, ND3 e ND4 em nova cópia (sequência inalterada) e prepara a padronização.
Critério: ORF + proteínas de Hylidae (230, 079, 284, OP572192.1, OR398489.1) + reads (read_support_211.txt).
ND1 com início TTG segue a decisão já tomada para 079/230/284/322. Executar na raiz do mitogenome_pipeline."""
import shutil, sys
from pathlib import Path
from Bio import SeqIO
from Bio.SeqFeature import FeatureLocation

W = Path("curated_versions/211")
NEW = {"ND1": (3160, 4120), "COX3": (9024, 9807), "ND3": (9877, 10216), "ND4": (10584, 11948)}
out = W / "211_Trachycephalus_mesophaeus_v2_cds.gb"
if out.exists():
    sys.exit("já existe; não sobrescrevo")
rec = SeqIO.read(W / "211_input_types.gb", "genbank")
changes = ["gene\told\tnew"]
for f in rec.features:
    g = f.qualifiers["gene"][0]
    if f.type == "CDS" and g in NEW:
        a, b = NEW[g]
        changes.append(f"{g}\t{int(f.location.start) + 1}..{int(f.location.end)}\t{a}..{b}")
        f.location = FeatureLocation(a - 1, b, strand=f.location.strand)
assert len(changes) == 5
SeqIO.write(rec, out, "genbank")
(W / "changes_211.tsv").write_text("\n".join(changes) + "\n")
std = W / "padronizado"
(std / "mitfi").mkdir(parents=True)
shutil.copyfile(W / "mitfi.txt", std / "mitfi" / "211.txt")
(std / "entradas.tsv").write_text(f"sample\tcurrent_file\n211\t{out}\n")
print("\n".join(changes))

# efeito das posições ambíguas na proteína
from itertools import product
from Bio.Data.IUPACData import ambiguous_dna_values as amb
from Bio.Seq import Seq
for i, base in enumerate(str(rec.seq).upper(), 1):
    if base in "ACGT":
        continue
    for f in rec.features:
        a, b = int(f.location.start) + 1, int(f.location.end)
        if f.type == "CDS" and a <= i <= b:
            k = (i - a) // 3
            codon = str(rec.seq[a - 1 + 3 * k:a + 2 + 3 * k]).upper()
            alts = {"".join(c): str(Seq("".join(c)).translate(table=2)) for c in product(*(amb[x] for x in codon))}
            print(f"ambígua {i} {base}: {f.qualifiers['gene'][0]} códon {k + 1} posição {(i - a) % 3 + 1} {alts}")
