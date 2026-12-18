#!/usr/bin/env python3
"""Baixa os registros sem anotação (download/unannotated.gb), grava um FASTA por registro e a referência do MitoFinder.

Uso: python -I prepare.py (ambiente conda mitocurator). Saídas: download/unannotated.gb, work/<acc>.fasta,
work/reference.gb (só PCGs e rRNAs, com nomes padronizados, de referências anotadas de Neobatrachia).
"""
import hashlib
import urllib.parse
import urllib.request
from pathlib import Path
from Bio import SeqIO
from Bio.SeqFeature import SeqFeature

HERE = Path(__file__).resolve().parent
PHY = HERE.parents[1]
IDS = """MW575903.1 MW575911.1 MW575907.1 MW575919.1 MW575909.1 MW575908.1 CM051072.1
OR416187.1 OR416198.1 OR416192.1 OR416191.1 OR416193.1 OR416194.1 OR416197.1 OR416195.1 OR416196.1
MZ770741.1 MH492735.1 OR416189.1""".split()
ALIAS = {"CO1": "COX1", "COI": "COX1", "COXI": "COX1", "CO2": "COX2", "COII": "COX2", "COXII": "COX2",
         "CO3": "COX3", "COIII": "COX3", "COXIII": "COX3", "COB": "CYTB", "CYT B": "CYTB",
         "ATPASE6": "ATP6", "ATPASE8": "ATP8"}
# referências próximas (anotadas): Hylidae e outros Hyloidea
REFS = """NC_036493.1 MT358316.1 NC_041426.1 NC_010232.1 OP572192.1 NC_067554.1 KT221614.1 PQ484183.1 MH070028.1
NC_066225.1 NC_037378.1 NC_056366.1 JX564888.1 JX564857.1 JX564858.1 JX564866.1 PZ530186.1 KT221610.1
NC_030054.1""".split()

url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(
    {"db": "nuccore", "id": ",".join(IDS), "rettype": "gbwithparts", "retmode": "text",
     "tool": "mitogenome-tree-search"})
gb = HERE / "download" / "unannotated.gb"
if not gb.exists():
    with urllib.request.urlopen(url, timeout=300) as r:
        gb.write_bytes(r.read())
print("sha256", hashlib.sha256(gb.read_bytes()).hexdigest())
got = set()
for r in SeqIO.parse(gb, "genbank"):
    got.add(r.id)
    acc = r.id.split(".")[0]
    (HERE / "work" / f"{acc}.fasta").write_text(f">{acc}\n{r.seq}\n")
    print(r.id, r.annotations["organism"], len(r), sum(c not in "ACGT" for c in str(r.seq).upper()),
          [f.type for f in r.features if f.type != "source"][:3])
assert got == set(IDS), set(IDS) - got

refs = {}
for f in (PHY / "reference_candidates.gb", PHY / "reference_search_20261204" / "download" / "candidates.gb"):
    for r in SeqIO.parse(f, "genbank"):
        if r.id in REFS:
            keep = []
            for x in r.features:
                if x.type == "CDS":
                    n = x.qualifiers.get("gene", x.qualifiers.get("product", ["?"]))[0].upper().replace("NAD", "ND")
                    n = ALIAS.get(n, n)
                elif x.type == "rRNA":
                    t = (x.qualifiers.get("gene", [""])[0] + " " + x.qualifiers.get("product", [""])[0]).lower()
                    n = "rrnS" if any(k in t for k in ("12s", "s-rrna", "rrns", "rrn12", "small")) else "rrnL"
                else:
                    continue
                q = {"gene": [n], "product": [n]}
                if x.type == "CDS":
                    q |= {"transl_table": ["2"], "codon_start": x.qualifiers.get("codon_start", ["1"]),
                          "translation": [str(x.extract(r.seq).translate(table=2)).rstrip("*")]}
                keep.append(SeqFeature(x.location, type=x.type, qualifiers=q))
            r.features = [r.features[0]] + keep
            refs[r.id] = r
assert set(refs) == set(REFS), set(REFS) - set(refs)
SeqIO.write(list(refs.values()), HERE / "work" / "reference.gb", "genbank")
print("referências:", len(refs))
