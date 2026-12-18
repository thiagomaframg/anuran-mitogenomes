"""Valida as cópias *_stops.gb e confere o final de todos os CDS das versões mais recentes de cada amostra anotada."""
import csv, glob
from collections import Counter
from Bio import SeqIO
A = "artemis_ready/mitogenomas_12amostras_curadoria_Artemis_20261007/"
STOP = {"TAA", "TAG", "AGA", "AGG"}
changed = {}
for row in csv.DictReader(open("curated_versions/changes_v3_stops.tsv"), delimiter="\t"):
    changed.setdefault(row["sample"], set()).add(row["gene"])
print("== cópias novas contra a versão de origem")
for n, genes in changed.items():
    src = (glob.glob(f"curated_versions/{n}/*_v2_[!s]*.gb") or glob.glob(A + n + "_*.gb"))[0]
    a, b = SeqIO.read(src, "genbank"), SeqIO.read(glob.glob(f"curated_versions/{n}/*_stops.gb")[0], "genbank")
    key = lambda x: (x.type, str(x.location), str(sorted(x.qualifiers.items())))
    ka = Counter(map(key, a.features))
    novas = [x for x in b.features if not ka[key(x)]]
    cds = {x.qualifiers["gene"][0] for x in novas if x.type == "CDS"}
    outros = Counter(x.type for x in novas if x.type not in ("CDS", "gene"))
    gl = {str(x.location) for x in b.features if x.type == "gene"}
    sem_gene = [x.qualifiers["gene"][0] for x in b.features if x.type == "CDS" and gl and str(x.location) not in gl]
    bad_tr = []
    for x in novas:
        if x.type == "CDS":
            s = x.extract(b.seq); p = str(s[: len(s) // 3 * 3].translate(table=2))
            if x.qualifiers["translation"][0].replace(" ", "") != "M" + p.rstrip("*")[1:] or "*" in p.rstrip("*"):
                bad_tr.append(x.qualifiers["gene"][0])
    print(f"{n}: sequência idêntica {a.seq == b.seq} | features {len(a.features)}->{len(b.features)} | CDS alterados {len(cds)} "
          f"(esperados {len(genes)}, iguais {cds == genes}) | outros tipos alterados {dict(outros)} | gene sem par {sem_gene} | tradução com problema {bad_tr}")
print("== final de todos os CDS na versão mais recente")
for n in ("079", "164", "230", "269", "284", "322", "341", "342", "348", "355"):
    p = (glob.glob(f"curated_versions/{n}/*_stops.gb") or glob.glob(f"curated_versions/{n}/*_v2_*.gb"))[0]
    r = SeqIO.read(p, "genbank"); bad = []; k = 0
    for x in r.features:
        if x.type != "CDS":
            continue
        k += 1; q = str(x.extract(r.seq)).upper(); m = len(q) % 3
        inner = str(x.extract(r.seq)[: len(q) // 3 * 3].translate(table=2)).rstrip("*").count("*")
        if not ((m == 0 and q[-3:] in STOP) or (m == 1 and q[-1] == "T") or (m == 2 and q[-2:] == "TA")) or inner:
            bad.append(x.qualifiers["gene"][0])
    print(f"{n}: {p.split('/')[-1]} | {k} CDS | sem stop ou com stop interno: {bad or 'nenhum'}")
