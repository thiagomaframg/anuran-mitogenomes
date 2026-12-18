import glob
from Bio import SeqIO
for n in ("079", "164", "230"):
    src = glob.glob(f"artemis_ready/mitogenomas_12amostras_curadoria_Artemis_20261007/{n}_*.gb")[0]
    new = glob.glob(f"curated_versions/{n}/*_v2_*.gb")[0]
    a, b = SeqIO.read(src, "genbank"), SeqIO.read(new, "genbank")
    key = lambda x: (x.type, str(x.location), str(sorted(x.qualifiers.items())))
    ka, kb = {key(x) for x in a.features}, {key(x) for x in b.features}
    print(f"{n}: sequência idêntica {a.seq == b.seq} | topologia {a.annotations.get('topology')} -> {b.annotations.get('topology')} "
          f"| features {len(a.features)} -> {len(b.features)} | alteradas {len(kb - ka)}")
    for x in b.features:
        if x.type == "CDS" and key(x) not in ka:
            s = x.extract(b.seq)
            p = str(s[: len(s) // 3 * 3].translate(table=2))
            q = x.qualifiers["translation"][0].replace(" ", "")
            print(f"    {x.qualifiers['gene'][0]}: {int(x.location.start)+1}..{int(x.location.end)} {len(s)} nt {len(q)} aa "
                  f"| tradução confere {q == 'M' + p.rstrip('*')[1:]} | stops internos {p.rstrip('*').count('*')}")
