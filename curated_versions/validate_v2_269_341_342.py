import glob
from Bio import SeqIO
for n in ("269", "341", "342"):
    src = glob.glob(f"final_curated/submission/*sample{n}_*.gb")[0]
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
