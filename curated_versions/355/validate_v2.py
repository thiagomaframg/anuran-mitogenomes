from Bio import SeqIO
a = SeqIO.read("final_curated/submission/Stereocyclops_histrio_sample355_mitogenome_final.gb", "genbank")
b = SeqIO.read("curated_versions/355/355_Stereocyclops_histrio_v2_ND1_ND6.gb", "genbank")
print("sequência idêntica:", str(a.seq) == str(b.seq), len(b.seq), "| topologia:", b.annotations.get("topology"))
key = lambda x: (x.type, str(x.location), str(sorted(x.qualifiers.items())))
ka, kb = {key(x) for x in a.features}, {key(x) for x in b.features}
print("features:", len(a.features), "->", len(b.features), "| alteradas:", len(kb - ka))
for x in b.features:
    if x.type != "CDS":
        continue
    s = x.extract(b.seq)
    p = str(s[: len(s) // 3 * 3].translate(table=2))
    g = x.qualifiers["gene"][0]
    if g in ("ND1", "ND6"):
        q = x.qualifiers["translation"][0].replace(" ", "")
        calc = "M" + p.rstrip("*")[1:]
        print(f"{g}: {x.location} {len(s)} nt, {len(q)} aa, início {s[:3]}, fim {s[-4:]}, "
              f"tradução confere: {q == calc}, stops internos: {p.rstrip('*').count('*')}")
