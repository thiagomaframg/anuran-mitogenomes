"""Confere todos os CDS das versões atuais (CURRENT_VERSIONS.tsv) e compara a sequência com a do pacote do Artemis."""
import csv, glob
from Bio import SeqIO
STOP = {"TAA", "TAG", "AGA", "AGG"}
for row in csv.DictReader(open("curated_versions/CURRENT_VERSIONS.tsv"), delimiter="\t"):
    n = row["sample"]
    r = SeqIO.read(row["current_file"], "genbank")
    a = SeqIO.read(glob.glob(f"artemis_ready/mitogenomas_12amostras_curadoria_Artemis_20261007/{n}_*.gb")[0], "genbank")
    bad, ttg, k, stars = [], [], 0, 0
    for x in r.features:
        if x.type != "CDS":
            continue
        k += 1
        g, q = x.qualifiers["gene"][0], str(x.extract(r.seq)).upper()
        m = len(q) % 3
        p = str(x.extract(r.seq)[: len(q) // 3 * 3].translate(table=2)).rstrip("*")
        end_ok = (m == 0 and q[-3:] in STOP) or (m == 1 and q[-1] == "T") or (m == 2 and q[-2:] == "TA")
        declared = any("aa:Met" in t for t in x.qualifiers.get("transl_except", []))
        start_ok = q[:3] in ("ATG", "GTG", "ATT", "ATC", "ATA") or (q[:3] == "TTG" and declared)
        if q[:3] == "TTG":
            ttg.append(g)
        stored = x.qualifiers.get("translation", [""])[0].replace(" ", "")
        stars += stored.endswith("*")
        stored = stored.rstrip("*")
        if not (end_ok and start_ok) or "*" in p or stored[1:] != p[1:]:
            bad.append(g)
    print(f"{n}: sequência idêntica ao original {r.seq == a.seq} | {k} CDS | início TTG declarado: {ttg or '-'} | CDS com problema: {bad or 'nenhum'} | traduções com asterisco final: {stars}")
