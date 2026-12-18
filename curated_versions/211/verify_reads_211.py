"""Suporte das reads: genoma inteiro, trechos de limite alterado e as 5 posições ambíguas. Não altera nada."""
import collections, statistics, pysam
from Bio import SeqIO
d = "mitocurator_runs/211_suggest_2e58a00/manual_full"
r = SeqIO.read(d + "/genome.fa", "fasta"); s = str(r.seq).upper(); bam = pysam.AlignmentFile(d + "/mapped.bam")
cols = {}
for col in bam.pileup(max_depth=100000, stepper="nofilter", min_base_quality=0):
    c = collections.Counter(); ins = 0
    for p in col.pileups:
        if p.is_refskip: continue
        c["-" if p.is_del else p.alignment.query_sequence[p.query_position]] += 1
        ins += p.indel > 0
    cols[col.reference_pos + 1] = (c, ins)
dp = [sum(cols.get(i, ({}, 0))[0].values()) for i in range(1, len(s) + 1)]
print(f"profundidade: min {min(dp)} mediana {int(statistics.median(dp))}; posições com <10: {sum(x < 10 for x in dp)}")
def show(i):
    c, ins = cols.get(i, (collections.Counter(), 0))
    return f"{i} {s[i-1]} {dict(c.most_common())}"
print("ambíguas:"); [print("  ", show(i)) for i, b in enumerate(s, 1) if b not in "ACGT"]
print("maioria difere da montagem (fora das ambíguas) ou indel em >30% das reads:")
n = 0
for i in range(1, len(s) + 1):
    c, ins = cols.get(i, (collections.Counter(), 0)); t = sum(c.values())
    if t and s[i-1] in "ACGT" and (c.most_common(1)[0][0] != s[i-1] or ins / t > 0.3):
        print("  ", show(i), f"ins {ins}/{t}"); n += 1
print("  total", n)
print("trechos dos limites alterados (min prof; menor fração da base montada):")
for lab, a, b in [("ND1 5'", 3130, 3190), ("ND1 3'", 4090, 4125), ("COX3 3'", 9776, 9810), ("ND3 3'", 10185, 10220), ("ND4 5'", 10570, 10625)]:
    f = [(cols[i][0][s[i-1]] / sum(cols[i][0].values()), i) for i in range(a, b + 1) if s[i-1] in "ACGT"]
    print(f"  {lab:8s} {a}..{b} min_prof {min(dp[a-1:b])} min_frac {min(f)[0]:.3f} em {min(f)[1]}")
