"""Profundidade, reads/pares atravessando cada posição e discordâncias nos dois blocos. Não altera nada."""
import pysam, collections, statistics
from Bio import SeqIO
d = "mitocurator_runs/283_manual/"; bam = pysam.AlignmentFile(d + "two_blocks.bam")
g = {r.id: str(r.seq).upper() for r in SeqIO.parse(d + "two_blocks.fa", "fasta")}
for c, end in [("C013", 12300), ("L8026", len(g["L8026"]))]:
    dp = [0] * end; span = [0] * end; diff = []
    for r in bam.fetch(c, 0, end):
        if r.mapq < 20: continue
        for x, y in r.get_blocks():
            for i in range(x, min(y, end)): dp[i] += 1
            for i in range(x + 20, min(y - 20, end)): span[i] += 1
    for col in bam.pileup(c, 0, end, truncate=True, stepper="nofilter", min_base_quality=13, min_mapping_quality=20, max_depth=100000):
        cnt = collections.Counter(); ins = 0
        for p in col.pileups:
            if p.is_refskip: continue
            cnt["-" if p.is_del else p.alignment.query_sequence[p.query_position]] += 1; ins += p.indel > 0
        t = sum(cnt.values()); i = col.reference_pos
        if t >= 10 and g[c][i] in "ACGT" and (cnt.most_common(1)[0][0] != g[c][i] or ins / t > 0.5): diff.append((i + 1, g[c][i], dict(cnt.most_common(3))))
    inner = range(150, end - 150); worst = min(inner, key=lambda i: span[i])
    pairs = len({r.query_name for r in bam.fetch(c, max(0, worst - 600), worst) if r.is_proper_pair and r.mapq >= 20 and r.template_length > 0
                 and r.reference_start < worst - 19 and r.reference_start + r.template_length > worst + 21})
    print(f"{c} 1..{end}: prof mediana {int(statistics.median(dp))}, mínimo interno {min(dp[i] for i in inner)}; "
          f"menor nº de reads atravessando (âncora 20 nt) {span[worst]} na posição {worst + 1}, com {pairs} pares próprios sobre ela")
    print(f"   maioria difere da montagem: {len(diff)} {diff[:6]}")
