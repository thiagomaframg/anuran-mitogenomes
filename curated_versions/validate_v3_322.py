"""Valida a v3 da 322 contra a v2_stops e confere o suporte das reads (BAM de map_full_v3.sh)."""
import collections, statistics, pysam
from Bio import SeqIO
a = SeqIO.read("curated_versions/322/322_Thoropa_miliaris_v2_stops.gb", "genbank")
b = SeqIO.read("curated_versions/322/322_Thoropa_miliaris_v3_ND4L_ND4.gb", "genbank")
key = lambda x: (x.type, str(x.location), str(sorted(x.qualifiers.items())))
ka = collections.Counter(map(key, a.features))
print(f"sequência idêntica {a.seq == b.seq} | features {len(a.features)}->{len(b.features)}")
for x in b.features:
    if not ka[key(x)]:
        s = x.extract(b.seq); p = str(s.translate(table=2)) if x.type == "CDS" else ""
        extra = f"{len(p.rstrip('*'))} aa | início {s[:3]} fim {s[-3:]} | tradução confere {x.qualifiers['translation'][0].replace(' ', '') == p.rstrip('*')}" if p else ""
        print("  alterada:", x.type, x.location, extra)
bad = []
for x in b.features:
    if x.type == "CDS":
        s = str(x.extract(b.seq)); m = len(s) % 3
        if not ((m == 0 and s[-3:] in ("TAA", "TAG", "AGA", "AGG")) or (m == 1 and s[-1] == "T") or (m == 2 and s[-2:] == "TA")):
            bad.append(x.qualifiers["gene"][0])
print("CDS sem stop:", bad or "nenhum")
d = "mitocurator_runs/manual_full/322"
r = SeqIO.read(d + "/genome.fa", "fasta"); s = str(r.seq).upper(); bam = pysam.AlignmentFile(d + "/mapped.bam")
assert s == str(b.seq).upper()
print("intervalo\tmin_depth\tmediana\tmaioria_difere\tmin_frac_ref\tposição\tmax_frac_ins")
# ND1 e ND6 não foram alterados: conferidos para a decisão do usuário
for g, lo, hi in (("ND4L", 10165, 10464), ("ND4", 10458, 11822), ("ND1", 3036, 3996), ("ND6", 13784, 14278)):
    dp, diff, mf, mi = [], [], (1, None), 0
    for pos in range(lo, hi + 1):
        c, ins = collections.Counter(), 0
        for col in bam.pileup(r.id, pos - 1, pos, truncate=True, min_base_quality=0, max_depth=100000, stepper="nofilter"):
            for p in col.pileups:
                if p.is_refskip: continue
                c["-" if p.is_del else p.alignment.query_sequence[p.query_position]] += 1
                ins += p.indel > 0
        t = sum(c.values()); dp.append(t)
        if not t: diff.append(pos); continue
        f = c[s[pos - 1]] / t
        if c.most_common(1)[0][0] != s[pos - 1]: diff.append((pos, dict(c)))
        if f < mf[0]: mf = (f, pos)
        mi = max(mi, ins / t)
    print(f"{g} {lo}..{hi}", min(dp), int(statistics.median(dp)), diff[:5] or 0, round(mf[0], 3), mf[1], round(mi, 3), sep="\t")
