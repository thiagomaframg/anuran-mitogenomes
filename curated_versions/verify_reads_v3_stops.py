"""Suporte das reads no final (30 nt antes do fim antigo até o novo fim) de cada CDS alterado. BAMs de map_full_v3.sh."""
import csv, collections, statistics, pysam
from Bio import SeqIO
def column(bam, name, pos):
    c = collections.Counter(); ins = 0
    for col in bam.pileup(name, pos - 1, pos, truncate=True, min_base_quality=0, max_depth=100000, stepper="nofilter"):
        for p in col.pileups:
            if p.is_refskip: continue
            c["-" if p.is_del else p.alignment.query_sequence[p.query_position]] += 1
            ins += p.indel > 0
    return c, ins
print("sample\tgene\tfrom\tto\tmin_depth\tmedian_depth\tmajority_differs\tmin_ref_frac\tpos_min\tmax_ins_frac\tstop_bases_frac")
for row in csv.DictReader(open("curated_versions/changes_v3_stops.tsv"), delimiter="\t"):
    n, g = row["sample"], row["gene"]
    oa, ob = map(int, row["old_location"].split("..")); a, b = map(int, row["new_location"].split(".."))
    minus = row["strand"] == "-"
    lo, hi = (a, oa + 30) if minus else (ob - 30, b)
    L = 1 if row["stop"] == "T incompleto" else 3
    stop = range(a, a + L) if minus else range(b - L + 1, b + 1)
    d = f"mitocurator_runs/manual_full/{n}"
    r = SeqIO.read(d + "/genome.fa", "fasta"); s = str(r.seq).upper(); bam = pysam.AlignmentFile(d + "/mapped.bam")
    dp = []; diff = []; mf = (1, None); mi = 0; st = []
    for pos in range(lo, hi + 1):
        c, ins = column(bam, r.id, pos); t = sum(c.values()); dp.append(t)
        if not t: diff.append((pos, s[pos - 1], "sem reads")); continue
        f = c[s[pos - 1]] / t
        if c.most_common(1)[0][0] != s[pos - 1]: diff.append((pos, s[pos - 1], dict(c)))
        if f < mf[0]: mf = (f, pos)
        mi = max(mi, ins / t)
        if pos in stop: st.append(round(f, 2))
    print(n, g, lo, hi, min(dp), int(statistics.median(dp)), diff[:5] or 0, round(mf[0], 3), mf[1], round(mi, 3), st, sep="\t")
