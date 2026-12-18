#!/usr/bin/env python3
"""Stream-only END/START audit for the post-RC current sample348 representation."""
import re, sys, subprocess, hashlib
from pathlib import Path

root=Path(__file__).resolve().parents[1]
seq=''.join(x.strip() for x in (root/'artemis_ready/all_species/348_Chiasmocleis_veracruz.fasta').read_text().splitlines() if not x.startswith('>')).upper()
ref=root/'reports/end_start_standardized_current_348/348_end_start_1000bp.fasta'
ref.write_text('>348_END_START_CURRENT_RC\n'+seq[-500:]+seq[:500]+'\n')
r1='/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0009_good_1.fq'
r2='/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0009_good_2.fq'
cmd=['/opt/apps/minimap2/minimap2','-ax','sr','-t','8',str(ref),r1,r2]
proc=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=(root/'reports/end_start_standardized_current_348/348.minimap2.log').open('w'),text=True)
def blocks(pos,cigar):
    cur=pos; out=[]
    for n,o in re.findall(r'(\d+)([MIDNSHP=X])',cigar):
        n=int(n)
        if o in 'M=X': out.append((cur,cur+n-1)); cur+=n
        elif o in 'DN': cur+=n
    return out
d={n:{'all':set(),'mapq30':set(),'unique':set()} for n in (20,30,40)}
pairs={}
for line in proc.stdout:
    if line.startswith('@'): continue
    x=line.rstrip().split('\t')
    if len(x)<6: continue
    q,flag,pos,mq,cigar=x[0],int(x[1]),int(x[3]),int(x[4]),x[5]
    if pos==0 or cigar=='*': continue
    bs=blocks(pos,cigar)
    for n in (20,30,40):
        if any(a<=501-n and b>=500+n for a,b in bs):
            d[n]['all'].add(q)
            if mq>=30: d[n]['mapq30'].add(q)
            if seq.count(seq[-n:])==1 and seq.count(seq[:n])==1: d[n]['unique'].add(q)
    pairs.setdefault(q,[]).append((flag,mq,bs))
rc=proc.wait()
pair_counts=[0,0,0]
for rs in pairs.values():
    if len(rs)<2: continue
    left=any(any(a<=500<=b for a,b in z[2]) for z in rs)
    right=any(any(a<=501<=b for a,b in z[2]) for z in rs)
    if left and right:
        pair_counts[0]+=1
        pair_counts[1]+=int(all(z[0]&2 for z in rs))
        pair_counts[2]+=int(all(z[1]>=30 for z in rs))
out=root/'reports/end_start_standardized_current_348/348_current_result.tsv'
with out.open('w') as h:
    h.write('sample\tselected_sequence\tbp\tsequence_sha256\tjunction_reference\tr1\tr2\tanchor\tspanning_qnames\tmapq30_qnames\tunique_qnames\tjunction_compatible_pairs\tproper_pairs\tmapq30_pairs\treturn_code\n')
    for n in (20,30,40):
        h.write(f'348\tartemis_ready/all_species/348_Chiasmocleis_veracruz.fasta\t{len(seq)}\t{hashlib.sha256(seq.encode()).hexdigest()}\t{ref.relative_to(root)}\t{r1}\t{r2}\t{n}\t{len(d[n]["all"])}\t{len(d[n]["mapq30"])}\t{len(d[n]["unique"])}\t{pair_counts[0]}\t{pair_counts[1]}\t{pair_counts[2]}\t{rc}\n')
print(out)
for n in (20,30,40): print(n,len(d[n]['all']),len(d[n]['mapq30']),len(d[n]['unique']))
