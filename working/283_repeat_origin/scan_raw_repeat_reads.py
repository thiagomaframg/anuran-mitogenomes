#!/usr/bin/env python3
"""Read-only raw PE150 motif scan for sample 283; writes diagnostics only."""
from pathlib import Path
from collections import Counter, defaultdict
import re, csv, hashlib

ROOT=Path('/home/thiagomafra/projetos/mitogenomas/anuros/mitogenome_pipeline')
C013=ROOT/'pilot/Phyllodytes maculosus/novoplasty_unfiltered_optimization/seed_B/k33Contigs_1_CO784_283_unfiltered_Seed_B_k33.fasta'
R1=Path('/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0004_good_1.fq')
R2=Path('/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0004_good_2.fq')
OUT=ROOT/'working/283_repeat_origin'
MOTIF='CTAGAGCATAGTATGCA'
COMP=str.maketrans('ACGT','TGCA')
RC=MOTIF.translate(COMP)[::-1]

def fasta_seq(p):
    return ''.join(x.strip() for x in p.read_text().splitlines() if not x.startswith('>')).upper()

def normq(s):
    q=s.split()[0].lstrip('@')
    return re.sub(r'/[12]$', '', q)

def readfq(p):
    with p.open() as f:
        while True:
            h=f.readline()
            if not h: break
            seq=f.readline().strip().upper(); f.readline(); qual=f.readline().strip()
            yield normq(h),seq,qual

def max_run(s, motif):
    best=0; bestpos=-1
    i=s.find(motif)
    while i>=0:
        n=1; j=i+len(motif)
        while s[j:j+len(motif)]==motif:
            n+=1; j+=len(motif)
        if n>best: best,bestpos=n,i
        i=s.find(motif,i+1)
    return best,bestpos

def near_hits(s, motif, maxmm=1):
    # Count 17-mers within Hamming distance <=1; diagnostic, not a mapping call.
    z=[]
    seeds=(motif[:8],motif[8:])
    starts=set()
    for seed in seeds:
        j=s.find(seed)
        while j>=0:
            for k in range(j-len(motif)+1,j+len(seed)):
                if 0<=k<=len(s)-len(motif): starts.add(k)
            j=s.find(seed,j+1)
    for i in sorted(starts):
        w=s[i:i+len(motif)]
        if sum(a!=b for a,b in zip(w,motif))<=maxmm: z.append(i)
    return z

seq=fasta_seq(C013)
digest=hashlib.sha256(seq.encode()).hexdigest()
hits={1:{},2:{}}
totals=Counter(); classes=Counter(); qname_side=defaultdict(set); maxcopies=Counter(); exact_seq_classes=Counter(); variant_positions=Counter()
paths={1:R1,2:R2}
for side,p in paths.items():
    for q,s,qual in readfq(p):
        totals[f'R{side}_reads']+=1
        orientations=[]
        copies=[]
        for orient,m in [('F',MOTIF),('RC',RC)]:
            c,pos=max_run(s,m)
            if c:
                orientations.append(orient); copies.append((c,orient,pos))
                for k in range(1,5):
                    if m*k in s: exact_seq_classes[(side,orient,k)]+=1
        nearF=near_hits(s,MOTIF,1); nearRC=near_hits(s,RC,1)
        near=bool(nearF or nearRC)
        if copies or near:
            hits[side][q]={'copies':max([x[0] for x in copies] or [0]),'orientation':','.join(sorted(set(orientations))) or 'VARIANT_ONLY','near':near,'sequence':s,'quality':qual}
            qname_side[q].add(side)
            maxcopies[(side,max([x[0] for x in copies] or [0]))]+=1
            if copies: classes[f'R{side}_exact_motif_read']+=1
            if near: classes[f'R{side}_near_motif_le1_read']+=1
            if any(c>=2 for c,o,pos in copies): classes[f'R{side}_2plus_exact_tandem_read']+=1
            if any(c>=3 for c,o,pos in copies): classes[f'R{side}_3plus_exact_tandem_read']+=1
            if any(c>=4 for c,o,pos in copies): classes[f'R{side}_4plus_exact_tandem_read']+=1
            if len(s)>=len(MOTIF)*2 and any(m*2 in s for m in (MOTIF,RC)): classes[f'R{side}_exact_2copy_concat']+=1
            if len(s)>=len(MOTIF)*3 and any(m*3 in s for m in (MOTIF,RC)): classes[f'R{side}_exact_3copy_concat']+=1
            if len(s)>=len(MOTIF)*4 and any(m*4 in s for m in (MOTIF,RC)): classes[f'R{side}_exact_4copy_concat']+=1

both={q for q,sides in qname_side.items() if sides=={1,2}}
one={q for q,sides in qname_side.items() if len(sides)==1}
for q in qname_side: classes['unique_repeat_QNAMEs']+=1
classes['both_mates_repeat_QNAMEs']=len(both)
classes['one_mate_repeat_QNAMEs']=len(one)

# Exact tandem tract in the C013 reference, retaining longest local tract.
tracts=[]; i=0
for ori,m in [('F',MOTIF),('RC',RC)]:
    for s0 in range(len(seq)-len(m)+1):
        if seq[s0:s0+len(m)]!=m: continue
        n=1; j=s0+len(m)
        while seq[j:j+len(m)]==m: n+=1; j+=len(m)
        if n>=2: tracts.append((n,s0,j,ori))
tract=max(tracts,key=lambda x:x[0]) if tracts else (0,0,0,'NA')

with (OUT/'283_repeat_raw_read_evidence.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['metric','value','notes'])
    w.writerow(['C013_normalized_sha256',digest,'expected identity check'])
    w.writerow(['motif',MOTIF,'17-bp tandem motif'])
    w.writerow(['reverse_complement',RC,'searched in reads'])
    w.writerow(['C013_longest_exact_tandem_copies',tract[0],'one-based region below'])
    w.writerow(['C013_repeat_start_1based',tract[1]+1,'longest exact tract'])
    w.writerow(['C013_repeat_end_1based',tract[2],'inclusive'])
    for k,v in sorted(totals.items()): w.writerow([k,v,'raw FASTQ records scanned'])
    for k,v in sorted(classes.items()): w.writerow([k,v,'unique records/QNAMEs according to metric'])
    for (side,ori,k),v in sorted(exact_seq_classes.items()): w.writerow([f'R{side}_{ori}_exact_{k}copies',v,'reads containing concatenated exact motif'])
    for side in (1,2):
        for n in range(1,10): w.writerow([f'R{side}_reads_with_at_least_{n}_exact_consecutive_copies',sum(1 for d in hits[side].values() if d['copies']>=n),'deduplicated read records'])

with (OUT/'repeat_qnames.txt').open('w') as f:
    for q in sorted(qname_side): f.write(q+'\n')
with (OUT/'repeat_read_hits.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['qname','mate','exact_copies','orientation','near_variant_le1','sequence'])
    for side in (1,2):
        for q,d in hits[side].items(): w.writerow([q,side,d['copies'],d['orientation'],'YES' if d['near'] else 'NO',d['sequence']])

print('C013_SHA256',digest)
print('REPEAT_TRACT_1BASED',tract[1]+1,tract[2],'COPIES',tract[0],'ORIENTATION',tract[3])
print('READS_SCANNED',dict(totals))
print('COUNTS',dict(classes))
print('QNAME_TOTAL',len(qname_side),'BOTH_MATES',len(both))
