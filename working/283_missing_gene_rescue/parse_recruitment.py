#!/usr/bin/env python3
"""Summarize Bowtie2 probe recruitment and export query-supported PE pairs."""
from collections import defaultdict
from pathlib import Path
import csv, re

root=Path('working/283_missing_gene_rescue')
def gene_of(r):
    p=r.split('|')
    if len(p)>=3: return p[-2]
    return p[0]
def cigar_stats(c):
    nums=re.findall(r'(\d+)([MIDNSHP=X])',c)
    aln=sum(int(n) for n,op in nums if op in 'M=X')
    ref=sum(int(n) for n,op in nums if op in 'MDN=X')
    return aln,ref
gene_q=defaultdict(set); gene_read=defaultdict(set); gene_refs=defaultdict(set); gene_positions=defaultdict(lambda:defaultdict(int)); gene_identity=[]
q_records=defaultdict(dict); q_probes=defaultdict(set)
with (root/'probe_reads.sam').open() as fh:
    for line in fh:
        if line.startswith('@'): continue
        a=line.rstrip('\n').split('\t')
        if len(a)<11: continue
        q,flag_s,r,pos_s,mapq_s,cigar=a[:6]; flag=int(flag_s)
        if flag & 4: continue
        mapq=int(mapq_s); pos=int(pos_s); aln,refspan=cigar_stats(cigar)
        if aln==0: continue
        gene=gene_of(r); is_trna=gene.startswith('tRNA-'); is_edge=gene.startswith('C013_')
        threshold=30 if is_trna else (40 if is_edge else 45)
        nm=next((int(x[5:]) for x in a[11:] if x.startswith('NM:i:')),aln)
        ident=max(0,(aln-nm)/aln)
        if aln<threshold or ident<0.65: continue
        mate=1 if flag&64 else (2 if flag&128 else 0)
        gene_q[gene].add(q); gene_read[gene].add((q,mate)); gene_refs[gene].add(r)
        for z in range(pos,min(pos+refspan,pos+aln)):
            gene_positions[gene][z]+=1
        gene_identity.append((gene,aln,ident,q,mate,r))
        q_probes[q].add(gene)
        # Keep original sequencing orientation for paired assembly.
        seq=a[9]; qual=a[10]
        if flag&16:
            trans=str.maketrans('ACGTNacgtn','TGCANtgcan')
            seq=seq.translate(trans)[::-1]; qual=qual[::-1]
        old=q_records[q].get(mate)
        if old is None or aln>old[2]: q_records[q][mate]=(seq,qual,aln)

with (root/'read_recruitment.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['target_gene_or_region','matching_reads','unique_QNAMEs','paired_QNAMEs','R1_QNAMEs','R2_QNAMEs','reference_probes','reference_coverage_bp_union','best_read_identity','read_alignment_spans_multiple_regions','threshold'])
    for gene in sorted(gene_q):
        qs=gene_q[gene]; r1=sum((q,1) in gene_read[gene] for q in qs); r2=sum((q,2) in gene_read[gene] for q in qs)
        pairs=sum((q,1) in gene_read[gene] and (q,2) in gene_read[gene] for q in qs)
        cov=sum(1 for p,n in gene_positions[gene].items() if n)
        best=max((x[2] for x in gene_identity if x[0]==gene),default=0)
        multi='YES' if len(gene_refs[gene])>1 else 'NO'
        w.writerow([gene,len(gene_read[gene]),len(qs),pairs,r1,r2,','.join(sorted(gene_refs[gene])),cov,f'{best:.4f}',multi,'aligned>=30 nt tRNA / >=45 nt PCG / >=40 edge; identity>=65%; local'])

selected=set(q_probes)
(root/'selected_qnames.txt').write_text(''.join(q+'\n' for q in sorted(selected)))
with (root/'rescue_R1.fastq').open('w') as f1, (root/'rescue_R2.fastq').open('w') as f2:
    for q in sorted(selected):
        rec=q_records[q]
        for mate,fh in ((1,f1),(2,f2)):
            if mate in rec:
                seq,qual,_=rec[mate]
                fh.write(f'@{q}/{mate}\n{seq}\n+\n{qual}\n')
with (root/'rescue_read_pool.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['QNAME','matching_probe_targets','R1_exported','R2_exported'])
    for q in sorted(selected):w.writerow([q,','.join(sorted(q_probes[q])),int(1 in q_records[q]),int(2 in q_records[q])])
print(f'selected_qnames={len(selected)} paired_records={sum(1 in q_records[q] and 2 in q_records[q] for q in selected)} R1={sum(1 in q_records[q] for q in selected)} R2={sum(2 in q_records[q] for q in selected)}')
