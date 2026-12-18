#!/usr/bin/env python3
"""Summarize translated PCG read hits and export deduplicated paired reads."""
from collections import defaultdict
from pathlib import Path
import csv, re
root=Path('working/283_missing_gene_rescue')
pcgs=['ND1','ND2','COX2','ATP8','ND3','CYTB']
protein_lengths={}; cur=None; seqlen=0
with (root/'missing_pcg_protein_probes.fasta').open() as f:
    for line in f:
        line=line.strip()
        if line.startswith('>'):
            if cur is not None: protein_lengths[cur]=seqlen
            cur=line[1:];seqlen=0
        else: seqlen+=len(line)
if cur is not None: protein_lengths[cur]=seqlen
hits=defaultdict(list); q_by_gene=defaultdict(set); ref_cov=defaultdict(lambda:defaultdict(set))
for mate in (1,2):
    with (root/f'protein_hits_R{mate}.tsv').open() as f:
        for line in f:
            x=line.rstrip().split('\t')
            if len(x)<10: continue
            q,sid,pid,alen,qs,qe,ss,se,ev,bs=x
            gene=sid.split('|')[-2]
            if gene not in pcgs: continue
            pid=float(pid); alen=int(alen); ev=float(ev); ss=int(ss); se=int(se)
            # Exploratory but conservative translated-read filter: >=20 aa, >=35% identity, E<=1e-3.
            if alen<20 or pid<35 or ev>1e-3: continue
            hits[gene].append((q,mate,sid,pid,alen,int(qs),int(qe),ss,se,ev,float(bs)))
            q_by_gene[gene].add(q)
            ref= sid.split('|')[0]
            for aa in range(min(ss,se),max(ss,se)+1): ref_cov[(gene,ref)][aa].add(q)

with (root/'protein_read_search_summary.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['gene','reference','unique_read_QNAMEs','R1_QNAMEs','R2_QNAMEs','paired_QNAMEs','reference_aa_covered','reference_aa_length','coverage_fraction','distinct_100aa_bins','mean_identity_pct','max_bitscore','threshold'])
    for gene in pcgs:
        refs=sorted({x[2].split('|')[0] for x in hits[gene]})
        for ref in refs:
            h=[x for x in hits[gene] if x[2].split('|')[0]==ref]
            qs={x[0] for x in h}; r1={x[0] for x in h if x[1]==1};r2={x[0] for x in h if x[1]==2}
            covered=ref_cov[(gene,ref)]; ref_len=protein_lengths[f'{ref}|{gene}|aa']
            bins={((aa-1)//100) for aa in covered}
            w.writerow([gene,ref,len(qs),len(r1),len(r2),len(qs & r1 & r2),len(covered),ref_len,f'{len(covered)/ref_len:.4f}',len(bins),f'{sum(x[3] for x in h)/len(h):.2f}',f'{max(x[10] for x in h):.1f}','>=20 aa; >=35% identity; E<=1e-3'])

qset=set()
for g in pcgs:qset |= q_by_gene[g]
with (root/'selected_qnames.txt').open() as f:qset |= {x.strip().split()[0] for x in f if x.strip()}
(root/'selected_qnames_all.txt').write_text(''.join(q+'\n' for q in sorted(qset)))

# Export exact original FASTQ records by QNAME in one pass per mate.
reads=Path('/data/reads/mitogenomas/anuros/good_reads')
fpaths=[reads/'Unknown_CO784-001R0004_good_1.fq',reads/'Unknown_CO784-001R0004_good_2.fq']
outs=[root/'rescue_all_R1.fastq',root/'rescue_all_R2.fastq']
found=[]
for mate,(src,dst) in enumerate(zip(fpaths,outs),1):
    n=0
    with src.open() as inp,dst.open('w') as out:
        while True:
            h=inp.readline()
            if not h:break
            seq=inp.readline(); plus=inp.readline();qual=inp.readline()
            q=h[1:].split()[0].removesuffix('/1').removesuffix('/2')
            if q in qset:
                out.write(h);out.write(seq);out.write(plus);out.write(qual);n+=1
    found.append(n)
print(f'protein_qnames={sum(len(q_by_gene[g]) for g in pcgs)} union_qnames={len(qset)} extracted_R1={found[0]} extracted_R2={found[1]}')
