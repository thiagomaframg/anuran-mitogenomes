#!/usr/bin/env python3
from pathlib import Path
from collections import Counter,defaultdict
import csv,re
ROOT=Path('/home/thiagomafra/projetos/mitogenomas/anuros/mitogenome_pipeline')
files=[Path('/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0005_good_1.fq'),Path('/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0005_good_2.fq')]
M='CTAGAGCATAGTATGCA'; RC=M.translate(str.maketrans('ACGT','TGCA'))[::-1]
def near(s,m):
 starts=set()
 for seed in (m[:8],m[8:]):
  i=s.find(seed)
  while i>=0:
   starts.update(k for k in range(i-len(m)+1,i+len(seed)) if 0<=k<=len(s)-len(m));i=s.find(seed,i+1)
 return [i for i in starts if sum(a!=b for a,b in zip(s[i:i+len(m)],m))<=1]
rows=[]
for i,p in enumerate(files,1):
 c=Counter();qs=set();q2=set();maxcp=0
 with p.open() as f:
  while True:
   h=f.readline()
   if not h:break
   s=f.readline().strip().upper();f.readline();f.readline();q=h[1:].split()[0].removesuffix('/1').removesuffix('/2')
   orientation=[];cp=0
   for m,o in ((M,'F'),(RC,'RC')):
    j=s.find(m)
    while j>=0:
     n=0;k=j
     while s[k:k+len(m)]==m:n+=1;k+=len(m)
     cp=max(cp,n);j=s.find(m,j+1)
    if near(s,m):orientation.append(o)
   if orientation:
    c['reads_near_le1']+=1;qs.add(q);maxcp=max(maxcp,cp)
    for o in orientation:c[o]+=1
    if cp>=2:c['reads_2plus_exact_copies']+=1
    if cp>=3:c['reads_3plus_exact_copies']+=1
    if cp>=4:c['reads_4plus_exact_copies']+=1
 rows.append([284,p.name,f'R{i}',c['reads_near_le1'],len(qs),c['F'],c['RC'],c['reads_2plus_exact_copies'],c['reads_3plus_exact_copies'],c['reads_4plus_exact_copies'],maxcp])
out=ROOT/'working/283_repeat_origin/284_raw_motif_comparison.tsv'
with out.open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['sample','read_file','mate','reads_exact_or_1mm','unique_QNAMEs','forward_motif_reads','reverse_complement_motif_reads','reads_2plus_exact_copies','reads_3plus_exact_copies','reads_4plus_exact_copies','max_exact_copies_in_read']);w.writerows(rows)
print(rows)
