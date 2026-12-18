#!/usr/bin/env python3
from pathlib import Path
import csv
root=Path('/home/thiagomafra/projetos/mitogenomas/anuros/mitogenome_pipeline/working/283_repeat_origin')
reads={}
for line in (root/'junction_subset.sam').open():
 f=line.rstrip('\n').split('\t')
 if len(f)<11: continue
 q=f[0]; flag=int(f[1])
 if flag & (0x100|0x800): continue
 mate=1 if flag & 0x40 else 2 if flag & 0x80 else 0
 if mate not in (1,2): continue
 reads.setdefault(q,{})[mate]=(f[9],f[10])
with (root/'junction_subset_R1.fastq').open('w') as a,(root/'junction_subset_R2.fastq').open('w') as b:
 n=0; missing=[]
 for q,pair in reads.items():
  if 1 not in pair or 2 not in pair: missing.append(q); continue
  for out,m in ((a,1),(b,2)):
   s,qual=pair[m]; out.write(f'@{q}/{m}\n{s}\n+\n{qual}\n')
  n+=1
print('paired_qnames',n,'missing_mate',len(missing),'records',2*n)
