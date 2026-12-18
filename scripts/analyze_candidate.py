#!/usr/bin/env python3
import gzip,sys,statistics,collections
from pathlib import Path
import pysam
ref=Path(sys.argv[1]); bam=Path(sys.argv[2]); out=Path(sys.argv[3]); out.mkdir(parents=True,exist_ok=True)
seq=''.join(x.strip() for x in ref.read_text().splitlines() if not x.startswith('>')); n=len(seq)
d=[0]*n
with pysam.AlignmentFile(str(bam),'rb') as f:
 for col in f.pileup(stepper='all',truncate=True,contig=f.references[0],start=0,end=n,min_base_quality=0):
  if col.reference_pos<n:d[col.reference_pos]=col.nsegments
with (out/'coverage.tsv').open('w') as h:
 h.write('chrom\tstart\tend\tdepth\n')
 i=0
 while i<n:
  j=i+1
  while j<n and d[j]==d[i]:j+=1
  h.write(f'Contig1\t{i}\t{j}\t{d[i]}\n'); i=j
gaps=[];i=0
while i<n:
 if d[i]>0:i+=1;continue
 j=i+1
 while j<n and d[j]==0:j+=1
 gaps.append((i+1,j,j-i));i=j
(out/'gaps.tsv').write_text('start\tend\tlength\n'+'\n'.join(f'{a}\t{b}\t{c}' for a,b,c in gaps)+'\n')
vals=sorted(d)
summary={'length':n,'gaps':len(gaps),'gap_bases':sum(x[2] for x in gaps),'min':min(d),'median':statistics.median(vals),'mean':statistics.mean(d),'max':max(d)}
for x in [1,5,10,20]:summary[f'pct_{x}x']=100*sum(v>=x for v in d)/n
(out/'depth_summary.tsv').write_text('\n'.join(f'{k}\t{v}' for k,v in summary.items())+'\n')
Path(out/'depth_histogram.tsv').write_text('depth\tpositions\n'+'\n'.join(f'{k}\t{v}' for k,v in sorted(collections.Counter(d).items()))+'\n')
