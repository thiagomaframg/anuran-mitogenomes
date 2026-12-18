#!/usr/bin/env python3
import csv,hashlib,re,subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1]; O=R/'reports'/'end_start_standardized'; inp=R/'reports'/'mitogenome_end_start_standardized_test.tsv'
SM='/opt/apps/GeneMark-ETP/tools/samtools'
def seq(p): return ''.join(x.strip() for x in Path(p).read_text().splitlines() if not x.startswith('>')).upper()
def cig(c): return [(int(n),o) for n,o in re.findall(r'(\d+)([MIDNSHP=X])',c)]
def blocks(pos,c):
 r=pos; z=[]
 for n,o in cig(c):
  if o in 'M=X': z.append((r,r+n-1)); r+=n
  elif o in 'DN':r+=n
 return z
def recal(bam,s):
 d={n:{'all':set(),'mq':set(),'uni':set()} for n in (20,30,40)}
 for l in subprocess.check_output([SM,'view','-F','2308',str(bam)],text=True).splitlines():
  x=l.split('\t');
  if len(x)<6 or x[3]=='0' or x[5]=='*':continue
  q,pos,mq,c=x[0],int(x[3]),int(x[4]),x[5]; bs=blocks(pos,c)
  for n in (20,30,40):
   if any(a<=501-n and b>=500+n for a,b in bs):
    d[n]['all'].add(q)
    if mq>=30:d[n]['mq'].add(q)
    # Each flank must be unique in the full selected sequence.
    if s.count(s[-n:])==1 and s.count(s[:n])==1:d[n]['uni'].add(q)
 return d
rows=list(csv.DictReader(inp.open(),delimiter='\t')); final=[]
for r in rows:
 s=seq(R/r['selected_fasta']); d=recal(O/(r['sample']+'.sorted.bam'),s)
 for n in (20,30,40):
  r[f'spanning_anchor{n}']=len(d[n]['all']); r[f'spanning_anchor{n}_mapq30']=len(d[n]['mq']); r[f'spanning_anchor{n}_unique']=len(d[n]['uni'])
 r['junction_compatible_pairs_mapq30']=r['junction_compatible_pairs_mapq30']
 # Conservative standardized classification: specific read spanning at MAPQ>=30 at >=20 bp on both unique flanks.
 specific=len(d[20]['uni'])>0 and len(d[20]['mq'])>0
 if r['sample']=='283': cls='FRAGMENTED_TOPOLOGY_UNRESOLVED'
 elif specific: cls='CIRCULAR_SUPPORTED'
 else: cls='TOPOLOGY_UNRESOLVED'
 r['junction_specificity']='UNIQUE_JUNCTION_SUPPORT' if specific else ('REPEAT_ASSOCIATED_SUPPORT' if len(d[20]['mq'])>0 else 'NON_SPECIFIC_REPEAT_MAPPING')
 r['repeat_context']='UNKNOWN (diagnostic end/start reference; no repeat-specific transfer)' if r['sample'] not in ('164','284') else 'REPEAT_RELEVANT_INTERNAL_CONTEXT; end/start specificity tested separately'
 r['historical_classification']='REPRODUCED' if r['sample'] in ('79','341','342','355') and specific else 'NOT_REPRODUCED_OR_NOT_PREVIOUSLY_SUPPORTED'
 r['standardized_classification']=cls
 r['notes']='Specific spanning read requires continuous alignment across artificial 500|501 with unique 20-bp flanks and MAPQ>=30; paired-end support is secondary.'
 final.append(r)
fields=list(final[0]); out=R/'reports'/'mitogenome_end_start_standardized_test.tsv'
with out.open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields,delimiter='\t'); w.writeheader(); w.writerows(final)
print(out)
