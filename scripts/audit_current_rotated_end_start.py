#!/usr/bin/env python3
"""Current-sequence END/START checks for the four 12S-rotated records."""
import re, subprocess, hashlib, csv
from pathlib import Path
R=Path(__file__).resolve().parents[1]; O=R/'reports/end_start_standardized_current_rotated'; O.mkdir(exist_ok=True)
S=[('79','Sphaenorhynchus palustris','079_Sphaenorhynchus_palustris','Unknown_CO784-001R0001_good_1.fq','Unknown_CO784-001R0001_good_2.fq'),('341','Dasypops schirchi','341_Dasypops_schirchi','Unknown_CO784-001R0007_good_1.fq','Unknown_CO784-001R0007_good_2.fq'),('342','Stereocyclops incrassatus','342_Stereocyclops_incrassatus','Unknown_CO784-001R0008_good_1.fq','Unknown_CO784-001R0008_good_2.fq'),('355','Stereocyclops histrio','355_Stereocyclops_histrio','Unknown_CO784-001R0010_good_1.fq','Unknown_CO784-001R0010_good_2.fq')]
BASE='/data/reads/mitogenomas/anuros/good_reads/'
def blocks(pos,c):
 cur=pos; out=[]
 for n,o in re.findall(r'(\d+)([MIDNSHP=X])',c):
  n=int(n)
  if o in 'M=X':out.append((cur,cur+n-1));cur+=n
  elif o in 'DN':cur+=n
 return out
rows=[]
for sid,sp,stem,n1,n2 in S:
 seq=''.join(x.strip() for x in (R/'artemis_ready/all_species'/f'{stem}.fasta').read_text().splitlines() if not x.startswith('>')).upper(); h=hashlib.sha256(seq.encode()).hexdigest(); ref=O/f'{sid}_end_start_1000bp.fasta'; ref.write_text(f'>{sid}_END_START_CURRENT\n'+seq[-500:]+seq[:500]+'\n')
 d={n:{'all':set(),'mq':set(),'unique':set()} for n in (20,30,40)}; pairs={}; log=(O/f'{sid}.minimap2.log').open('w'); cmd=['/opt/apps/minimap2/minimap2','-ax','sr','-t','8',str(ref),BASE+n1,BASE+n2]
 p=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=log,text=True)
 for line in p.stdout:
  if line.startswith('@'):continue
  x=line.rstrip().split('\t');
  if len(x)<6:continue
  q,flag,pos,mq,c=x[0],int(x[1]),int(x[3]),int(x[4]),x[5]
  if pos==0 or c=='*':continue
  bs=blocks(pos,c)
  for n in (20,30,40):
   if any(a<=501-n and b>=500+n for a,b in bs):
    d[n]['all'].add(q)
    if mq>=30:d[n]['mq'].add(q)
    if seq.count(seq[-n:])==1 and seq.count(seq[:n])==1:d[n]['unique'].add(q)
  pairs.setdefault(q,[]).append((flag,mq,bs))
 rc=p.wait();log.close(); pa=pp=pm=0
 for rs in pairs.values():
  if len(rs)<2:continue
  if any(any(a<=500<=b for a,b in z[2]) for z in rs) and any(any(a<=501<=b for a,b in z[2]) for z in rs):
   pa+=1;pp+=int(all(z[0]&2 for z in rs));pm+=int(all(z[1]>=30 for z in rs))
 out=O/f'{sid}_current_result.tsv'
 with out.open('w') as f:
  w=csv.writer(f,delimiter='\t'); w.writerow(['sample','species','selected_fasta','bp','sequence_sha256','junction_reference','r1','r2','anchor','spanning_qnames','mapq30_qnames','unique_qnames','compatible_pairs','proper_pairs','mapq30_pairs','return_code'])
  for n in (20,30,40):w.writerow([sid,sp,f'artemis_ready/all_species/{stem}.fasta',len(seq),h,str(ref.relative_to(R)),BASE+n1,BASE+n2,n,len(d[n]['all']),len(d[n]['mq']),len(d[n]['unique']),pa,pp,pm,rc])
 rows.append(out)
print('\n'.join(map(str,rows)))
