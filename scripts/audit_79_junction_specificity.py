#!/usr/bin/env python3
import csv,subprocess,re,collections,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'working/79_circular_junction'
def seq(p):return ''.join(x.strip() for x in Path(p).read_text().splitlines() if not x.startswith('>')).upper()
def rc(s):return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
def sites(q,s):
 n=0
 for t in {q,rc(q)}:
  p=(s+s).find(t)
  while 0<=p<len(s):n+=1;p=(s+s).find(t,p+1)
 return n
out=[];detail=[]
for r in csv.DictReader((D/'reference_provenance.tsv').open(),delimiter='\t'):
 b=D/f'{r["candidate"]}.{r["kind"]}.bam'
 if not Path(str(b)+'.bai').exists():continue
 aux=seq(ROOT/r['reference']);whole=seq(ROOT/r['original_fasta']);counts=collections.Counter();exactq=set();uniqueq=set();nm=[]
 for l in subprocess.check_output(['/opt/apps/GeneMark-ETP/tools/samtools','view',str(b)],text=True).splitlines():
  a=l.split('\t');fl=int(a[1])
  if fl&(4|256|2048) or int(a[4])<20:continue
  pos=int(a[3])-1;qi=0;covered={};blocks=[]
  for n,op in re.findall(r'(\d+)([MIDNSHP=X])',a[5]):
   n=int(n)
   if op in 'M=X':
    blocks.append((pos,pos+n))
    for x in range(max(pos,470),min(pos+n,530)):
     q=qi+x-pos;covered[x]=(a[9][q],ord(a[10][q])-33)
    pos+=n;qi+=n
   elif op in 'DN':pos+=n
   elif op in 'IS':qi+=n
  if not any(s<=470 and e>=530 for s,e in blocks):continue
  counts['span30']+=1
  mism=sum(base!=aux[x] for x,(base,bq) in covered.items());low=sum(bq<20 for base,bq in covered.values());exact=mism==0 and len(covered)==60
  copies=sites(a[9],whole)
  counts['central60_exact']+=exact;counts['central60_exact_baseQ20']+=exact and low==0
  counts['full_read_exact_unique']+=copies==1;counts['full_read_exact_multicopy']+=copies>1;counts['full_read_no_exact_match']+=copies==0
  if exact and low==0:exactq.add(a[0])
  if exact and low==0 and sites(aux[470:530],whole)==1:uniqueq.add(a[0])
  detail.append(dict(candidate=r['candidate'],kind=r['kind'],qname=a[0],flag=fl,mapq=a[4],cigar=a[5],central60_mismatches=mism,central60_lowQ_bases=low,whole_read_exact_copies=copies,NM=next((t.split(':')[-1] for t in a[11:] if t.startswith('NM:')),'NA')))
 out.append(dict(candidate=r['candidate'],kind=r['kind'],span30=counts['span30'],central60_exact=counts['central60_exact'],central60_exact_baseQ20=counts['central60_exact_baseQ20'],exact_central60_fragments=len(exactq),junction_specific_central60_fragments=len(uniqueq),central60_copies=sites(aux[470:530],whole),full_read_exact_unique=counts['full_read_exact_unique'],full_read_exact_multicopy=counts['full_read_exact_multicopy'],full_read_no_exact_match=counts['full_read_no_exact_match']))
for p,rows in [(D/'junction_specificity_summary.tsv',out),(D/'junction_specificity_reads.tsv',detail)]:
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
print(json.dumps(out,indent=2))
