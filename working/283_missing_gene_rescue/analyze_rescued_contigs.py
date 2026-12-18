#!/usr/bin/env python3
from Bio import SeqIO
from Bio.Seq import Seq
from pathlib import Path
from collections import defaultdict
import csv,re,hashlib
root=Path('working/283_missing_gene_rescue')
depths_by_asm={'SPADES':defaultdict(dict),'MEGAHIT':defaultdict(dict)}
for asm in ('SPADES','MEGAHIT'):
 with (root/f'{asm.lower()}_original_depth.tsv').open() as f:
  for line in f:
   c,p,d=line.rstrip().split('\t');depths_by_asm[asm][c][int(p)]=int(d)
seqs={}; sources={}
for asm,path in [('SPADES','working/283_missing_gene_rescue/spades/contigs.fasta'),('MEGAHIT','working/283_missing_gene_rescue/megahit/final.contigs.fa')]:
 for r in SeqIO.parse(path,'fasta'):
  seqs[r.id]=str(r.seq).upper();sources[r.id]=asm
genes=defaultdict(lambda:defaultdict(list))
for asm in ('spades','megahit'):
 for line in (root/f'{asm}_pcg_hits.tsv').open():
  a=line.rstrip().split('\t')
  if len(a)<10:continue
  q,sid,pid,al,qs,qe,ss,se,ev,bs=a[:10];g=sid.split('|')[-2]
  if g not in {'ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB'}:continue
  if float(pid)<35 or int(al)<20 or float(ev)>1e-3:continue
  genes[q][g].append(dict(ref=sid.split('|')[0],pid=float(pid),al=int(al),qs=int(qs),qe=int(qe),ss=int(ss),se=int(se),ev=float(ev),bits=float(bs)))

def merge_len(intervals):
 iv=sorted((min(a,b),max(a,b)) for a,b in intervals); total=0; end=-1
 for a,b in iv:
  if b<=end:continue
  total+=b-max(a,end+1)+1;end=max(end,b)
 return total

pcgrows=[]; contig_gene=defaultdict(list)
for contig,gdict in genes.items():
 for g,hs in gdict.items():
  refs=sorted({h['ref'] for h in hs})
  best=None
  for ref in refs:
   rh=[h for h in hs if h['ref']==ref]
   cov=merge_len([(h['ss'],h['se']) for h in rh])
   score=(cov,max(h['bits'] for h in rh))
   if best is None or score>best[0]:best=(score,ref,rh,cov)
  _,ref,rh,cov=best
  intervals=[(h['qs'],h['qe']) for h in rh]
  start=min(min(x) for x in intervals);end=max(max(x) for x in intervals)
  strand='-' if sum(h['qe']<h['qs'] for h in rh)>len(rh)/2 else '+'
  slen=max((h['se'] for h in rh),default=0) # max subject coordinate, ref full length from hit metadata corrected below
  # known protein lengths from local probe fasta
  allrefs={}
  for rr in SeqIO.parse(root/'all_reference_pcg_proteins.fasta','fasta'):
   if rr.id==f'{ref}|{g}|aa':allrefs[rr.id]=len(rr.seq)
  ref_len=allrefs.get(f'{ref}|{g}|aa',slen)
  covfrac=cov/ref_len if ref_len else 0
  cls='PRESENT_COMPLETE' if covfrac>=0.85 else 'PRESENT_PARTIAL'
  ntseq=seqs[contig][start-1:end]
  if strand=='-':ntseq=str(Seq(ntseq).reverse_complement())
  # HSP starts/ends are codon-bounded by BLASTX; translate this exact aligned segment.
  prot=str(Seq(ntseq[:len(ntseq)//3*3]).translate(table=2)) if len(ntseq)>=3 else ''
  intstops=prot[:-1].count('*') if prot else 'NA'
  d=depths_by_asm[sources.get(contig,'SPADES')].get(contig,{})
  vals=[d.get(p,0) for p in range(start,end+1)]
  mean=sum(vals)/len(vals) if vals else 0
  mn=min(vals) if vals else 0
  b10=sum(v>=10 for v in vals)/len(vals) if vals else 0
  bestid=sum(h['pid']*h['al'] for h in rh)/sum(h['al'] for h in rh)
  row=[sources.get(contig,''),contig,g,start,end,strand,end-start+1,ref,cov,ref_len,f'{covfrac:.4f}',f'{bestid:.2f}',cls,intstops,len(prot),f'{mean:.2f}',mn,f'{b10:.4f}',min(h['ev'] for h in rh)]
  pcgrows.append(row);contig_gene[contig].append(g)

# Parse ARWEN calls (candidate contig header + mtRNA lines).
trnas=defaultdict(list)
for asm in ('megahit','spades'):
 path=root/f'{asm}_arwen.txt'; current=None
 for line in path.open():
  if line.startswith('>'):current=line[1:].strip().split()[0];continue
  m=re.match(r'\s*\d+\s+mtRNA-([A-Za-z?]+)\s+(c?\[\d+,\d+\])\s+\d+\s+\(([^)]+)\)',line)
  if not m or current is None:continue
  aa,loc,anti=m.groups();nums=list(map(int,re.findall(r'\d+',loc)));strand='-' if loc.startswith('c') else '+'
  a,b=nums
  # ARWEN coordinates are within each assembled contig; its reverse-coordinate display is normalized.
  canonical={'Leu':'tRNA-Leu (isoacceptor pending)','Ser':'tRNA-Ser (isoacceptor pending)'}.get(aa,'tRNA-'+aa)
  trnas[current].append((canonical,a,b,strand,anti))

with (root/'rescued_contig_gene_content.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['assembler','contig','gene','start','end','strand','aligned_nt_span','best_reference','reference_aa_covered','reference_protein_aa','reference_coverage','identity_pct','presence_status','internal_stops_diagnostic','translated_aa_span','mean_original_read_depth','minimum_depth','breadth10','best_evalue']);w.writerows(sorted(pcgrows,key=lambda x:(x[0],x[1],x[2])))

# Contig-level original read support, sequence hash, and detected gene identities.
with (root/'targeted_rescue_contigs.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['assembler','contig','bp','sequence_sha256','ambiguous_bases','original_read_mean_depth','original_read_median_depth','breadth10','zero_coverage','PCG_homology','ARWEN_tRNAs','contig_status'])
 for c,s in sorted(seqs.items(),key=lambda kv:(sources[kv[0]],-len(kv[1]))):
  d=depths_by_asm[sources[c]].get(c,{})
  # Use observed original-read depth; zero-fill absent positions.
  vals=[d.get(p,0) for p in range(1,len(s)+1)];nz=sorted(vals)
  med=nz[len(nz)//2] if nz else 0
  tr=trnas.get(c,[])
  pcgs=sorted(set(contig_gene.get(c,[])))
  meaningful=bool(pcgs or tr)
  if not meaningful and len(s)<500:continue
  w.writerow([sources[c],c,len(s),hashlib.sha256(s.encode()).hexdigest(),sum(x not in 'ACGT' for x in s),f'{sum(vals)/len(vals):.2f}',med,f'{sum(x>=10 for x in vals)/len(vals):.4f}',sum(x==0 for x in vals),','.join(pcgs),';'.join(f'{x[0]}:{x[4]}@{x[1]}-{x[2]}({x[3]})' for x in tr),'RESCUED_MITOCHONDRIAL_HOMOLOGY' if meaningful else 'NO_CANONICAL_HOMOLOGY_DETECTED'])

with (root/'rescued_gene_support.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['gene','assembler','contig','coordinates','strand','reference_coverage','identity_pct','mean_depth_original_reads','minimum_depth','breadth10','internal_stops_diagnostic','evidence_status']);
 for r in sorted(pcgrows,key=lambda x:(x[2],-float(x[15]))):
  w.writerow([r[2],r[0],r[1],f'{r[3]}-{r[4]}',r[5],r[10],r[11],r[15],r[16],r[17],r[13],r[12]])
 for c,ts in trnas.items():
  for gene,a,b,strand,anti in ts:
   if len(seqs[c])<200:continue
   vals=[depths_by_asm[sources[c]].get(c,{}).get(p,0) for p in range(a,b+1)]
   if not vals:continue
   w.writerow([gene,sources[c],c,f'{a}-{b}',strand,'NA','NA',f'{sum(vals)/len(vals):.2f}',min(vals),f'{sum(v>=10 for v in vals)/len(vals):.4f}','NA',f'ARWEN candidate anticodon={anti}; diagnostic only'])

# Short output for decision and gene inventory.
print('long contig PCGs:')
for r in sorted([x for x in pcgrows if x[6]>=150],key=lambda x:(x[0],x[1],x[2])):print(r[:13])
print('ARWEN major-contig calls:',{c:len(v) for c,v in trnas.items() if len(seqs.get(c,''))>=1000})
