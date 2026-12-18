#!/usr/bin/env python3
from pathlib import Path
from collections import Counter, defaultdict
from Bio import SeqIO
import csv, re, hashlib, subprocess, sys

ROOT=Path('/home/thiagomafra/projetos/mitogenomas/anuros/mitogenome_pipeline')
W=ROOT/'working/283_repeat_origin'; REPORT=ROOT/'reports'
M='CTAGAGCATAGTATGCA'; RC=M.translate(str.maketrans('ACGT','TGCA'))[::-1]
C013=ROOT/'pilot/Phyllodytes maculosus/novoplasty_unfiltered_optimization/seed_B/k33Contigs_1_CO784_283_unfiltered_Seed_B_k33.fasta'
BAM=ROOT/'pilot/Phyllodytes maculosus/read_validation/C013/C013.sorted.bam'
REF='Contig01+10138371'; EDGE=12310; RSTART=12311; REND=22000; L=22006

def readseq(path): return ''.join(x.strip() for x in path.read_text().splitlines() if not x.startswith('>')).upper()
seq=readseq(C013)
assert len(seq)==22006 and hashlib.sha256(seq.encode()).hexdigest()=='e6f48d259846453254c953837ed8d1c25b0de1797b99e9b9ae2bcf0ca2de553e'

# C013 depth segments and 50/100-bp windows.
def load_depth(p):
 d={}
 for ln in p.open():
  a=ln.rstrip().split('\t'); d[int(a[1])]=int(a[2])
 return d
da=load_depth(W/'C013_depth_all.tsv'); dq=load_depth(W/'C013_depth_mapq30.tsv')
segments=[('UPSTREAM_MT',11000,12092),('PRE_REPEAT',12093,12310),('REPEAT',12311,22000),('TERMINAL_NONREPEAT',22001,22006)]
with (REPORT/'283_repeat_depth_profile.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['record_type','start','end','length','mean_depth_all','mean_depth_MAPQ30','breadth1_all','breadth10_all','zero_all','repeat_context'])
 for name,a,b in segments:
  x=[da.get(i,0) for i in range(a,b+1)];y=[dq.get(i,0) for i in range(a,b+1)]
  w.writerow([name,a,b,len(x),f'{sum(x)/len(x):.4f}',f'{sum(y)/len(y):.4f}',sum(v>=1 for v in x)/len(x),sum(v>=10 for v in x)/len(x),sum(v==0 for v in x),'exact tandem' if name=='REPEAT' else 'non-array flank'])
 for win in (50,100):
  for a in range(11000,22007,win):
   b=min(22006,a+win-1);x=[da.get(i,0) for i in range(a,b+1)];y=[dq.get(i,0) for i in range(a,b+1)]
   w.writerow([f'WINDOW_{win}',a,b,len(x),f'{sum(x)/len(x):.4f}',f'{sum(y)/len(y):.4f}',sum(v>=1 for v in x)/len(x),sum(v>=10 for v in x)/len(x),sum(v==0 for v in x),'array' if a>=RSTART and b<=REND else ('crosses_boundary' if a<=EDGE<b else 'flank')])

# Repeat-bearing QNAMEs and their C013 / rescued-assembly mate alignments.
def sam_records(p):
 out=defaultdict(list)
 for ln in p.open():
  if ln.startswith('@'): continue
  f=ln.rstrip().split('\t')
  if len(f)<11: continue
  flag=int(f[1]); pos=int(f[3])-1 if f[3]!='0' else -1; mq=int(f[4]); cig=f[5]
  end=pos
  if pos>=0:
   for n,op in re.findall(r'(\d+)([MIDNSHP=X])',cig):
    if op in 'MDN=X': end+=int(n)
  nm=999
  for t in f[11:]:
   if t.startswith('NM:i:'): nm=int(t[5:])
  out[f[0]].append({'flag':flag,'mate':1 if flag&64 else 2 if flag&128 else 0,'rname':f[2],'start':pos,'end':end,'mapq':mq,'cigar':cig,'nm':nm,'seq':f[9],'qual':f[10],'tlen':int(f[8])})
 return out
rawhits=defaultdict(dict)
with (W/'repeat_read_hits.tsv').open() as f:
 for r in csv.DictReader(f,delimiter='\t'):
  rawhits[r['qname']][int(r['mate'])]=r
c013=sam_records(W/'repeat_qnames_C013.sam')
spades=sam_records(W/'repeat_qnames_SPADES.sam')
gene_contigs=set()
with (REPORT/'283_rescued_contig_gene_content.tsv').open() as f:
 for r in csv.DictReader(f,delimiter='\t'):
  if r.get('PCG_homology') or r.get('ARWEN_tRNAs'):
   gene_contigs.add(r['contig'])
class_counts=Counter(); rows=[]; hq_mt_pairs=[]
for q,hitm in rawhits.items():
 m1=hitm.get(1);m2=hitm.get(2)
 repeat_sides=set(hitm)
 recs=c013.get(q,[]); bymate={r['mate']:r for r in recs if not (r['flag']& (256|2048))}
 # Prefer unique alignment on the mate without a motif: C013 mt flank or gene-bearing mt contig.
 other_mates=set((1,2))-repeat_sides
 partner_status='UNCLASSIFIED'; target='none'; partner_mq=0; partner_pos=''
 for m in other_mates:
  x=bymate.get(m)
  if x and x['rname']==REF and x['mapq']>=30 and x['start']>=0 and x['end']<=EDGE:
   partner_status='UNIQUE_MTDNA';target='C013_unique/pre-repeat';partner_mq=x['mapq'];partner_pos=f"{x['start']+1}-{x['end']}";break
  if x and x['rname']==REF and x['start']>=0 and x['start']>=EDGE:
   partner_status='REPEAT_REGION';target='C013_repeat';partner_mq=x['mapq'];partner_pos=f"{x['start']+1}-{x['end']}";break
  # Search alternate rescue assembly mapping for a high-MAPQ mt-supported contig.
  xs=[z for z in spades.get(q,[]) if z['mate']==m and not (z['flag']&(256|2048)) and z['mapq']>=30 and z['rname']!='*']
  if xs:
   x=xs[0]
   if x['rname'] in gene_contigs:
    partner_status='UNIQUE_MTDNA';target='SPAdes_'+x['rname'];partner_mq=x['mapq'];partner_pos=f"{x['start']+1}-{x['end']}";break
   partner_status='OTHER_SEQUENCE';target='SPAdes_contig_without_called_mt_gene:'+x['rname'];partner_mq=x['mapq'];partner_pos=f"{x['start']+1}-{x['end']}";break
 if len(repeat_sides)==2: cls='REPEAT / REPEAT'
 elif partner_status=='UNIQUE_MTDNA': cls='REPEAT / UNIQUE_MTDNA'
 elif partner_status=='OTHER_SEQUENCE': cls='REPEAT / OTHER_SEQUENCE'
 elif partner_status=='REPEAT_REGION': cls='REPEAT / REPEAT'
 else: cls='REPEAT / UNCLASSIFIED'
 class_counts[cls]+=1
 rows.append([q,','.join(map(str,sorted(repeat_sides))),m1['sequence'] if m1 else '',m2['sequence'] if m2 else '',target,partner_pos,partner_mq,partner_status,cls])
 if cls=='REPEAT / UNIQUE_MTDNA' and partner_mq>=30: hq_mt_pairs.append(q)
with (REPORT/'283_repeat_mate_classification.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['QNAME','repeat_mate_number(s)','R1_sequence_if_repeat','R2_sequence_if_repeat','other_mate_best_target','other_mate_coordinate','other_mate_MAPQ','other_mate_class','pair_class']);w.writerows(rows)

# Junction mapping SAM parse; count unique QNAMEs spanning the exact boundary with anchor sizes.
def cigar_blocks(start,cig):
 blocks=[];p=start
 for n,op in re.findall(r'(\d+)([MIDNSHP=X])',cig):
  n=int(n)
  if op in 'M=X': blocks.append((p,p+n,n));p+=n
  elif op in 'DN': p+=n
 return blocks
def occurrences(hay,needle):
 n=0;i=0
 while True:
  i=hay.find(needle,i)
  if i<0:return n
  n+=1;i+=1
spans={k:{} for k in (10,20,30,40)}; allsp={k:{} for k in (10,20,30,40)}
junction_boundary0=1000
for ln in (W/'junction_subset.sam.bowtie').open():
 if ln.startswith('@'):continue
 f=ln.rstrip().split('\t')
 if len(f)<11 or f[2]=='*':continue
 q=f[0];flag=int(f[1]);pos=int(f[3])-1;mq=int(f[4]);cig=f[5];seqread=f[9];qual=f[10]
 if flag&4:continue
 blocks=cigar_blocks(pos,cig)
 for lo,hi,n in blocks:
  if lo<junction_boundary0<hi:
   left=junction_boundary0-lo;right=hi-junction_boundary0
   for k in (10,20,30,40):
    if left>=k and right>=k:
     key=(q,1 if flag&64 else 2 if flag&128 else 0)
     # Exact unique-mt anchor has one occurrence in complete C013 and a non-array position.
     anchor=seq[junction_boundary0-k:junction_boundary0]
     unique=(occurrences(seq,anchor)==1 and anchor not in (M+RC))
     allsp[k][key]=(mq,left,right,int(qual!='*' and min([ord(c)-33 for c in qual],default=0)>=0),pos,hi)
     if unique: spans[k][key]=(mq,left,right,pos,hi)

with (REPORT/'283_unique_mt_repeat_junction.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['metric','threshold_bp_each_side','raw_spanning_read_records','raw_unique_QNAMEs','junction_specific_read_records','junction_specific_unique_QNAMEs','junction_specific_MAPQ30_QNAMEs','notes'])
 for k in (10,20,30,40):
  a=allsp[k];b=spans[k]
  w.writerow(['ENDPOINT_SPAN',k,len(a),len({q for q,m in a}),len(b),len({q for q,m in b}),len({q for (q,m),v in b.items() if v[0]>=30}),'subset: original BAM-aligned flank reads plus raw motif-positive QNAME pairs; unique anchor counted in complete C013 sequence'])
 # Detailed records at 10-bp minimum.
 w.writerow([]);w.writerow(['QNAME','mate','MAPQ','left_anchor_bp','repeat_anchor_bp','reference_start0','reference_end0','unique_mt_anchor_in_C013'])
 for (q,m),(mq,lft,rgt,pos,hi) in sorted(spans[10].items()): w.writerow([q,m,mq,lft,rgt,pos,hi,'YES'])

# Pair linkage from artificial junction mapping: one mate on each side; count primary records/QNAME.
pair_recs=defaultdict(list)
for ln in (W/'junction_subset.sam.bowtie').open():
 if ln.startswith('@'):continue
 f=ln.rstrip().split('\t')
 if len(f)<11 or f[2]=='*':continue
 flag=int(f[1]);
 if flag&(256|2048): continue
 pos=int(f[3])-1;mq=int(f[4]);end=pos
 for n,op in re.findall(r'(\d+)([MIDNSHP=X])',f[5]):
  if op in 'MDN=X':end+=int(n)
 pair_recs[f[0]].append((1 if flag&64 else 2 if flag&128 else 0,pos,end,mq,flag,int(f[8])))
insert=[]
for q,rs in pair_recs.items():
 if len(rs)<2:continue
 left=[r for r in rs if r[1]<junction_boundary0 and r[2]<=junction_boundary0]
 right=[r for r in rs if r[1]>=junction_boundary0]
 if left and right:
  combos=[(a,b) for a in left for b in right if a[0]!=b[0]]
  if combos:
   a,b=max(combos,key=lambda ab:ab[0][3]+ab[1][3]);proper=bool((a[4]&2) and (b[4]&2));mqok=a[3]>=30 and b[3]>=30
   # insert range empirical/standard short-insert criterion, use abs TLEN and report not a biological boundary proof.
   tlen=max(abs(a[5]),abs(b[5]));compatible=proper and 200<=tlen<=800
   insert.append([q,a[3],b[3],tlen,'YES' if proper else 'NO','YES' if compatible else 'NO','YES' if mqok else 'NO'])
with (W/'junction_pair_linkage.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['QNAME','unique_side_MAPQ','repeat_side_MAPQ','template_span_bp','proper_orientation','insert_compatible_200_800','both_MAPQ30']);w.writerows(insert)

# C013 BAM counts over repeat: total and uniquely placed MAPQ>=30 primary records.
cmd=['samtools','view','-F','2304',str(BAM),f'{REF}:{RSTART}-{REND}']
proc=subprocess.run(cmd,check=True,text=True,capture_output=True)
mqcounts=Counter(); repeat_records=[]
for ln in proc.stdout.splitlines():
 f=ln.split('\t');mq=int(f[4]);flag=int(f[1]); mqcounts['primary_records']+=1;mqcounts['MAPQ30_records']+=mq>=30;mqcounts['MAPQ0_records']+=mq==0;mqcounts['MAPQ_lt30_records']+=mq<30
 repeat_records.append((f[0],mq))

# Scan exact tandem occurrences in assemblies and mitochondrial reference records; identify repeat-bearing edges.
assembly_paths=[]
for base in (ROOT/'pilot',ROOT/'seeds',ROOT/'working/283_missing_gene_rescue',ROOT/'working/284_C021_diagnostic',ROOT/'working/283_diagnostic'):
 if base.exists(): assembly_paths.extend(p for p in base.rglob('*') if p.is_file() and p.suffix.lower() in ('.fa','.fasta','.fna'))
def exact_runs(s):
 runs=[]
 for motif,ori in ((M,'F'),(RC,'RC')):
  pos=0
  while True:
   i=s.find(motif,pos)
   if i<0:break
   if i>=len(motif) and s[i-len(motif):i]==motif: pos=i+1;continue
   n=1;j=i+len(motif)
   while s[j:j+len(motif)]==motif:n+=1;j+=len(motif)
   if n>=2:runs.append((i,j,n,ori))
   pos=i+1
 # merge overlapping same-locus reports from opposite orientation
 keep=[]
 for r in sorted(runs,key=lambda x:(x[0],-x[2])):
  if keep and r[0]<keep[-1][1] and r[1]<=keep[-1][1]:continue
  keep.append(r)
 return keep
locrows=[]; seen_files=set()
for p in sorted(set(assembly_paths)):
 try: records=list(SeqIO.parse(p,'fasta'))
 except Exception:continue
 for rec in records:
  s=str(rec.seq).upper()
  for a,b,n,ori in exact_runs(s):
   if n<3:continue
   # deduplicated sequence/contig locus identity keeps duplicate assembly files traceable in path list below
   loci_sha=hashlib.sha256(s.encode()).hexdigest()
   locrows.append([str(p.relative_to(ROOT)),rec.id,len(s),a+1,b,n,ori,loci_sha,s[max(0,a-120):a],s[b:min(len(s),b+120)]])

with (REPORT/'283_repeat_loci_in_assemblies.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['assembly_path','contig','contig_bp','repeat_start_1based','repeat_end_1based','exact_motif_copies','orientation','contig_sequence_sha256','upstream_flank_120bp','downstream_flank_120bp']);w.writerows(locrows)

# Search nearby/local mitogenome records for the same exact tandem motif.
refpaths=list((ROOT/'references').rglob('*.gb')) if (ROOT/'references').exists() else []
refrows=[]
for p in refpaths:
 try: records=list(SeqIO.parse(p,'genbank'))
 except Exception:continue
 for rec in records:
  s=str(rec.seq).upper()
  for a,b,n,ori in exact_runs(s):
   if n>=2: refrows.append([str(p.relative_to(ROOT)),rec.id,len(s),a+1,b,n,ori])
with (W/'local_mitogenome_repeat_search.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['source','accession_or_record','bp','start_1based','end_1based','exact_copies','orientation']);w.writerows(refrows)

# Scan existing filtered PE reads from all project samples as comparative context (not evidence for 283 origin).
other_read_rows=[]
for p in sorted((ROOT/'pilot').rglob('Filtered_reads*R[12].fastq')):
 if '283' in str(p):continue
 sample='unknown'
 m=re.search(r'CO784_(\d+)',p.name)
 if m:sample=m.group(1)
 elif 'Phyllodytes melanomystax' in str(p):sample='284'
 seqcount=Counter(); qset=set(); bothorient=Counter()
 try:
  with p.open() as f:
   while True:
    h=f.readline()
    if not h:break
    s=f.readline().strip().upper();f.readline();f.readline()
    hits_here=[]
    for motif,o in ((M,'F'),(RC,'RC')):
     c,_=maxcopy=0,0
     i=s.find(motif)
     if i>=0:
      n=0;j=i
      while s[j:j+len(motif)]==motif:n+=1;j+=len(motif)
      maxcopy=n;hits_here.append((o,n))
    if hits_here:
     seqcount['reads']+=1;qset.add(h[1:].split()[0].removesuffix('/1').removesuffix('/2'))
     for o,n in hits_here:bothorient[o]+=1;seqcount[f'{o}_maxcopy_{n}']+=1
 except OSError:continue
 other_read_rows.append([sample,str(p.relative_to(ROOT)),seqcount['reads'],len(qset),bothorient['F'],bothorient['RC']])
with (W/'other_sample_filtered_read_repeat_search.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['sample','read_file','reads_with_exact_motif_or_RC','QNAMEs_in_file','forward_motif_reads','reverse_complement_motif_reads']);w.writerows(other_read_rows)

# Main report numeric summaries.
print('SEGMENTS')
for name,a,b in segments:
 x=[da.get(i,0) for i in range(a,b+1)];y=[dq.get(i,0) for i in range(a,b+1)]
 print(name,a,b,'mean',sum(x)/len(x),'mq30mean',sum(y)/len(y),'breadth10',sum(v>=10 for v in x)/len(x),'zero',sum(v==0 for v in x))
print('REPEAT_BAM_RECORDS',dict(mqcounts),'MATE_CLASS',dict(class_counts),'HQ_UNIQUE_MT_PAIRS',len(hq_mt_pairs))
print('JUNCTION_SPANNING')
for k in (10,20,30,40): print(k,'raw_records',len(allsp[k]),'raw_qnames',len({q for q,m in allsp[k]}),'specific_records',len(spans[k]),'specific_qnames',len({q for q,m in spans[k]}),'mq30_qnames',len({q for (q,m),v in spans[k].items() if v[0]>=30}))
print('ARTIFACT_LOCUS_ROWS',len(locrows),'LOCAL_MITOGENOME_REPEAT_LOCI',len(refrows),'OTHER_FASTQ_FILES',len(other_read_rows))
