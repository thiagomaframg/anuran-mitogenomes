#!/usr/bin/env python3
"""Targeted junction/calibration mapping only. Never opens global BAMs."""
import csv,hashlib,json,os,re,statistics,subprocess,datetime,collections
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; os.chdir(ROOT)
D=ROOT/'working/79_circular_junction'; D.mkdir(exist_ok=True)
MM='/opt/apps/minimap2/minimap2'; ST='/opt/apps/GeneMark-ETP/tools/samtools'
def tsv(p,rows):
 if not rows:return
 with open(p,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows);f.flush();os.fsync(f.fileno())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rc(s):return s.translate(str.maketrans('ACGTNacgtn','TGCANtgcan'))[::-1]
def readseq(p):
 lines=Path(p).read_text().splitlines();assert sum(x.startswith('>') for x in lines)==1
 return ''.join(x.strip() for x in lines if not x.startswith('>')).upper()
def run(args,log):
 log.write('$ '+repr(args)+'\n');log.flush();subprocess.run(args,stdout=log,stderr=log,check=True)
man={r['candidate_id']:r for r in csv.DictReader(open('reports/co784_candidate_bam_manifest.tsv'),delimiter='\t')}
reads=[r for r in csv.DictReader(open('metadata/sample_manifest.tsv'),delimiter='\t') if r['biological_code']=='79'];assert len(reads)==1
r1,r2=reads[0]['R1'],reads[0]['R2'];assert all(Path(x).exists() and 'reads_filtered' not in str(Path(x).resolve()) for x in [r1,r2])
win=list(csv.DictReader(open('reports/79_candidate_window_coverage.tsv'),delimiter='\t'))
prov=[]; refs=[]; seqs={}
for cid in ['C005','C002','C003']:
 orig=man[cid]['candidate_fasta_original'];s=readseq(orig);seqs[cid]=s;L=len(s);double=s+s
 km=collections.Counter(min(double[i:i+31],rc(double[i:i+31])) for i in range(L))
 def copies(k):return km[min(k,rc(k))]
 # central +/-150 bp of internal control must have unique 31mers.
 windows=[w for w in win if w['candidate']==cid];target=statistics.median(float(w['mean_depth']) for w in windows)
 opts=[]
 for w in windows:
  b=int(w['window_end'])
  if b<1000 or b>L-1000:continue
  if all(copies(s[i:i+31])==1 for i in range(b-150,b+120)):
   opts.append((abs(float(w['mean_depth'])-target),b,float(w['mean_depth'])))
 assert opts, cid
 _,control,control_depth=min(opts)
 for kind,b,aux in [('junction',L,s[-500:]+s[:500]),('internal_control',control,s[control-500:control+500])]:
  p=D/f'{cid}.{kind}.fasta'; data=f'>{cid}_{kind}\n'+aux+'\n'
  if p.exists():assert p.read_text()==data
  else:p.write_text(data)
  rep=[copies(aux[i:i+31]) for i in range(350,620)]
  center=[copies(aux[i:i+31]) for i in range(480,490)]
  record=dict(candidate=cid,candidate_bp=L,kind=kind,original_fasta=orig,original_sha256=sha(orig),reference=str(p.relative_to(ROOT)),reference_sha256=sha(p),length=1000,junction_after_base=500,original_boundary_after_base=b,source_coordinates=(f'{L-499}-{L};1-500' if kind=='junction' else f'{b-499}-{b+500}'),R1=r1,R2=r2,control_expected_depth=control_depth,repeat_fraction_31mer=sum(n>1 for n in rep)/len(rep),max_center_kmer_copies=max(center),center_kmer_copies=json.dumps(center),notes='Auxiliary mapping reference only; source sequence unchanged. Control is internal continuity calibration, not known-negative junction.')
  refs.append((record,p,aux,km));prov.append(record)
tsv(D/'reference_provenance.tsv',prov)
results=[];details=[];pairdetails=[]
for meta,ref,aux,km in refs:
 cid=meta['candidate'];kind=meta['kind'];prefix=D/f'{cid}.{kind}';bam=Path(str(prefix)+'.bam');logp=Path(str(prefix)+'.log');done=Path(str(prefix)+'.mapping_complete.json')
 print('START',cid,kind,datetime.datetime.now().isoformat(),flush=True)
 with open(logp,'a') as log:
  if done.exists():
   assert json.loads(done.read_text())['reference_sha256']==sha(ref)
   run([ST,'quickcheck',str(bam)],log)
  else:
   assert not bam.exists(),'Existing incomplete BAM: preserve and inspect'
   args=[MM,'-ax','sr','-t','8',str(ref),r1,r2];log.write('$ '+repr(args)+' | samtools view -u -F 4 - | samtools sort -@ 4\n');log.flush()
   p1=subprocess.Popen(args,stdout=subprocess.PIPE,stderr=log)
   p2=subprocess.Popen([ST,'view','-u','-F','4','-'],stdin=p1.stdout,stdout=subprocess.PIPE,stderr=log);p1.stdout.close()
   p3=subprocess.Popen([ST,'sort','-@','4','-o',str(bam),'-'],stdin=p2.stdout,stderr=log);p2.stdout.close()
   codes=[p3.wait(),p2.wait(),p1.wait()];assert codes==[0,0,0],codes
   run([ST,'index',str(bam)],log);run([ST,'quickcheck',str(bam)],log)
   done.write_text(json.dumps({'reference_sha256':sha(ref),'codes':codes}))
 sam=subprocess.check_output([ST,'view',str(bam)],text=True)
 align=[]
 for line in sam.splitlines():
  f=line.split('\t');flag=int(f[1]);start=int(f[3])-1;pos=start;blocks=[];clippos=[];soft=hard=0
  for n,op in re.findall(r'(\d+)([MIDNSHP=X])',f[5]):
   n=int(n)
   if op in 'M=X':blocks.append((pos,pos+n));pos+=n
   elif op in 'DN':pos+=n
   elif op=='S':soft+=n;clippos.append(pos)
   elif op=='H':hard+=n;clippos.append(pos)
  tags=dict(x.split(':',2)[::2] for x in f[11:] if x.count(':')>=2)
  a=dict(qname=f[0],flag=flag,start=start,end=pos,mapq=int(f[4]),cigar=f[5],blocks=blocks,clippos=clippos,soft=soft,hard=hard,seq=f[9],tlen=int(f[8]),mate_ref=f[6],mate_pos=int(f[7]),tags=tags)
  a['primary']=not flag&(256|2048);a['mate']=1 if flag&64 else 2
  a['span20']=any(x<=480 and y>=520 for x,y in blocks)
  a['span30']=any(x<=470 and y>=530 for x,y in blocks)
  align.append(a)
 # repeated kmer context outside short auxiliary: report independent seeds in whole circle
 def repeat_read(a):
  ks=[min(a['seq'][i:i+31],rc(a['seq'][i:i+31])) for i in range(max(0,len(a['seq'])-30)) if 'N' not in a['seq'][i:i+31]]
  present=[km[k] for k in ks if km[k]>0]
  return bool(present) and min(present)>1
 span=[a for a in align if a['primary'] and a['span20'] and a['mapq']>=20]
 span30=[a for a in span if a['span30']]
 unique={a['qname'] for a in span if not repeat_read(a)}
 pairs=collections.defaultdict(dict)
 for a in align:
  if a['primary']:pairs[a['qname']][a['mate']]=a
 lens=[];support=set();proper=set();discord=set();orient=set()
 for q,ab in pairs.items():
  if len(ab)!=2:continue
  a,b=sorted(ab.values(),key=lambda x:x['start']);FR=not a['flag']&16 and bool(b['flag']&16)
  tpl=max(a['end'],b['end'])-min(a['start'],b['start'])
  if FR and a['flag']&2 and b['flag']&2:lens.append(tpl)
  crossing=(a['start']<500 and b['end']>500 and (a['span20'] or b['span20'] or (a['end']<=500 and b['start']>=500)))
  if not crossing:continue
  high=min(a['mapq'],b['mapq'])>=20
  pp=bool(a['flag']&2 and b['flag']&2)
  if high and FR and pp and tpl<=900:support.add(q)
  if high and FR:orient.add(q)
  if high and pp:proper.add(q)
  if high and (not FR or not pp):discord.add(q)
  pairdetails.append(dict(candidate=cid,kind=kind,qname=q,start_left=a['start']+1,end_left=a['end'],start_right=b['start']+1,end_right=b['end'],min_MAPQ=min(a['mapq'],b['mapq']),FR=FR,proper_pair_flag=pp,observed_template_span=tpl,tlen=a['tlen'],support=q in support))
 for a in align:
  if not (a['span20'] or any(abs(x-500)<=20 for x in a['clippos'])):continue
  details.append(dict(candidate=cid,kind=kind,qname=a['qname'],mate=a['mate'],flag=a['flag'],start=a['start']+1,end=a['end'],MAPQ=a['mapq'],cigar=a['cigar'],primary=a['primary'],span20=a['span20'],span30=a['span30'],repetitive_read_kmers=repeat_read(a),tlen=a['tlen'],secondary_score=a['tags'].get('s2','NA'),SA=a['tags'].get('SA','NA')))
 depth=subprocess.check_output([ST,'depth','-aa','-Q','20','-q','20','-r',f'{cid}_{kind}:401-600',str(bam)],text=True)
 dp=[int(x.split('\t')[2]) for x in depth.splitlines()];assert len(dp)==200
 Path(str(prefix)+'.central_depth.tsv').write_text(depth)
 clip=sum(a['primary'] and a['soft']>0 and any(abs(x-500)<=20 for x in a['clippos']) for a in align)
 supp=sum(bool(a['flag']&2048) and a['start']<520 and a['end']>480 for a in align)
 repeat='YES' if meta['max_center_kmer_copies']>1 else ('UNCERTAIN' if meta['repeat_fraction_31mer']>.1 else 'NO')
 status='AMBIGUOUS' if repeat=='YES' else ('SUPPORTED' if len(unique)>=5 and len(support)>=3 and len(span30)>=3 and min(dp)>0 else ('PARTIALLY_SUPPORTED' if span else 'NOT_SUPPORTED'))
 res=dict(candidate=cid,candidate_bp=meta['candidate_bp'],kind=kind,junction_reference=meta['reference'],anchor_requirement='20 bp continuous aligned M/= /X each side; MAPQ>=20; primary only; 30 bp also reported',direct_spanning_reads=len(span),direct_spanning_reads_20bp=len(span),direct_spanning_reads_30bp=len(span30),unique_spanning_reads=len(unique),distinct_spanning_fragments=len({a['qname'] for a in span}),distinct_alignment_starts=len({(a['start'],bool(a['flag']&16)) for a in span}),supporting_pairs=len(support),proper_orientation=len(orient),discordant_pairs=len(discord),soft_clipped_reads=clip,supplementary_alignments=supp,mean_junction_depth=statistics.mean(dp),min_junction_depth=min(dp),spanning_MAPQ_distribution=json.dumps(dict(sorted(collections.Counter(a['mapq'] for a in span).items()))),repeat_context=repeat,center_kmer_copies=meta['center_kmer_copies'],repeated_31mer_fraction=meta['repeat_fraction_31mer'],junction_status=status,local_FR_template_median=statistics.median(lens) if lens else 'NA',local_FR_template_p05=sorted(lens)[int(.05*(len(lens)-1))] if lens else 'NA',local_FR_template_p95=sorted(lens)[int(.95*(len(lens)-1))] if lens else 'NA',notes='Depth central 200 bp MAPQ>=20 baseQ>=20; no overlap removal. Unique=count qnames with >=1 unique exact 31mer in whole candidate; not proof of genomic uniqueness. Missing junction-spanning reads on short reference is bounded evidence. Control calibration reported separately.')
 results.append(res)
 tsv(D/'analysis_checkpoint.tsv',results);tsv(D/'spanning_and_clipped_alignments.tsv',details);tsv(D/'junction_pairs.tsv',pairdetails)
 print('DONE',cid,kind,'span20',len(span),'span30',len(span30),'unique',len(unique),'pairs',len(support),'repeat',repeat,status,flush=True)
for p in prov:assert sha(p['original_fasta'])==p['original_sha256']
tsv(ROOT/'reports/79_circular_junction_validation.tsv',[r for r in results if r['kind']=='junction'])
tsv(ROOT/'reports/79_circular_junction_internal_controls.tsv',[r for r in results if r['kind']=='internal_control'])
print('COMPLETE: 3 junctions and 3 controls; source FASTA hashes unchanged',flush=True)
