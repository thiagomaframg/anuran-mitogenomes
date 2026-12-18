#!/usr/bin/env python3
"""C035-C034 structural equivalence and existing-BAM read audit, not annotation."""
import csv,json,hashlib,re,subprocess
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
import numpy as np,edlib
from Bio import SeqIO
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'working/342_structural_curation';OUT.mkdir(parents=True,exist_ok=True)
SAM='/opt/apps/GeneMark-ETP/tools/samtools'
def run(c):
 p=subprocess.run(c,capture_output=True,text=True)
 if p.returncode:raise RuntimeError(str(c)+'\n'+p.stderr)
 return p.stdout
def write(p,rows):
 with open(p,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
def rc(s):return s.translate(str.maketrans('ACGTRYSWKMBDHVN','TGCAYRSWMKVHDBN'))[::-1]
manifest={r['candidate_id']:r for r in csv.DictReader(open(ROOT/'reports/co784_candidate_bam_manifest.tsv'),delimiter='\t')}
old=list(csv.DictReader(open(ROOT/'reports/co784_read_validation_summary.tsv'),delimiter='\t'))
data={};inventory=[]
for c in ['C035','C036']:
 m=manifest[c];fp=ROOT/m['candidate_fasta_original'];rr=list(SeqIO.parse(fp,'fasta'));assert len(rr)==1 and len(rr[0])==16818
 s=str(rr[0].seq).upper();assert set(s)<=set('ACGTRYSWKMBDHVN')
 seed='C' if c=='C036' else 'A';k=21
 bam=ROOT/m['bam'];bai=ROOT/m['bai'];assert bai.exists();run([SAM,'quickcheck','-v',str(bam)])
 hdr=run([SAM,'view','-H',str(bam)]);idx=run([SAM,'idxstats',str(bam)])
 assert '@SQ\tSN:'+rr[0].id+'\tLN:16818' in hdr
 assert str(fp) in hdr or str(fp.relative_to(ROOT)) in hdr
 (OUT/(c+'.bam_audit.log')).write_text(hdr+'\n'+idx)
 r=dict(candidate=c,absolute_path=str(fp),bp=16818,contigs=1,sequence_id=rr[0].id,seed=seed,kmer=k,original_filename=fp.name,circularization_claim='YES' if 'Circularized' in fp.name else 'NO',SHA256=hashlib.sha256(fp.read_bytes()).hexdigest(),N_count=s.count('N'),ambiguous_IUPAC_count=sum(x not in 'ACGT' for x in s),BAM=str(bam),BAI=str(bai),quickcheck='PASS')
 inventory.append(r);data[c]=dict(seq=s,bam=bam,ref=rr[0].id,inventory=r)
write(ROOT/'reports/342_candidate_inventory.tsv',inventory)
pairs=[]
for a,b in combinations(data,2):
 sa,sb=data[a]['seq'],data[b]['seq'];best=None
 for orientation,t in [('FORWARD',sb),('REVERSE_COMPLEMENT',rc(sb))]:
  offset=(t+t).find(sa)
  if 0<=offset<len(t):
   best=dict(orientation=orientation,offset=offset,cigar=str(len(sa))+'=',edits=0);break
  ix=defaultdict(list)
  for j in range(len(t)-31+1):ix[t[j:j+31]].append(j)
  votes=Counter((j-i)%len(t) for i in range(0,len(sa)-31,50) for j in ix.get(sa[i:i+31],[]))
  for off,n in votes.most_common(12) or [(0,0)]:
   z=edlib.align(sa,t[off:]+t[:off],mode='NW',task='path')
   if best is None or z['editDistance']<best['edits']:best=dict(orientation=orientation,offset=off,cigar=z['cigar'],edits=z['editDistance'])
 ops=[(int(n),o) for n,o in re.findall(r'(\d+)([=XID])',best['cigar'])]
 match=sum(n for n,o in ops if o=='=');mismatch=sum(n for n,o in ops if o=='X');indel=sum(n for n,o in ops if o in 'ID')
 relation='EXACT_IDENTICAL' if sa==sb else 'EXACT_CIRCULAR_ROTATION_EQUIVALENT' if best['edits']==0 else 'SAME_INTERNAL_ARCHITECTURE_WITH_MINOR_SEQUENCE_DIFFERENCES' if indel<=20 and mismatch<=100 else 'MATERIAL_STRUCTURAL_DIFFERENCE'
 p=dict(candidate_A=a,candidate_B=b,byte_identity='YES' if data[a]['inventory']['SHA256']==data[b]['inventory']['SHA256'] else 'NO',exact_sequence_identity='YES' if sa==sb else 'NO',reverse_complement_identity='YES' if sa==rc(sb) else 'NO',best_orientation=best['orientation'],best_circular_offset=best['offset'],offset_definition='0based left rotation of oriented candidate B to candidate A',aligned_bp=match+mismatch,identity=100*match/(match+mismatch+indel),mismatches=mismatch,indel_bp=indel,unaligned_A=sum(n for n,o in ops if o=='I'),unaligned_B=sum(n for n,o in ops if o=='D'),relation=relation,cigar=best['cigar'])
 pairs.append(p)
 print('PAIR',json.dumps(p),flush=True)
write(ROOT/'reports/342_rotation_aware_C035_C036.tsv',pairs)
if any(p['relation']=='MATERIAL_STRUCTURAL_DIFFERENCE' for p in pairs):raise RuntimeError('Material difference identified; require explicit localized discrimination before selecting representative')
rep=min(inventory,key=lambda x:(x['ambiguous_IUPAC_count'],x['kmer'],x['seed'],x['candidate']))['candidate']
windows=[];globalrows=[]
for c,d in data.items():
 cached=OUT/(c+'.depth.tsv')
 dep=cached.read_text() if cached.exists() else run([SAM,'depth','-aa','-G','3844','-q','0','-Q','0','-r',d['ref'],str(d['bam'])]);cached.write_text(dep)
 depth=np.array([int(l.split('\t')[2]) for l in dep.splitlines()]);assert len(depth)==16818
 cached=OUT/(c+'.mapped.sam')
 sam=cached.read_text() if cached.exists() else run([SAM,'view',str(d['bam']),d['ref']]);cached.write_text(sam)
 clips=Counter();discs=Counter();byq=defaultdict(list)
 for line in sam.splitlines():
  p=line.split('\t');flag=int(p[1]);start=int(p[3])-1
  if flag&3844:continue
  ops=[(int(n),o) for n,o in re.findall(r'(\d+)([MIDNSHP=X])',p[5])];end=start+sum(n for n,o in ops if o in 'MDN=X')
  if any(o in 'SH' for n,o in ops):clips[start//100]+=1
  if not flag&2:discs[start//100]+=1
  byq[p[0]].append(dict(flag=flag,start=start,end=end,mapq=int(p[4]),tlen=int(p[8])))
 normal=[]
 for q,rs in byq.items():
  if len(rs)!=2:continue
  l,r=sorted(rs,key=lambda x:x['start'])
  if all(x['flag']&2 and x['mapq']>=20 for x in rs) and not l['flag']&16 and r['flag']&16 and abs(l['tlen'])>0:normal.append(abs(l['tlen']))
 qs=np.quantile(normal,[.01,.5,.99]);d['depth']=depth
 if c==rep:(OUT/'insert_control.json').write_text(json.dumps(dict(pairs=len(normal),p01=float(qs[0]),median=float(qs[1]),p99=float(qs[2]),method='Existing '+rep+' high-MAPQ primary proper FR pairs, one QNAME per pair'),indent=2))
 oldrow=next(r for r in old if r.get('candidate_id',r.get('candidate'))==c)
 row=dict(candidate=c,architecture='HYPOTHESIS_A',BAM=str(d['bam']),BAM_valid='YES',BAI_valid='YES',mean_depth=float(depth.mean()),median_depth=float(np.median(depth)),min_depth=int(depth.min()),max_depth=int(depth.max()),breadth_1x=float(np.mean(depth>=1)),breadth_5x=float(np.mean(depth>=5)),breadth_10x=float(np.mean(depth>=10)),breadth_20x=float(np.mean(depth>=20)),zero_coverage_bp=int(np.sum(depth==0)),mapped_reads_existing=oldrow.get('mapped_reads','NA'),properly_paired_existing=oldrow.get('properly_paired','NA'),properly_paired_percent_existing=100*int(oldrow['properly_paired'])/int(oldrow['total_reads']),properly_paired_percent_denominator='historical total SAM records; may include secondary/supplementary',primary_qnames=len(byq),mapped_bam_reused='YES',depth_method='samtools depth -aa -G 3844 -q 0 -Q 0; overlaps retained')
 globalrows.append(row)
 for i in range(0,len(depth),100):
  x=depth[i:i+100];baseline=float(np.median(depth));ratio=float(x.mean()/baseline)
  w=dict(candidate=c,start=i+1,end=i+len(x),window_bp=len(x),mean_depth=float(x.mean()),median_depth=float(np.median(x)),min_depth=int(x.min()),max_depth=int(x.max()),breadth_1x=float(np.mean(x>=1)),breadth_10x=float(np.mean(x>=10)),breadth_20x=float(np.mean(x>=20)),zero_bp=int(np.sum(x==0)),clipped_primary_alignment_records=clips[i//100],discordant_primary_alignment_records=discs[i//100],depth_to_genome_median_ratio=ratio,depth_flag='LOW' if ratio<.5 else 'HIGH' if ratio>2 else 'BASELINE',adjacent_mean_ratio=float(x.mean()/depth[max(0,i-100):i].mean()) if i else 'NA')
  windows.append(w)
 print('READ',json.dumps(row),flush=True)
write(ROOT/'reports/342_unfiltered_read_support.tsv',globalrows);write(ROOT/'reports/342_unfiltered_window_coverage.tsv',windows)
decision=dict(sample=342,species='Stereocyclops incrassatus',primary=rep,primary_bp=16818,confidence='HIGH',assembly_convergence='CONFIRMED',independent_hypotheses=1,internal_architecture='RESOLVED',alternatives=[c for c in data if c!=rep],reason='Technical minimum-ambiguity representative; seed A/k21 breaks ties in equivalent clean sequences, not depth rank. Final selection awaits filtered comparison.',read_paths=['/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0008_good_1.fq','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0008_good_2.fq'])
(OUT/'unfiltered_representative.json').write_text(json.dumps(decision,indent=2));print('DECISION',json.dumps(decision),flush=True)

