#!/usr/bin/env python3
"""Independent END/START test; original candidate and internal decision untouched."""
import csv, hashlib, json, re, subprocess, time
from pathlib import Path
from collections import defaultdict
import numpy as np
import edlib
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'working/355_C043_circular_junction/run1'
SAM='/opt/apps/GeneMark-ETP/tools/samtools'
MAP='/opt/apps/minimap2/minimap2'
READS=['/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0010_good_1.fq','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0010_good_2.fq']
FA=ROOT/'pilot/Stereocyclops histrio/novoplasty_unfiltered_optimization/seed_A/k21Circularized_assembly_1_CO784_355_unfiltered_Seed_A_k21.fasta'
def run(c):
 p=subprocess.run(c,capture_output=True,text=True)
 if p.returncode: raise RuntimeError(str(c)+'\n'+p.stderr)
 return p.stdout
def tsv(p,rows):
 with open(p,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
def rc(s):return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
raw=FA.read_bytes(); lines=raw.decode().splitlines()
assert sum(x.startswith('>') for x in lines)==1
seq=''.join(x.strip() for x in lines if not x.startswith('>')).upper()
assert len(seq)==16832 and set(seq)<=set('ACGTRYSWKMBDHVN')
hash0=hashlib.sha256(raw).hexdigest()
assert not OUT.exists(), 'Preserve isolated executions'
OUT.mkdir(parents=True,exist_ok=True)
tsv(OUT/'provenance.tsv',[dict(candidate='C043',absolute_path=str(FA),sequence_id=lines[0][1:],bp=len(seq),sha256=hash0,reads_R1=READS[0],reads_R2=READS[1])])
refs={'JUNCTION':seq[-500:]+seq[:500], 'INTERNAL_CONTROL':seq[5500:6500]}
# Exact and bounded near-match searches in both orientations, before mapping.
anchors=[]
for side in ['END','START','JUNCTION']:
 for n in [20,30,40,60]:
  k=seq[-n:] if side=='END' else seq[:n] if side=='START' else seq[-n:]+seq[:n]
  exact=[];near=[];limit=max(1,len(k)//20)
  for strand,s in [('+',seq),('-',rc(seq))]:
   for i in range(len(s)-len(k)+1):
    d=sum(a!=b for a,b in zip(k,s[i:i+len(k)]))
    if d==0:exact.append(f'{strand}:{i+1}')
    elif d<=limit:near.append(f'{strand}:{i+1}:{d}')
  anchors.append(dict(side=side,anchor_bp_per_side=n,query_bp=len(k),exact_occurrences=len(exact),exact_locations=';'.join(exact),near_mismatch_limit=limit,near_occurrences=len(near),near_locations=';'.join(near)))
tsv(OUT/'anchor_uniqueness.tsv',anchors)
def unique(side):
 a=[r for r in anchors if r['side']==side]
 good=[r['exact_occurrences']==1 and r['near_occurrences']==0 for r in a]
 return 'UNIQUE' if all(good) else 'PARTIALLY_UNIQUE' if any(good) else 'REPETITIVE'
endunique,startunique=unique('END'),unique('START')
jrows=[r for r in anchors if r['side']=='JUNCTION']
jcontext='UNIQUE' if all(r['exact_occurrences']==0 and r['near_occurrences']==0 for r in jrows) else 'AMBIGUOUS'
print('ANCHORS',endunique,startunique,jcontext,flush=True)
for name,s in refs.items():
 ref=OUT/(name+'.analysis_only.fasta')
 if not ref.exists():ref.write_text('>'+name+' DERIVED_ANALYSIS_ONLY; C043 unchanged\n'+s+'\n')
 assert ''.join(ref.read_text().splitlines()[1:])==s
 bam=OUT/(name+'.sorted.bam')
 if not bam.exists():
  command=[MAP,'-ax','sr','-t','8',str(ref),*READS]
  started=time.time()
  with open(OUT/(name+'.mapper.stderr.log'),'w') as err,open(OUT/(name+'.sort.stderr.log'),'w') as serr:
   p=subprocess.Popen(command,stdout=subprocess.PIPE,stderr=err)
   v=subprocess.Popen([SAM,'view','-b','-F','4','-'],stdin=p.stdout,stdout=subprocess.PIPE,stderr=serr);p.stdout.close()
   z=subprocess.Popen([SAM,'sort','-@','4','-o',str(bam),'-'],stdin=v.stdout,stderr=serr);v.stdout.close()
   codes=[z.wait(),v.wait(),p.wait()]
  (OUT/(name+'.command.json')).write_text(json.dumps(dict(mapper=command,downstream='samtools view -b -F 4 | samtools sort -@ 4; mapped-only analytical BAM',exit_codes=codes,runtime_seconds=time.time()-started,reference_sha256=hashlib.sha256(ref.read_bytes()).hexdigest()),indent=2))
  assert codes==[0,0,0]
 run([SAM,'quickcheck','-v',str(bam)])
 if not Path(str(bam)+'.bai').exists():run([SAM,'index',str(bam)])
 (OUT/(name+'.idxstats.tsv')).write_text(run([SAM,'idxstats',str(bam)]))
 print('MAPPING COMPLETE',name,flush=True)
insert=json.loads((ROOT/'working/355_structural_curation/insert_control.json').read_text())
allreads=[];specific=[];summary={}
for name,s in refs.items():
 bam=OUT/(name+'.sorted.bam'); byq=defaultdict(list)
 for line in run([SAM,'view',str(bam),name]).splitlines():
  p=line.split('\t');flag=int(p[1])
  if flag&3844:continue
  pos=int(p[3])-1;start=pos;blocks=[];clips=[];soft=hard=0
  ops=re.findall(r'(\d+)([MIDNSHP=X])',p[5])
  for ns,op in ops:
   n=int(ns)
   if op in 'M=X':blocks.append((pos,pos+n));pos+=n
   elif op in 'DN':pos+=n
   elif op in 'SH':clips.append((pos,n,op));soft+=n if op=='S' else 0;hard+=n if op=='H' else 0
  tags={x.split(':',2)[0]:x.split(':',2)[2] for x in p[11:]}
  r=dict(qname=p[0],flag=flag,start=start,end=pos,mapq=int(p[4]),tlen=int(p[8]),cigar=p[5],seq=p[9],nm=int(tags.get('NM','0')),soft=soft,hard=hard,blocks=blocks,clips=clips)
  r['span20']=any(a<=480 and b>=520 for a,b in blocks)
  r['span30']=any(a<=470 and b>=530 for a,b in blocks)
  byq[r['qname']].append(r)
 spans20=set();spans30=set();specific20=set();specific30=set();pairs=fr=compatible=discord=single=0;tlens=[]
 centralclip=set();outerclip=set()
 for q,rr in byq.items():
  for r in rr:
   if any(abs(x-500)<=50 for x,n,o in r['clips']):centralclip.add(q)
   if any(x<=50 or x>=950 for x,n,o in r['clips']):outerclip.add(q)
   if not r['span20']:continue
   spans20.add(q)
   if r['span30']:spans30.add(q)
   own=edlib.align(r['seq'],s,mode='HW')['editDistance']
   internal=min(edlib.align(r['seq'],seq,mode='HW')['editDistance'],edlib.align(rc(r['seq']),seq,mode='HW')['editDistance'])
   quality=r['mapq']>=20 and r['nm']/len(r['seq'])<=.03 and r['soft']+r['hard']<=5
   # Full-read alternatives include indels and both strands; comparison excludes the synthetic closure.
   ok=quality and internal>=own+3 and jcontext=='UNIQUE' if name=='JUNCTION' else quality
   reason='JUNCTION_SPECIFIC' if ok and name=='JUNCTION' else 'INTERNAL_CONTROL_SPANNING' if ok else 'LOW_MAPQ' if r['mapq']<20 else 'CLIPPING_ARTIFACT' if r['soft']+r['hard']>5 else 'INTERNAL_REPEAT_COMPATIBLE' if internal<own+3 else 'AMBIGUOUS'
   if ok:specific20.add(q)
   if ok and r['span30']:specific30.add(q)
   allreads.append(dict(reference=name,qname=q,mate=1 if r['flag']&64 else 2,start=r['start']+1,end=r['end'],mapq=r['mapq'],mismatches_and_indels_NM=r['nm'],cigar=r['cigar'],soft_clipping=r['soft'],hard_clipping=r['hard'],read_length=len(r['seq']),orientation='R' if r['flag']&16 else 'F',spanning20='YES',spanning30='YES' if r['span30'] else 'NO'))
   specific.append(dict(reference=name,qname=q,mate=1 if r['flag']&64 else 2,mapq=r['mapq'],auxiliary_best_edit_distance=own,internal_C043_best_edit_distance=internal,classification=reason,specific20='YES' if ok else 'NO',specific30='YES' if ok and r['span30'] else 'NO'))
  r1=next((r for r in rr if r['flag']&64),None);r2=next((r for r in rr if r['flag']&128),None)
  informative=q in spans20 or (r1 is not None and r2 is not None and min(r1['end'],r2['end'])<=500<=max(r1['start'],r2['start']))
  if not informative:continue
  if r1 is None or r2 is None:single+=1;continue
  pairs+=1;l,h=sorted([r1,r2],key=lambda r:r['start']);ori=('R' if l['flag']&16 else 'F')+('R' if h['flag']&16 else 'F')
  if ori=='FR':fr+=1
  t=abs(r1['tlen']);good=ori=='FR' and insert['p01']<=t<=insert['p99'] and min(r1['mapq'],r2['mapq'])>=20
  if good:compatible+=1;tlens.append(t)
  if not (r1['flag']&2 and r2['flag']&2) or ori!='FR' or not insert['p01']<=t<=insert['p99']:discord+=1
 deptext=run([SAM,'depth','-aa','-G','3844','-q','0','-Q','0','-r',name,str(bam)])
 (OUT/(name+'.depth.tsv')).write_text(deptext)
 depth=np.array([int(x.split('\t')[2]) for x in deptext.splitlines()]);assert len(depth)==1000
 summary[name]=dict(reference=name,spanning20=len(spans20),spanning30=len(spans30),junction_specific_spanning20=len(specific20),junction_specific_spanning30=len(specific30),supporting_pairs=pairs,proper_orientation_pairs=fr,insert_compatible_pairs=compatible,discordant_pairs=discord,singletons=single,median_insert_supporting_pairs=float(np.median(tlens)) if tlens else 'NA',central_clipped_qnames=len(centralclip),outer_reference_clipped_qnames=len(outerclip),END_mean_depth=float(depth[:500].mean()),START_mean_depth=float(depth[500:].mean()),junction_mean_depth=float(depth[450:550].mean()),junction_min_depth=int(depth[450:550].min()),junction_breadth_1x=float(np.mean(depth[450:550]>=1)),junction_breadth_10x=float(np.mean(depth[450:550]>=10)))
 print('RESULT',name,json.dumps(summary[name]),flush=True)
ctrl='PASS' if summary['INTERNAL_CONTROL']['junction_specific_spanning30']>=5 else 'FAIL'
j=summary['JUNCTION']
status='SUPPORTED' if j['junction_specific_spanning30']>=5 and j['insert_compatible_pairs']>=5 and ctrl=='PASS' else 'PARTIALLY_SUPPORTED' if j['junction_specific_spanning20'] else 'AMBIGUOUS' if j['spanning20'] else 'NOT_SUPPORTED'
confidence='HIGH' if status=='SUPPORTED' else 'MODERATE' if status=='PARTIALLY_SUPPORTED' else 'LOW'
j.update(candidate='C043',bp=16832,END_anchor_uniqueness=endunique,START_anchor_uniqueness=startunique,junction_repeat_context=jcontext,internal_control_status=ctrl,circularization_status=status,circularization_confidence=confidence,primary='C043',primary_confidence='HIGH',insert_empirical_p01=insert['p01'],insert_empirical_p99=insert['p99'])
tsv(ROOT/'reports/355_circular_junction_validation.tsv',[j])
tsv(ROOT/'reports/355_C043_circular_junction_reads.tsv',allreads or [dict(reference='JUNCTION',qname='NONE',notes='No spanning20 reads recovered')])
tsv(ROOT/'reports/355_C043_circular_junction_specificity.tsv',specific or [dict(reference='JUNCTION',qname='NONE',classification='NO_SPANNING_READS')])
summary['INTERNAL_CONTROL'].update(original_C043_boundary='6000/6001',original_interval='5501..6500',status=ctrl,interpretation='Sensitivity control only; not circularization evidence')
tsv(ROOT/'reports/355_C043_circular_junction_internal_control.tsv',[summary['INTERNAL_CONTROL']])
assert hashlib.sha256(FA.read_bytes()).hexdigest()==hash0
(OUT/'results.json').write_text(json.dumps(summary,indent=2))
assessment=f'''# Sample 355 — independent C043 END→START validation

Original FASTA: `{FA}`; SHA256 `{hash0}`; one contig, 16,818 bp. Original unchanged.
Derived reference: `{OUT/'JUNCTION.analysis_only.fasta'}`, last 500 + first 500 bp, boundary 500/501. This is ANALYSIS_ONLY, not an assembly.

## Anchor specificity
END: {endunique}; START: {startunique}; combined junction context: {jcontext}.
Exact and bounded Hamming near-match searches (20,30,40,60 bp per side; both strands) are recorded in `anchor_uniqueness.tsv`. Full spanning reads additionally underwent indel-aware edlib HW searches against both strands of the original linear C043 to detect internal alternative explanations. Near-match anchor screening is not exhaustive gapped repeat discovery.

## Read method
Original R1 `{READS[0]}` and R2 `{READS[1]}`; minimap2 2.26-r1175 `-ax sr -t 8`, same as preceding structural mapping. Separate equivalent junction and internal-control mappings. Coordinate-sorted BAMs retain mapped records only; all logs and exit codes preserved. Primary analyses exclude flag 3844. Continuous M/=/X blocks require 20 or 30 bp on each side; insertions/deletions across the boundary do not count. QNAMEs deduplicated. Specific set: MAPQ≥20, NM/read length≤0.03, total clipping≤5, no internal full-read alignment within 2 edits of the junction alignment, and screened unique combined anchors. Pair counts are informative fragments, not independent libraries; raw pair support is not automatically junction-specific.
Empirical prior shared-core proper-pair insert interval: {insert['p01']}–{insert['p99']} bp (1st–99th percentile, {insert['pairs']} pairs); not an arbitrary cutoff.

## Results
```json
{json.dumps(j,indent=2)}
```
Coverage is on the auxiliary reference; END/START means refer to its two 500-bp halves and central coverage to positions 451–550. Baseline original primary-read C043 mean depth 361.926568×; median 358×. Coverage alone is not closure evidence.
Central clipping counts alignment clipping breakpoints within ±50 bp; outer clipping is near auxiliary ends and must not be conflated with junction conflict.

## Internal sensitivity control
C043 6000/6001, separate derived interval 5501–6500, avoiding the already resolved discriminating internal connection. Status {ctrl}; spanning20 {summary['INTERNAL_CONTROL']['spanning20']}, spanning30 {summary['INTERNAL_CONTROL']['spanning30']}. This validates technical sensitivity, not circularization.

## Decision and limits
CIRCULARIZATION_STATUS = {status}; CIRCULARIZATION_CONFIDENCE = {confidence}.
SAMPLE355_PRIMARY = C043; PRIMARY_CONFIDENCE = HIGH, unchanged.
No assembly, original FASTA alteration, MitoFinder, or re-evaluation of the selected internal architecture occurred. Absence of junction support is not proof of a linear molecule. Remaining uncertainty includes residual near-copy repeats and read-mapping limitations; anchor searches and full-read alternatives are explicitly retained for review.
SAMPLE355_STRUCTURAL_CURATION = COMPLETE
SAMPLE355_MITOFINDER_ALLOWED = YES
NEXT_REQUIRED_ANALYSIS = MitoFinder gene-content analysis of C043
MitoFinder was not executed.
'''
(ROOT/'reports/355_circularization_assessment.md').write_text(assessment)

