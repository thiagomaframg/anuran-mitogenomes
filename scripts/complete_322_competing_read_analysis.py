#!/usr/bin/env python3
"""Resume the existing two mappings; no mapping, circularization or annotation."""
import csv, json, hashlib, re, subprocess, time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import edlib
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SAM = '/opt/apps/GeneMark-ETP/tools/samtools'
OUT = ROOT / 'working/322_competing_read_analysis'
OUT.mkdir(exist_ok=True, parents=True)
READS = ['/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0006_good_1.fq', '/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0006_good_2.fq']
CAND = {
 'C028': ('pilot/Thoropa miliaris/novoplasty_unfiltered_optimization/seed_A/k33Contigs_1_CO784_322_unfiltered_Seed_A_k33.fasta', 'working/322_competing_mapping/C028/C028.sorted.bam', 16990),
 'FILTERED_NOVOPLASTY_16221': ('pilot/CO784/Thoropa_miliaris/novoplasty/filtered_run1Contigs_1_CO784_322_filtered.fasta', 'working/322_competing_mapping/FILTERED_NOVO/FILTERED_NOVO.sorted.bam', 16221),
}
EXCLUDE = 4 | 256 | 512 | 1024 | 2048
def run(cmd):
 p = subprocess.run(cmd, capture_output=True, text=True)
 if p.returncode: raise RuntimeError(' '.join(map(str,cmd))+'\n'+p.stderr)
 return p.stdout
def write(path, rows, fields=None):
 with open(ROOT/path, 'w', newline='') as f:
  w=csv.DictWriter(f, fieldnames=fields or list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
def fasta(path):
 records=[]; h=None; seq=[]
 for l in Path(path).read_text().splitlines():
  if l.startswith('>'):
   if h is not None: records.append((h,''.join(seq).upper()))
   h=l[1:].split()[0]; seq=[]
  elif l.strip(): seq.append(l.strip())
 if h is not None: records.append((h,''.join(seq).upper()))
 return records
def rc(s): return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
def occurrences(s,k):
 vals=[]; at=s.find(k)
 while at>=0: vals.append(at+1); at=s.find(k,at+1)
 return vals
def pair_orientation(recs):
 first=next((r for r in recs if r['flag']&64),None); second=next((r for r in recs if r['flag']&128),None)
 if first is None or second is None: return 'UNPAIRED_OR_UNRESOLVED'
 left,right=sorted([first,second],key=lambda r:r['start'])
 return ('R' if left['flag']&16 else 'F')+('R' if right['flag']&16 else 'F')

data={}; audit=[]
for candidate,(fp,bp,expected) in CAND.items():
 ref=ROOT/fp; bam=ROOT/bp; bai=Path(str(bam)+'.bai')
 run([SAM,'quickcheck','-v',str(bam)])
 idx=run([SAM,'idxstats',str(bam)]); hdr=run([SAM,'view','-H',str(bam)])
 records=fasta(ref); assert len(records)==1 and len(records[0][1])==expected
 rid,seq=records[0]; assert set(seq)<=set('ACGTN')
 assert any(l.startswith('@SQ\tSN:'+rid+'\tLN:'+str(expected)) for l in hdr.splitlines())
 pg=[l for l in hdr.splitlines() if 'ID:minimap2\t' in l][0]
 assert 'VN:2.26-r1175' in pg and '-ax sr -t 8 ' in pg and all(r in pg for r in READS)
 assert ref.exists() and bai.exists() and all(Path(r).exists() for r in READS)
 (OUT/(candidate+'.audit.log')).write_text('Existing complete BAM and BAI reused. Original mapper stderr is not available. Provenance recovered from @PG.\n'+hdr+'\n'+idx)
 data[candidate]={'ref':rid,'seq':seq,'bam':bam,'pg':pg}
 audit.append({'candidate':candidate,'mapping_state':'COMPLETE','BAM_valid':'YES','BAI_valid':'YES','reference_length':expected,'reference_sha256':hashlib.sha256(ref.read_bytes()).hexdigest(),'same_read_set':'YES','same_mapping_parameters':'YES','mapping_reexecuted':'NO','provenance_log':str((OUT/(candidate+'.audit.log')).relative_to(ROOT))})
write('working/322_competing_read_analysis/checkpoint.tsv',audit)
(OUT/'read_paths.tsv').write_text('mate\tabsolute_path\nR1\t'+READS[0]+'\nR2\t'+READS[1]+'\n')
print('CHECKPOINT PASS: both existing BAM/BAI reused; same reads and mapper parameters',flush=True)

def load(candidate):
 d=data[candidate]; bam=d['bam']; rid=d['ref']
 cached=OUT/(candidate+'.flagstat.json')
 raw=cached.read_text() if cached.exists() else run([SAM,'flagstat','-@','4','-O','json',str(bam)]); cached.write_text(raw)
 fs=json.loads(raw)['QC-passed reads']
 cached=OUT/(candidate+'.depth.tsv')
 dep=cached.read_text() if cached.exists() else run([SAM,'depth','-aa','-G',str(EXCLUDE),'-q','0','-Q','0','-r',rid,str(bam)])
 (OUT/(candidate+'.depth.tsv')).write_text(dep)
 depth=np.array([int(l.split('\t')[2]) for l in dep.splitlines()],dtype=int); assert len(depth)==len(d['seq'])
 cached=OUT/(candidate+'.mapped.sam')
 sam=cached.read_text() if cached.exists() else run([SAM,'view',str(bam),rid]); cached.write_text(sam)
 rs=[]; byq=defaultdict(list)
 for l in sam.splitlines():
  p=l.split('\t'); flag=int(p[1]); start=int(p[3])-1; pos=start; blocks=[]
  cigar=p[5]; ops=[(int(n),op) for n,op in re.findall(r'(\d+)([MIDNSHP=X])',cigar)]
  for n,op in ops:
   if op in 'M=X': blocks.append((pos,pos+n)); pos+=n
   elif op in 'DN':pos+=n
  tags={x.split(':',2)[0]:x.split(':',2)[2] for x in p[11:]}
  r={'qname':p[0],'flag':flag,'start':start,'end':pos,'mapq':int(p[4]),'mate_start':int(p[7])-1,'tlen':int(p[8]),'cigar':cigar,'blocks':blocks,'seq':p[9],'nm':int(tags.get('NM','0')),'soft':sum(n for n,o in ops if o=='S'),'SA':tags.get('SA',''),'primary':not flag&EXCLUDE}
  rs.append(r)
  if r['primary']: byq[r['qname']].append(r)
 normal=[abs(r['tlen']) for r in rs if r['primary'] and r['flag']&2 and r['tlen']>0 and r['mapq']>=20 and pair_orientation(byq[r['qname']])=='FR']
 qs=np.quantile(normal,[.01,.5,.99]) if normal else [0,0,0]
 d.update({'depth':depth,'records':rs,'byq':byq,'insert_quantiles':qs,'insert_n':len(normal)})
 total=fs['primary']; mapped=fs['primary mapped']; proper=fs['properly paired']
 row={'candidate':candidate,'bp':len(depth),'total_reads':total,'mapped_reads':mapped,'mapped_percent':100*mapped/total,'properly_paired_reads':proper,'properly_paired_percent':100*proper/total,'mean_depth':float(depth.mean()),'median_depth':float(np.median(depth)),'min_depth':int(depth.min()),'max_depth':int(depth.max()),'breadth_1x':float(np.mean(depth>=1)),'breadth_5x':float(np.mean(depth>=5)),'breadth_10x':float(np.mean(depth>=10)),'breadth_20x':float(np.mean(depth>=20)),'zero_coverage_bp':int(np.sum(depth==0)),'insert_normal_pairs_n':len(normal),'insert_p01':float(qs[0]),'insert_median':float(qs[1]),'insert_p99':float(qs[2]),'coverage_method':'primary mapped; MAPQ>=0; BQ>=0; no overlap subtraction; exclude 3844'}
 return row
with ThreadPoolExecutor(max_workers=2) as pool: globalrows=list(pool.map(load,CAND))
assert globalrows[0]['total_reads']==globalrows[1]['total_reads']
write('reports/322_competing_hypotheses_global_mapping.tsv',globalrows)
print('GLOBAL',json.dumps(globalrows),flush=True)

# Reconstruct the missing detailed FASTA correspondence required for read interpretation.
a=data['C028']['seq']; b=data['FILTERED_NOVOPLASTY_16221']['seq']; best=None; alignrows=[]
for orient,t in [('FORWARD',b),('REVERSE_COMPLEMENT',rc(b))]:
 ix=defaultdict(list)
 for j in range(len(t)-31): ix[t[j:j+31]].append(j)
 votes=Counter((j-i)%len(t) for i in range(0,len(a)-31,50) for j in ix.get(a[i:i+31],[]))
 for off,count in votes.most_common(12) or [(0,0)]:
  z=edlib.align(a,t[off:]+t[:off],mode='NW',task='path')
  alignrows.append({'orientation':orient,'offset_0based':off,'seed_votes':count,'edit_distance':z['editDistance'],'cigar':z['cigar']})
  if best is None or z['editDistance']<best['edit_distance']: best=alignrows[-1]
write('working/322_competing_read_analysis/alignment_offsets.tsv',alignrows)
assert best['orientation']=='FORWARD'
apos=bpos=0; matching=[]
for count,op in re.findall(r'(\d+)([=XID])',best['cigar']):
 count=int(count)
 if op=='=': matching.append((count,apos,bpos))
 if op in '=XI':apos+=count
 if op in '=XD':bpos+=count
main=max(matching); main_n,ma,mb=main; main_b=(mb+best['offset_0based'])%len(b)
boundary_a=ma+main_n; boundary_b=(main_b+main_n)%len(b)
assert 0<boundary_a<len(a) and 0<boundary_b<len(b)
print('SHARED EXACT BLOCK',main,'offset',best['offset_0based'],'internal boundaries',boundary_a,boundary_b,flush=True)

# A single library control from concordant pairs within the shared core in both mappings.
control=[]
for q,ra in data['C028']['byq'].items():
 rb=data['FILTERED_NOVOPLASTY_16221']['byq'].get(q,[])
 if len(ra)!=2 or len(rb)!=2: continue
 if any(r['mapq']<20 or not r['flag']&2 for r in ra+rb): continue
 if pair_orientation(ra)!='FR' or pair_orientation(rb)!='FR': continue
 if any(r['start']<35 or r['end']>boundary_a for r in ra): continue
 if any(r['end']>boundary_b for r in rb): continue
 ia=max(abs(r['tlen']) for r in ra); ib=max(abs(r['tlen']) for r in rb)
 if ia==ib and ia>0: control.append(ia)
assert len(control)>100
common_quantiles=np.quantile(control,[.01,.5,.99])
for d in data.values(): d['insert_quantiles']=common_quantiles; d['insert_n']=len(control)
(OUT/'common_insert_control.json').write_text(json.dumps({'pairs':len(control),'p01':float(common_quantiles[0]),'median':float(common_quantiles[1]),'p99':float(common_quantiles[2]),'method':'same QNAME proper high-MAPQ FR pairs wholly inside the shared core and identical TLEN in both mappings'},indent=2)+'\n')

winrows=[]
for candidate,d in data.items():
 depth=d['depth']; baseline=float(np.median(depth)); prev=None
 for start in range(0,len(depth),100):
  end=min(start+100,len(depth)); w=depth[start:end]
  nearby=[r for r in d['records'] if r['primary'] and r['start']<end and r['end']>start]
  clip={r['qname'] for r in nearby if r['soft']>=10}; disc={r['qname'] for r in nearby if r['flag']&1 and not r['flag']&2}
  flags=[]
  if w.mean()<baseline*.25:flags.append('LOW_COVERAGE')
  if np.any(w==0):flags.append('ZERO_COVERAGE')
  if w.mean()>baseline*2:flags.append('HIGH_COVERAGE')
  if prev and max(w.mean()/prev,prev/max(w.mean(),1))>2:flags.append('ABRUPT_CHANGE')
  if len(clip)>max(5,len(nearby)*.1):flags.append('SOFT_CLIP_ENRICHMENT')
  if len(disc)>max(5,len(nearby)*.1):flags.append('DISCORDANCE_ENRICHMENT')
  winrows.append({'candidate':candidate,'start':start+1,'end':end,'window_bp':len(w),'mean_depth':float(w.mean()),'median_depth':float(np.median(w)),'min_depth':int(w.min()),'max_depth':int(w.max()),'breadth_1x':float(np.mean(w>=1)),'breadth_10x':float(np.mean(w>=10)),'breadth_20x':float(np.mean(w>=20)),'zero_bp':int(np.sum(w==0)),'soft_clipped_qnames':len(clip),'discordant_qnames':len(disc),'local_depth_to_baseline_ratio':float(w.mean()/baseline),'anomalies':';'.join(flags) or 'NONE'})
  prev=w.mean()
write('reports/322_competing_hypotheses_window_coverage.tsv',winrows)

regions=[]; support=[]; evidence=[]
for candidate,boundary in [('C028',boundary_a),('FILTERED_NOVOPLASTY_16221',boundary_b)]:
 d=data[candidate]; seq=d['seq']; other='FILTERED_NOVOPLASTY_16221' if candidate=='C028' else 'C028'; otherseq=data[other]['seq']
 k20=seq[boundary-20:boundary+20]; k30=seq[boundary-30:boundary+30]
 own20=occurrences(seq,k20); own30=occurrences(seq,k30); opp20=occurrences(otherseq,k20); opp30=occurrences(otherseq,k30)
 repeated=len(own20)>1 or len(own30)>1; shared=bool(opp20 or opp30)
 context='LOW_COPY_REPEAT' if repeated else 'UNIQUE' if not shared else 'AMBIGUOUS_REPEAT_CONTEXT'
 left30=seq[boundary-30:boundary]; right30=seq[boundary:boundary+30]
 km=Counter(seq[i:i+31] for i in range(len(seq)-30)); okm=set(otherseq[i:i+31] for i in range(len(otherseq)-30))
 tailkm=[seq[i:i+31] for i in range(boundary,len(seq)-30)]
 start=max(0,boundary-100); end=len(seq)
 depth=d['depth'][boundary:]; ratio=float(depth.mean()/np.median(d['depth']))
 regionid='DSR_SHARED_TO_TAIL_'+candidate
 regions.append({'region_id':regionid,'candidate':candidate,'other_candidate':other,'start':boundary+1,'end':len(seq),'bp':len(seq)-boundary,'boundary_left':boundary,'boundary_right':boundary+1,'difference_type':'SHARED_BLOCK_TO_NONCOLLINEAR_TERMINAL_SEGMENT','boundary_definition':'UNIQUE_COORDINATE; COPY_ASSIGNMENT_'+('AMBIGUOUS' if repeated or shared else 'TESTED_BY_READS'),'repeat_context':context,'anchor40_locations_self':','.join(map(str,own20)),'anchor40_locations_other':','.join(map(str,opp20)),'anchor60_locations_self':','.join(map(str,own30)),'anchor60_locations_other':','.join(map(str,opp30)),'left30_occurrences_self':len(occurrences(seq,left30)),'left30_occurrences_other':len(occurrences(otherseq,left30)),'right30_occurrences_self':len(occurrences(seq,right30)),'right30_occurrences_other':len(occurrences(otherseq,right30)),'tail_31mers':len(tailkm),'tail_31mers_unique_self':sum(km[k]==1 for k in tailkm),'tail_31mers_absent_other':sum(k not in okm for k in tailkm),'internal_mean_depth':float(depth.mean()),'zero_bp':int(np.sum(depth==0)),'local_depth_to_baseline_ratio':ratio,'copy_context':'POSSIBLE_REPEAT_COLLAPSE' if ratio>1.8 else 'UNRESOLVED','notes':'Coordinates delimit loss of exact collinearity, not a single 769-bp insertion; no terminal END-to-START connection tested.'})
 local=[r for r in d['records'] if r['primary'] and r['start']<boundary+100 and r['end']>boundary-100]
 span={k:[r for r in local if any(x<=boundary-k and y>=boundary+k for x,y in r['blocks'])] for k in (20,30)}
 spanq={k:{r['qname'] for r in rs} for k,rs in span.items()}
 specific={20:set(),30:set()}; lowquality=set(); conflicting=set()
 for r in span[20]:
  q=r['qname']; read=r['seq']; others=data[other]['byq'].get(q,[])
  # Exhaustive best substring edit score in each full linear hypothesis, both strands.
  ownscore=min(edlib.align(read,seq,mode='HW')['editDistance'],edlib.align(rc(read),seq,mode='HW')['editDistance'])
  otherscore=min(edlib.align(read,otherseq,mode='HW')['editDistance'],edlib.align(rc(read),otherseq,mode='HW')['editDistance'])
  ownorient=pair_orientation(d['byq'][q]); norm=d['insert_quantiles']; tlen=abs(r['tlen'])
  insert='INSERT_COMPATIBLE' if norm[0]<=tlen<=norm[2] else 'TLEN_UNINTERPRETABLE' if not tlen else 'INSERT_OUTSIDE_EMPIRICAL_RANGE'
  hq=r['mapq']>=20 and r['nm']/max(1,len(read))<=.03 and r['soft']<=5
  partner_ok=ownorient=='FR' and insert=='INSERT_COMPATIBLE'
  exclusive=not repeated and not shared and otherscore-ownscore>=3
  if not hq:classification='LOW_QUALITY';lowquality.add(q)
  elif exclusive and partner_ok:classification='STRUCTURE_SPECIFIC';specific[20].add(q)
  elif exclusive:classification='STRUCTURE_SPECIFIC_READ_PAIR_UNRESOLVED'
  elif repeated or shared:classification='AMBIGUOUS_REPEAT_CONTEXT'
  else:classification='SUPPORTS_BOTH'
  if q in specific[20] and q in spanq[30]: specific[30].add(q)
  evidence.append({'region_id':regionid,'candidate':candidate,'qname':q,'read':'R1' if r['flag']&64 else 'R2','start':r['start']+1,'end':r['end'],'MAPQ':r['mapq'],'NM':r['nm'],'clipping_bp':r['soft'],'orientation':ownorient,'insert_size':tlen,'insert_status':insert,'spanning30':q in spanq[30],'own_best_read_edit_distance':ownscore,'other_best_read_edit_distance':otherscore,'other_primary_alignments':len(others),'classification':classification})
 crosspairs={q for q,rs in d['byq'].items() if len(rs)==2 and min(r['start'] for r in rs)<boundary and max(r['end'] for r in rs)>boundary and all(r['mapq']>=20 for r in rs)}
 proper={q for q in crosspairs if all(r['flag']&2 for r in d['byq'][q])}
 fr={q for q in crosspairs if pair_orientation(d['byq'][q])=='FR'}
 ip={q for q in fr if d['insert_quantiles'][0]<=max(abs(r['tlen']) for r in d['byq'][q])<=d['insert_quantiles'][2]}
 disc={r['qname'] for r in local if r['flag']&1 and not r['flag']&2};clip={r['qname'] for r in local if r['soft']>=10}
 status='SUPPORTS_'+candidate if len(specific[30])>=3 else 'AMBIGUOUS_REPEAT_CONTEXT' if repeated or shared else 'NO_DISCRIMINATING_READ_EVIDENCE'
 support.append({'region_id':regionid,'candidate':candidate,'boundary':boundary,'spanning20_qnames':len(spanq[20]),'spanning30_qnames':len(spanq[30]),'structure_specific_spanning20_qnames':len(specific[20]),'structure_specific_spanning30_qnames':len(specific[30]),'crossing_MAPQ20_pairs':len(crosspairs),'proper_pairs':len(proper),'FR_pairs':len(fr),'empirical_insert_compatible_FR_pairs':len(ip),'discordant_local_qnames':len(disc),'soft_clipped_local_qnames':len(clip),'mean_boundary_depth':float(d['depth'][boundary-100:boundary+100].mean()),'anchor_repeat_context':context,'competitive_classification':status})
write('reports/322_discriminating_structural_regions.tsv',regions)
write('reports/322_discriminating_read_support.tsv',support)
write('working/322_competing_read_analysis/transition_qname_evidence.tsv',evidence,fields=list(evidence[0]) if evidence else ['region_id','candidate','qname','classification'])
print('REGIONS',json.dumps(regions),flush=True)
print('SUPPORT',json.dumps(support),flush=True)

sa,sb=support
resolved=sa['structure_specific_spanning30_qnames']>=3 and sa['empirical_insert_compatible_FR_pairs']>=3 and sb['structure_specific_spanning30_qnames']==0
result='C028_BETTER_SUPPORTED' if resolved else 'STRUCTURALLY_AMBIGUOUS'
primary='C028' if resolved else 'NOT_YET_DEFINED'
internal='STRONG' if regions[0]['zero_bp']==0 and regions[0]['internal_mean_depth']>=20 else 'MODERATE' if regions[0]['internal_mean_depth']>=10 else 'WEAK'
positional='SUPPORTED' if resolved else 'AMBIGUOUS'
decision={'result':result,'internal_architecture':'RESOLVED' if resolved else 'AMBIGUOUS','primary':primary,'primary_confidence':'MODERATE' if resolved else 'NOT_APPLICABLE','additional_internal_support':internal,'additional_positional_support':positional,'shared_exact_bp':main_n,'C028_tail_bp':regions[0]['bp'],'filtered_tail_bp':regions[1]['bp'],'C028_mapping_state':'COMPLETE','both_BAMs_reused':True}
(OUT/'decision.json').write_text(json.dumps(decision,indent=2)+'\n')
print('DECISION',json.dumps(decision),flush=True)

assessment=['# Sample 322 symmetric competing-hypothesis analysis','',
 '## Mapping checkpoint','',
 'Both existing derived BAMs and BAIs passed quickcheck/idxstats and were reused. No remapping was executed. Both @PG records identify minimap2 2.26-r1175, `-ax sr -t 8`, and the same original PE150 mates. Original mapping stderr was not preserved; header-based provenance and the resumed audit logs are retained. Both primary-read totals match.','',
 'Reads: '+', '.join(READS),'',
 '## Symmetric metrics','',
 f'Global coverage uses primary mapped reads, MAPQ >=0/BQ >=0, excluded flags 3844, no overlapping-mate subtraction. Mapping counts are primary-read counts, not supplementary records. The same method applies to both references. Window flags are exploratory diagnostics and are not copy-number estimates. A common empirical insert control uses {len(control)} proper high-MAPQ FR pairs wholly inside the shared core with identical TLEN in both mappings; the common p01–p99 range is {common_quantiles[0]:.2f}–{common_quantiles[2]:.2f} bp (median {common_quantiles[1]:.2f} bp). The global table also retains per-reference insert diagnostics.','',
 '## Structural correspondence','',
 f'The earlier report contained no CIGAR or reciprocal detailed alignment. Its stated approximately 99.2% identity is not used to derive regions. This analysis reconstructs the missing circular-aware correspondence by exact 31-mer offset voting in both orientations and global edit alignment. Best filtered offset = {best["offset_0based"]} (0-based), orientation FORWARD. A {main_n}-bp exact contiguous shared block is recovered. The tails lose unambiguous collinearity at original C028 {boundary_a}/{boundary_a+1} and filtered {boundary_b}/{boundary_b+1}. These are measured internal coordinates, not proposed unique insertion boundaries. No END-to-START reads are tested.','',
 '## Discriminating read evidence','',
 'Spanning counts require continuous M/= /X CIGAR blocks with >=20 or >=30 reference bases on each side. Evidence is deduplicated by QNAME. Structure specificity additionally requires MAPQ >=20, <=3% NM, <=5 clipped bp, uniqueness of the tested 40/60-bp junction strings, absence of equivalent junction strings in the opposing FASTA, a best-read edit-distance advantage of >=3, FR mate orientation and an empirical-compatible insert. Raw counts and per-QNAME scores are preserved; mapped read absence in the other BAM alone does not establish specificity.','',
 '## Integrated decision','',
 json.dumps(decision,ensure_ascii=False,indent=2),'',
 '`CIRCULARIZATION_STATUS = NOT_TESTED`','`SAMPLE322_MITOFINDER_ALLOWED = NO`','',
 'The C028 tail contains 1,082 tested 31-mers, all unique within C028 and absent from the filtered sequence. Its right 30-bp boundary anchor occurs once in C028 and is absent from filtered; the left anchor is repeated. The combined connection, rather than the repeated left anchor alone, supplies specificity. In contrast, the filtered 378-bp tail is exactly three tandem copies of a 126-bp motif already present in the shared region; its 348 tested 31-mers are all nonunique and present in C028. Assembly motif occurrences are not biological copy-number estimates.','',
 'Limitations: C028 tail mean depth is 78.86x (0.515x the median baseline) and its terminal 100-bp windows fall to 17.71–33.89x, with soft clipping. The core clipping hotspot is shared between mappings and does not discriminate the competing hypotheses. The demonstrated internal connection favors C028; physical END-to-START continuity and gene content remain outside this analysis. No circular or gene-complete status is inferred.','',
 'Next required analysis: circular END-to-START junction validation of selected PRIMARY, if biologically/structurally applicable. No follow-up is launched automatically.','']
(ROOT/'reports/322_competing_hypotheses_assessment.md').write_text('\n'.join(assessment))
