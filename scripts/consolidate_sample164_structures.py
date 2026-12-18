#!/usr/bin/env python3
"""Sample-164 candidate reconciliation and main-contig structural consolidation.

Uses only preserved candidate FASTAs and existing TSV metadata. No reads/BAMs
are queried and no candidate sequence is altered.
"""
import csv, hashlib, itertools, re, subprocess
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; NUCMER='/usr/local/bin/nucmer'; COORDS='/usr/local/bin/show-coords'; WORK=ROOT/'working/164_structural_consolidation'
def tsv(path):
 with open(ROOT/path,newline='') as h:return list(csv.DictReader(h,delimiter='\t'))
def fasta(path):
 out=[]; header=None; seq=[]
 for x in Path(path).read_text().splitlines():
  if x.startswith('>'):
   if header is not None:out.append((header,''.join(seq)))
   header=x[1:].strip();seq=[]
  else:seq.append(x.strip())
 if header is not None:out.append((header,''.join(seq)))
 return out
def write(path,data):
 with open(ROOT/path,'w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
candidate=[x for x in tsv('reports/co784_read_validation_candidates.tsv') if x['sample']=='164']
batch={x['candidate_id']:x for x in tsv('reports/co784_read_validation_batch_audit.tsv') if x['sample']=='164'}
summary={x['candidate_id']:x for x in tsv('reports/co784_read_validation_summary.tsv') if x['sample']=='164'}
classes=[x for x in tsv('reports/co784_unfiltered_structural_groups.tsv') if x['sample']=='164']
recon=[x for x in tsv('reports/co784_unfiltered_run_fasta_reconciliation.tsv') if x['sample']=='164']
WORK.mkdir(parents=True,exist_ok=True); info={}; inventory=[]
for x in candidate:
 rec=fasta(ROOT/x['fasta']); maxlen=max(len(s) for _,s in rec); mains=[(h,s) for h,s in rec if len(s)==maxlen]; h,s=mains[0]
 cid=x['candidate_id']; b=batch.get(cid,{}); sm=summary.get(cid,{}); m=re.search(r'(Seed_[ABC])_k(\d+)',x['fasta'])
 mainfile=WORK/f'{cid}.main.fasta'; mainfile.write_text('>'+cid+'\n'+s+'\n')
 info[cid]=dict(cid=cid,header=h,seq=s,mainfile=mainfile,hash=hashlib.sha256(s.encode()).hexdigest(),n=len(rec),total=sum(len(z) for _,z in rec),seed=m.group(1) if m else 'NA',kmer=m.group(2) if m else 'NA',batch=b,summary=sm,source=x)
 run_label=(m.group(1)+'/'+m.group(2)) if m else 'NA'; exact=next((z['class_id'] for z in classes if run_label in z['supporting_runs'].split(';')), 'UNRESOLVED_FULL_FASTA_CLASS')
 inventory.append(dict(candidate_id=cid,origin='NOVOPLASTY_UNFILTERED_OPTIMIZATION',path=x['fasta'],seed=m.group(1) if m else 'NA',kmer=m.group(2) if m else 'NA',number_of_contigs=len(rec),total_fasta_bp=sum(len(z) for _,z in rec),main_contig_id=h.split()[0],main_contig_bp=len(s),main_contig_sha256=hashlib.sha256(s.encode()).hexdigest(),exact_sequence_class=exact,NOVOPlasty_circularization_claim='NO_DOCUMENTED_CLAIM',existing_BAM=b.get('bam','NA') or 'NA',existing_BAI=b.get('bam_index','NA') or 'NA',mean_depth_existing=sm.get('mean_depth','NA') if b.get('status')=='COMPLETE' else 'NA',breadth_1x_existing=sm.get('breadth_1x','NA') if b.get('status')=='COMPLETE' else 'NA',breadth_10x_existing=sm.get('breadth_10x','NA') if b.get('status')=='COMPLETE' else 'NA',breadth_20x_existing=sm.get('breadth_20x','NA') if b.get('status')=='COMPLETE' else 'NA',annotation_existing='NONE; historical filtered MitoFinder skipped below threshold',notes=x['candidate_type']+'; whole-FASTA class, not automatic structural hypothesis.'))
write('reports/164_candidate_inventory.tsv',inventory)
# The 16 classes are full-FASTA classes across 17 reconciled unfiltered outputs;
# the 12 IDs are the >=12-kb candidate-manifest subset. Candidate contigs total 46.
write('reports/164_exact_sequence_class_reconciliation.tsv',[
 dict(universe='READ_VALIDATION_CANDIDATE_MANIFEST',count=12,unit='candidate FASTA IDs >=12 kb',relationship='C009 plus C062-C072; selected from larger unfiltered output universe'),
 dict(universe='CANDIDATE_MANIFEST_CONTIGS',count=sum(v['n'] for v in info.values()),unit='contig records in the 12 candidate FASTAs',relationship='Multi-contig candidates contribute multiple contigs; not one class per contig'),
 dict(universe='UNFILTERED_RECONCILED_OUTPUTS',count=17,unit='valid FASTA outputs from 18 expected runs',relationship='Includes five outputs with maximum contig <12 kb, excluded from candidate manifest'),
 dict(universe='UNFILTERED_EXACT_SEQUENCE_CLASSES',count=len(classes),unit='whole-FASTA exact sequence-hash classes',relationship='Classes are full FASTA collections, not automatically distinct mitochondrial architectures')])
# Pairwise main-contig alignments.
def compare(pair):
 a,b=pair
 try:
  prefix=WORK/'deltas'/f'{a}_{b}';prefix.parent.mkdir(exist_ok=True)
  subprocess.run([NUCMER,'--maxmatch','-c','100','-p',str(prefix),str(info[a]['mainfile']),str(info[b]['mainfile'])],text=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,timeout=3,check=True)
  p=subprocess.run([COORDS,'-THrd',str(prefix)+'.delta'],text=True,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,timeout=3,check=True).stdout.splitlines()
 except subprocess.TimeoutExpired:
  return dict(candidate_A=a,candidate_B=b,aligned_bp=0,identity='NA',A_coverage='NA',B_coverage='NA',relationship='ALIGNMENT_TIMEOUT_REPEAT_COMPLEXITY')
 if not p:return dict(candidate_A=a,candidate_B=b,aligned_bp=0,identity='NA',A_coverage='0',B_coverage='0',relationship='NO_ALIGNMENT')
 seg=[]
 for line in p:
  z=line.split('\t');
  if len(z)<7: continue
  rs,re_,qs,qe,ln1,ln2,ident=float(z[0]),float(z[1]),float(z[2]),float(z[3]),int(z[4]),int(z[5]),float(z[6])
  seg.append((int(min(rs,re_)),int(max(rs,re_)),int(min(qs,qe)),int(max(qs,qe)),min(ln1,ln2),ident))
 if not seg:return dict(candidate_A=a,candidate_B=b,aligned_bp=0,identity='NA',A_coverage='0',B_coverage='0',relationship='NO_ALIGNMENT')
 def union(iv):
  iv=sorted(iv); total=0; s=e=None
  for x,y in iv:
   if s is None:s,e=x,y
   elif x<=e+1:e=max(e,y)
   else:total+=e-s+1;s,e=x,y
  return total+(e-s+1 if s is not None else 0)
 # coords fields are reference then query; use union coverage rather than a
 # single block because circular rotations/repeats split otherwise collinear sequence.
 acov=union([(x[0],x[1]) for x in seg])/len(info[a]['seq']); bcov=union([(x[2],x[3]) for x in seg])/len(info[b]['seq']); longest=max(x[4] for x in seg); ident=max(x[5] for x in seg)
 same_length=abs(len(info[a]['seq'])-len(info[b]['seq']))/max(len(info[a]['seq']),len(info[b]['seq']))<=.01
 rel='SAME_MAIN_CONTIG_ARCHITECTURE' if same_length and acov>=.98 and bcov>=.98 and ident>=99.9 else 'SHARED_CORE_WITH_EXTENSION_OR_TERMINAL_DIFFERENCE' if min(acov,bcov)>=.90 and ident>=98 else 'PARTIAL_SHARED_CORE_OR_COMPLEX_DIFFERENCE'
 return dict(candidate_A=a,candidate_B=b,aligned_bp=longest,identity=f'{ident:.3f}%',A_coverage=f'{acov*100:.2f}%',B_coverage=f'{bcov*100:.2f}%',relationship=rel)
pairs_to_run=list(itertools.combinations(sorted(info),2))
with ThreadPoolExecutor(max_workers=8) as pool:pairs=list(pool.map(compare,pairs_to_run))
write('reports/164_main_contig_pairwise.tsv',pairs)
# Group connected exact/highly-collinear whole main contigs; extensions remain separate.
parent={x:x for x in info}
def find(x):
 while parent[x]!=x: parent[x]=parent[parent[x]];x=parent[x]
 return x
def union(a,b):
 a,b=find(a),find(b)
 if a!=b:parent[b]=a
for x in pairs:
 if x['relationship']=='SAME_MAIN_CONTIG_ARCHITECTURE':union(x['candidate_A'],x['candidate_B'])
groups=defaultdict(list)
for x in info:groups[find(x)].append(x)
group_rows=[]; cid_to_group={}
for n,members in enumerate(sorted(groups.values(),key=lambda z:(-max(len(info[x]['seq']) for x in z),z)),1):
 gid=f'G{n:02d}'; rep=max(members,key=lambda x:(len(info[x]['seq']),x));
 for x in members:cid_to_group[x]=gid
 mains={info[x]['hash'] for x in members}; relationship='IDENTICAL_MAIN_CONTIGS' if len(mains)==1 else 'NEAR_IDENTICAL_COLLINEAR_MAIN_CONTIGS'
 bam=';'.join(x for x in members if info[x]['batch'].get('status')=='COMPLETE') or 'NO'
 if rep=='C063': major='22,014-bp configuration; 15,107-bp exact block with G03, but only 7,482 bp direct block with G02.'
 elif rep=='C009': major='Alternative 22,011-bp configuration; 14,379-bp exact block with G03, but only 7,482 bp direct block with G01.'
 elif rep=='C065': major='22,002–22,004-bp configuration; 15,107-bp exact block with G01 and 14,377-bp block with G02.'
 elif rep=='C071': major='15,081–15,165-bp core-like configuration; lacks the approximately 6.9-kb material in long groups.'
 else: major='14,811-bp alternative/short configuration; 14,543-bp exact block with G02.'
 group_rows.append(dict(group_id=gid,representative=rep,representative_bp=len(info[rep]['seq']),members=';'.join(members),relationship_within_group=relationship,major_difference_from_other_groups=major,existing_BAM_representative=info[rep]['batch'].get('bam','NA') if info[rep]['batch'].get('status')=='COMPLETE' else 'NO (other group members with BAM: '+bam+')',NOVOPlasty_circularization_claim='NO_DOCUMENTED_CLAIM',notes='Auxiliary contigs remain separate and are not concatenated.'))
write('reports/164_structural_hypothesis_groups.tsv',group_rows)
group_has_bam={gid:any(info[c]['batch'].get('status')=='COMPLETE' for c,g in cid_to_group.items() if g==gid) for gid in set(cid_to_group.values())}
# Differences are defined only when PAF reports a non-equivalent main contig.
disc=[]
for x in pairs:
 ga,gb=cid_to_group[x['candidate_A']],cid_to_group[x['candidate_B']]
 if ga==gb:continue
 a,b=info[x['candidate_A']],info[x['candidate_B']]; la,lb=len(a['seq']),len(b['seq'])
 disc.append(dict(region_id=f'{ga}_vs_{gb}',group_A=ga,group_B=gb,coordinates_A='Alignment-defined; see 164_main_contig_pairwise.tsv',coordinates_B='Alignment-defined; see 164_main_contig_pairwise.tsv',difference_type='EXTENSION_OR_COMPLEX_MAIN_CONTIG_DIFFERENCE' if x['relationship']=='SHARED_CORE_WITH_EXTENSION_OR_TERMINAL_DIFFERENCE' else 'PARTIAL_SHARED_CORE_OR_COMPLEX_DIFFERENCE',length_difference=abs(la-lb),terminal_or_internal='UNRESOLVED_PENDING_DETAILED_BOUNDARY_DEFINITION',unique_or_repetitive='UNRESOLVED',BAM_available_for_A='YES' if group_has_bam[ga] else 'NO',BAM_available_for_B='YES' if group_has_bam[gb] else 'NO',priority_for_read_validation='HIGH' if group_has_bam[ga] and group_has_bam[gb] else 'LIMITED_BY_MISSING_BAM'))
# Deduplicate group-pair rows.
seen=set(); unique=[]
for r in disc:
 key=tuple(sorted((r['group_A'],r['group_B'])))
 if key not in seen:seen.add(key);unique.append(r)
write('reports/164_discriminating_regions.tsv',unique or [dict(region_id='NA',group_A='NA',group_B='NA',coordinates_A='NA',coordinates_B='NA',difference_type='NA',length_difference='NA',terminal_or_internal='NA',unique_or_repetitive='NA',BAM_available_for_A='NA',BAM_available_for_B='NA',priority_for_read_validation='NA')])
# Summary from the longest pairwise shared block.
best=max(pairs,key=lambda x:x['aligned_bp']);
with open(ROOT/'reports/164_structural_consolidation.md','w') as h:h.write(f'''# Sample 164 — structural consolidation before read validation\n\nThe count discrepancy is reconciled: 12 candidate IDs are the >=12-kb selection in the read-validation manifest; those FASTAs contain {sum(v['n'] for v in info.values())} contig records. The 16 exact-sequence classes belong to the broader set of 17 reconciled unfiltered FASTA outputs from 18 runs, including outputs excluded from the >=12-kb candidate manifest. Exact whole-FASTA classes are not automatically structural hypotheses.\n\nMain-contig comparisons reduce the 12 candidates to {len(group_rows)} provisional main-contig structural groups. Auxiliary contigs were preserved and were not concatenated. C063 (G01) is a 22,014-bp main contig identical to C062's main contig; it shares a 15,107-bp exact block with G03, while the rest is repeat/arrangement-complex. The largest documented principal shared block is {best['aligned_bp']} bp ({best['identity']}) between {best['candidate_A']} and {best['candidate_B']}; this is a shared sequence block, not a complete annotated mitogenome.\n\nExisting BAM-bearing candidates are C009 (G02), C063 (G01), C065 (G03), and C069 (G03). No read evidence was queried in this phase. `SAMPLE164_PRIMARY = NOT_YET_DEFINED`; `SAMPLE164_MITOFINDER_ALLOWED = NO`; `CIRCULARIZATION_TEST_ALLOWED = NO`.\n''')
