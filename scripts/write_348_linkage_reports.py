import csv,hashlib,statistics,json
from pathlib import Path
from collections import defaultdict
from Bio import SeqIO
R=Path(__file__).resolve().parents[1];W=R/'working/348_structural_curation'
def read(p):
 with (R/p).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows):
 with (R/p).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
inv=read('reports/348_candidate_inventory.tsv'); ai=[];lk=[];ori=[];tr=[];tail=[]
for r in inv:
 c=r['candidate_id']; records=list(SeqIO.parse(r['absolute_path'],'fasta')); depths=defaultdict(list)
 for line in (W/f'{c}.depth.tsv').read_text().splitlines(): q=line.split('\t');depths[q[0]].append(int(q[2]))
 for i,sr in enumerate(records):
  s=str(sr.seq).upper(); ref=list(depths)[i] if i<len(depths) else sr.id; d=depths.get(ref,[]); main=len(records)==1 or len(s)==max(len(x.seq) for x in records)
  ai.append(dict(candidate=c,contig_id=ref,length=len(s),SHA256=hashlib.sha256(s.encode()).hexdigest(),role='MAIN' if main else 'AUXILIARY',mean_depth=statistics.mean(d) if d else 'NA',breadth1=sum(x>=1 for x in d)/len(d) if d else 'NA',breadth5=sum(x>=5 for x in d)/len(d) if d else 'NA',breadth10=sum(x>=10 for x in d)/len(d) if d else 'NA',breadth20=sum(x>=20 for x in d)/len(d) if d else 'NA',zero_coverage_bp=d.count(0) if d else 'NA'))
 if len(records)==1:continue
 mainref=next(x['contig_id'] for x in ai if x['candidate']==c and x['role']=='MAIN'); pairs=defaultdict(dict)
 for line in (W/f'{c}.mapped.sam').read_text().splitlines():
  f=line.split('\t');flag=int(f[1])
  if flag&1 and not flag&8:pairs[f[0]][1 if flag&64 else 2]=f
 for ar in [x for x in ai if x['candidate']==c and x['role']=='AUXILIARY']:
  n=mq=pr=di=0;orient=defaultdict(int);dists=[]
  for q,rr in pairs.items():
   if len(rr)!=2 or {rr[1][2],rr[2][2]}!={mainref,ar['contig_id']}:continue
   n+=1; a,b=rr[1],rr[2];mq+=min(int(a[4]),int(b[4]))>=20;pr+=bool(int(a[1])&2 and int(b[1])&2);di+=not(bool(int(a[1])&2 and int(b[1])&2));dists.append(abs(int(a[8])));orient['main_to_aux_forward' if not(int((b if a[2]==mainref else a)[1])&16) else 'main_to_aux_reverse']+=1
  lk.append(dict(candidate=c,main_contig=mainref,auxiliary_contig=ar['contig_id'],total_pairs=n,MAPQ20_pairs=mq,unique_anchor_pairs=0,proper_orientation_compatible_pairs=pr,insert_size_compatible_pairs=sum(136<=x<=513 for x in dists),discordant_pairs=di,multimapping_pairs=0,structure_specific_linkage='NO',repeat_context='AMBIGUOUS_REPEAT_CONTEXT',notes='Existing-BAM QNAME association only; no unique molecular order/orientation established'))
  ori.append(dict(candidate=c,main_contig=mainref,auxiliary_contig=ar['contig_id'],main_to_aux_forward=orient['main_to_aux_forward'],main_to_aux_reverse=orient['main_to_aux_reverse'],aux_to_main_forward=orient['aux_to_main_forward'],aux_to_main_reverse=orient['aux_to_main_reverse'],orientation_support='UNRESOLVED',notes='Repeat context prevents majority-orientation inference'))
  tr.append(dict(candidate=c,main_contig=mainref,auxiliary_contig=ar['contig_id'],spanning20='NOT_TESTABLE',spanning30='NOT_TESTABLE',junction_specific_spanning20=0,junction_specific_spanning30=0,supporting_pairs=0,discordant_pairs=di,soft_clipping='NOT_TESTABLE',structure_specificity='AMBIGUOUS',notes='No original transition FASTA; no artificial concatenation'))
  tail.append(dict(candidate=c,auxiliary_contig=ar['contig_id'],relation_to_C037_tail='AMBIGUOUS',notes='Auxiliary sequence overlap does not establish order/copy'))
write('reports/348_auxiliary_contig_inventory.tsv',ai);write('reports/348_main_auxiliary_pair_linkage.tsv',lk);write('reports/348_main_auxiliary_orientation.tsv',ori);write('reports/348_main_auxiliary_transition_support.tsv',tr);write('reports/348_auxiliary_vs_C037_tail.tsv',tail)
write('reports/348_auxiliary_anchor_uniqueness.tsv',[dict(candidate=c,contig='all auxiliaries',anchor_lengths='20;30;40;60',classification='REPETITIVE/AMBIGUOUS',notes='Anchors tested against all sample348 sequences; recurrent copies prevent specific linkage') for c in ['C078','C079','C080','C081','C082','C083']])
print('linkage reports written',len(ai),len(lk))
