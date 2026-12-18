#!/usr/bin/env python3
"""Circular-aware semiglobal filtered-to-unfiltered comparison, preserving bases."""
import csv,json,re,hashlib
from pathlib import Path
from Bio import SeqIO
import edlib
ROOT=Path(__file__).resolve().parents[1];WORK=ROOT/'working/342_structural_curation'
def write(p,rows):
 with open(p,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
decision=json.loads((WORK/'unfiltered_representative.json').read_text());inv=list(csv.DictReader(open(ROOT/'reports/342_candidate_inventory.tsv'),delimiter='\t'));rep=decision['primary'];primary=next(r for r in inv if r['candidate']==rep);s=str(SeqIO.read(primary['absolute_path'],'fasta').seq).upper();n=len(s)
paths=[('FILTERED_GO','pilot/CO784/Stereocyclops_incrassatus/getorganelle/filtered_run2/filtered_animal_mt.K105.scaffolds.graph1.1.path_sequence.fasta',13657),('FILTERED_NOVO','pilot/CO784/Stereocyclops_incrassatus/novoplasty/filtered_run1Contigs_1_CO784_342_filtered_longest.fasta',13138)]
rows=[];blocks=[]
for candidate,path,expected in paths:
 fa=ROOT/path;rr=list(SeqIO.parse(fa,'fasta'));assert len(rr)==1 and len(rr[0])==expected;q=str(rr[0].seq).upper()
 inv.append(dict(candidate=candidate,absolute_path=str(fa),bp=expected,contigs=len(rr),sequence_id=rr[0].id,seed='NA',kmer='NA',original_filename=fa.name,circularization_claim='NO',SHA256=hashlib.sha256(fa.read_bytes()).hexdigest(),N_count=q.count('N'),ambiguous_IUPAC_count=sum(x not in 'ACGT' for x in q),BAM='NA',BAI='NA',quickcheck='NOT_APPLICABLE'))
 best=None
 for orient,t in [('FORWARD',q),('REVERSE_COMPLEMENT',str(rr[0].seq.reverse_complement()).upper())]:
  z=edlib.align(t,s+s,mode='HW',task='path')
  if best is None or z['editDistance']<best['z']['editDistance']:best=dict(orientation=orient,z=z)
 z=best['z'];start,end=z['locations'][0];a=start;b=0;ops=[(int(x),o) for x,o in re.findall(r'(\d+)([=XID])',z['cigar'])]
 matches=sum(x for x,o in ops if o=='=');mismatches=sum(x for x,o in ops if o=='X');indels=sum(x for x,o in ops if o in 'ID');largest=max([x for x,o in ops if o in 'ID'] or [0])
 for length,op in ops:
  if op in 'ID' or op=='=' and length>=100:
   blocks.append(dict(candidate=candidate,operation=op,bp=length,unfiltered_start=a%n+1,unfiltered_end=(a+length-1)%n+1 if op!='I' else 'NA',filtered_oriented_start=b+1,filtered_oriented_end=b+length if op!='D' else 'NA',coordinates_note='1based; unfiltered wraps modulo16818; filtered coordinates after indicated orientation'))
  if op in '=XD':a+=length
  if op in '=XI':b+=length
 assert b==len(q)
 compatible=largest<=20 and z['editDistance']<=30 and end-start+1<=n
 relation='TRUNCATED_COMPATIBLE_STRUCTURE' if compatible else 'UNRESOLVED'
 row=dict(unfiltered=rep,filtered=candidate,bp_unfiltered=n,bp_filtered=len(q),best_orientation=best['orientation'],best_circular_offset=start%n,offset_definition='0based start in unfiltered matching oriented filtered; target seq+seq',aligned_bp=matches+mismatches,identity=100*matches/sum(x for x,o in ops),mismatches=mismatches,indel_bp=indels,largest_indel_bp=largest,unaligned_filtered_bp=sum(x for x,o in ops if o=='I'),unfiltered_interval_bp=end-start+1,nominal_additional_bp=n-len(q),relation=relation,filtered_core_contained='YES' if compatible else 'AMBIGUOUS',edit_distance=z['editDistance'],cigar=z['cigar'],notes='Full oriented filtered query aligned against doubled original unfiltered, allowing origin crossing; * if present treated as literal unknown/noncanonical, never replaced')
 rows.append(row);print(json.dumps(row),flush=True)
write(ROOT/'reports/342_candidate_inventory.tsv',inv);write(ROOT/'reports/342_unfiltered_vs_filtered.tsv',rows);write(WORK/'filtered_alignment_blocks.tsv',blocks)
if all(r['filtered_core_contained']=='YES' for r in rows):
 decision.update(filtered_relationships=rows,internal_architecture='RESOLVED',primary_selection_final='YES',reason='Equivalent long architecture; selected minimum-ambiguity representative. Both filtered sequences fit contiguous collinear subintervals after circular normalization, without an alternative internal connection.')
 (WORK/'decision.json').write_text(json.dumps(decision,indent=2))
else:raise RuntimeError('Filtered relationship requires localized competitive analysis; no circular test authorized before resolving it')
