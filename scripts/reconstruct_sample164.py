#!/usr/bin/env python3
"""Document-only reconstruction for sample 164 from existing manifests/reports."""
import csv, re
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def rows(path):
 with open(ROOT/path,newline='') as h:return list(csv.DictReader(h,delimiter='\t'))
def fasta_stats(rel):
 p=ROOT/rel; rec=[]; name=None; n=0
 for line in p.read_text().splitlines():
  if line.startswith('>'):
   if name is not None: rec.append((name,n))
   name=line[1:].strip(); n=0
  else:n+=len(line.strip())
 if name is not None:rec.append((name,n))
 return len(rec),sum(x[1] for x in rec),max((x[1] for x in rec),default=0)
def write(path,data):
 with open(ROOT/path,'w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
candidate=[x for x in rows('reports/co784_read_validation_candidates.tsv') if x['sample']=='164']
batch={x['candidate_id']:x for x in rows('reports/co784_read_validation_batch_audit.tsv') if x['sample']=='164'}
summary={x['candidate_id']:x for x in rows('reports/co784_read_validation_summary.tsv') if x['sample']=='164'}
inv=[]
for x in candidate:
 n,total,main=fasta_stats(x['fasta']); b=batch.get(x['candidate_id'],{}); s=summary.get(x['candidate_id'],{})
 m=re.search(r'(Seed_[ABC])_k(\d+)',x['fasta']); seed=m.group(1) if m else 'NA'; kmer=m.group(2) if m else 'NA'
 status=b.get('status','PENDING'); bam=b.get('bam','NA') or 'NA'; bai=b.get('bam_index','NA') or 'NA'
 inv.append(dict(candidate_id=x['candidate_id'],origin='NOVOPLASTY_UNFILTERED_OPTIMIZATION',path=x['fasta'],total_fasta_bp=total,number_of_contigs=n,main_contig_bp=main,seed=seed,kmer=kmer,circularization_claim='NO_DOCUMENTED_CLAIM',existing_BAM=bam,existing_BAI=bai,mapping_status=status,mean_depth=s.get('mean_depth','NA') if status=='COMPLETE' else 'NA',breadth_10x=s.get('breadth_10x','NA') if status=='COMPLETE' else 'NA',existing_annotation='NA; historical filtered MitoFinder skipped below threshold',notes=x['candidate_type']+'; no biological ranking inferred.'))
write('reports/164_candidate_inventory.tsv',inv)
sg=[x for x in rows('reports/co784_unfiltered_structural_groups.tsv') if x['sample']=='164']
groups=[]
for x in sg:
 groups.append(dict(group_id=x['class_id'],representative=x['representative_bp']+' bp '+x['supporting_runs'],length=x['representative_bp'],members=x['frequency']+' exact FASTA(s); '+x['supporting_runs'],known_structural_relationship='EXACT_SEQUENCE_HASH_CLASS_ONLY',read_validation_available='YES' if x['class_id']=='164_class_1' else 'MIXED_OR_NOT_DOCUMENTED',annotation_available='NO_DOCUMENTED_ANNOTATION',major_unresolved_question='Whether multi-contig/repeat-associated alternatives form a supported mitochondrial architecture.'))
write('reports/164_structural_hypothesis_groups.tsv',groups)
complete=[i for i in inv if i['mapping_status']=='COMPLETE']; pending=[i for i in inv if i['mapping_status']!='COMPLETE']
evidence=[
 dict(category='UNFILTERED_OPTIMIZATION',existing_evidence='18 runs; 17 reconciled valid FASTA outputs, 16 exact-sequence classes documented',interpretation='Existing inventory only; no structural ranking.'),
 dict(category='READ_VALIDATION',existing_evidence=f'{len(complete)} valid candidate BAM+BAI records ({", ".join(i["candidate_id"] for i in complete)}); {len(pending)} candidate records pending',interpretation='Existing mappings may be used in later curation; no remapping performed.'),
 dict(category='NOVOPLASTY_CIRCULARIZATION',existing_evidence='0 documented sample-164 claims in reports/co784_circularization_claims.tsv',interpretation='No circularity conclusion.'),
 dict(category='HISTORICAL_FILTERED_PIPELINE',existing_evidence='GetOrganelle technical output recorded; NOVOPlasty no valid candidate; MitoFinder SKIPPED_BELOW_THRESHOLD',interpretation='No historical complete mitochondrial annotation recovered.')]
write('reports/164_existing_evidence_summary.tsv',evidence)
with open(ROOT/'reports/164_curation_reconstruction.md','w') as h:h.write(f'''# Sample 164 — curation reconstruction\n\nSample 164 is *Chiasmocleis schubarti*. This is a documentary reconstruction only: no assembly, mapping, MitoFinder or structural test was performed.\n\nThe current read-validation candidate manifest has {len(inv)} records: one exact-equivalence representative (C009) and 11 multi-contig candidates from the unfiltered NOVOPlasty optimization. The broader unfiltered audit documents 18 runs, 17 reconciled valid FASTA outputs and 16 exact sequence-hash classes. These are candidate/equivalence records, not biological architectures.\n\nExisting valid BAM+BAI files are documented for {', '.join(i['candidate_id'] for i in complete)}. The remaining manifest candidates are pending. No sample-164 NOVOPlasty circularization claim is documented. Historical filtered MitoFinder was skipped because no candidate >=12 kb was available in that pipeline.\n\n`SAMPLE164_PRIMARY = NOT_YET_DEFINED`\n`SAMPLE164_MITOFINDER_ALLOWED = NO`\n\nNext work, if authorized, is a scoped structural-evidence plan based on these preserved candidates and BAMs; no action is initiated here.\n''')
