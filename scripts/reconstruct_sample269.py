#!/usr/bin/env python3
"""Documentary-only reconstruction for sample 269, Chiasmocleis gnoma.

Reads only existing manifests, reports, logs/paths and FASTA metadata.  It does
not calculate new sequence relationships, run an aligner, inspect BAM content,
or invoke any bioinformatic analysis tool.
"""
import csv, hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def tab(path):
 with (ROOT/path).open(newline='') as h:return list(csv.DictReader(h,delimiter='\t'))
def fasta_stats(path):
 rec=[];h=None;s=[]
 for line in path.read_text().splitlines():
  if line.startswith('>'):
   if h is not None:rec.append((h,''.join(s)))
   h=line[1:].strip();s=[]
  else:s.append(line.strip())
 if h is not None:rec.append((h,''.join(s)))
 mh,ms=max(rec,key=lambda x:len(x[1])); return len(rec),sum(len(x[1]) for x in rec),mh.split()[0],len(ms),hashlib.sha256(path.read_bytes()).hexdigest()
def write(path,rows):
 with (ROOT/path).open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
recon=[x for x in tab('reports/co784_unfiltered_run_fasta_reconciliation.tsv') if x['sample']=='269']
classes=[x for x in tab('reports/co784_unfiltered_structural_groups.tsv') if x['sample']=='269']
groups=[x for x in tab('reports/co784_unfiltered_structural_groups_equivalence.tsv') if x['sample']=='269']
mapped=[x for x in tab('reports/co784_read_validation_candidates.tsv') if x['sample']=='269']
summary={x['candidate_id']:x for x in tab('reports/co784_read_validation_summary.tsv') if x['sample']=='269'}
batch={x['candidate_id']:x for x in tab('reports/co784_read_validation_batch_audit.tsv') if x['sample']=='269'}
circs=[x for x in tab('reports/co784_circularization_claims.tsv') if x['sample']=='269']
opt=[x for x in tab('reports/co784_novoplasty_optimization.tsv') if x['sample']=='269']
run_to_class={}
for c in classes:
 for run in c['supporting_runs'].split(';'):run_to_class[run]=c['class_id']
run_to_group={}
for g in groups:
 for run in g['members_seed_kmer'].split(';'):run_to_group[run]=g['structural_group_id']
path_to_candidate={x['fasta']:x['candidate_id'] for x in mapped}
rows=[]
for x in recon:
 if x['final_run_class']!='COMPLETE_VALID_OUTPUT':continue
 p=ROOT/x['matched_fasta']; n,total,mh,ml,sha=fasta_stats(p); run=x['seed_id']+'/'+x['kmer']; cid=path_to_candidate.get(x['matched_fasta'],'UF_'+x['seed_id']+'_k'+x['kmer'])
 sm=summary.get(cid,{}); ba=batch.get(cid,{})
 rows.append(dict(candidate_id=cid,origin='NOVOPLASTY_UNFILTERED_OPTIMIZATION',path=x['matched_fasta'],seed=x['seed_id'],kmer=x['kmer'],number_of_contigs=n,total_fasta_bp=total,main_contig_id=mh,main_contig_bp=ml,SHA256=sha,exact_sequence_class=run_to_class.get(run,'NA'),documented_structural_group=run_to_group.get(run,'UNRESOLVED'),NOVOPlasty_circularization_claim='YES_FILENAME_CLAIM',existing_BAM=ba.get('bam','NA') or 'NA',existing_BAI=ba.get('bam_index','NA') or 'NA',mean_depth=sm.get('mean_depth','NA'),breadth_1x=sm.get('breadth_1x','NA'),breadth_10x=sm.get('breadth_10x','NA'),breadth_20x=sm.get('breadth_20x','NA'),historical_annotation='NONE; no unfiltered MitoFinder documented',notes='Reconciled valid unfiltered run. Filename circularization claim requires a separate junction test; it is not validation.'))
# Existing filtered historical candidates, reported once each rather than all
# duplicate internal GetOrganelle/optimization representations.
historical=[
 ('HIST_GETORG_FILTERED_RUN2','GETORGANELLE_FILTERED_HISTORICAL','pilot/CO784/Chiasmocleis_gnoma/getorganelle/filtered_run2/filtered_animal_mt.K105.scaffolds.graph1.1.path_sequence.fasta','NA','105','NO_DOCUMENTED_CLAIM','Historical fragmented output; 2 scaffolds, no MitoFinder candidate.'),
 ('HIST_NOVO_FILTERED_RUN1','NOVOPLASTY_FILTERED_HISTORICAL','pilot/CO784/Chiasmocleis_gnoma/novoplasty/filtered_run1Contigs_1_CO784_269_filtered.fasta','NA','NA','NO_DOCUMENTED_CLAIM','Historical 10,650-bp single-contig output; MitoFinder skipped below threshold.')]
for cid,origin,rel,seed,kmer,circ,note in historical:
 p=ROOT/rel;n,total,mh,ml,sha=fasta_stats(p)
 rows.append(dict(candidate_id=cid,origin=origin,path=rel,seed=seed,kmer=kmer,number_of_contigs=n,total_fasta_bp=total,main_contig_id=mh,main_contig_bp=ml,SHA256=sha,exact_sequence_class='NOT_AUDITED_IN_UNFILTERED_CLASS_UNIVERSE',documented_structural_group='HISTORICAL_SHORT_CANDIDATE',NOVOPlasty_circularization_claim=circ,existing_BAM='NA',existing_BAI='NA',mean_depth='NA',breadth_1x='NA',breadth_10x='NA',breadth_20x='NA',historical_annotation='SKIPPED_BELOW_THRESHOLD' if 'NOVO' in cid else 'NONE',notes=note))
# Retain filtered optimization candidate outputs as individually documented
# historical candidates, without inferring sequence equivalence.
for x in opt:
 if x['run_status']!='COMPLETE_VALID_OUTPUT' or not x['output_fasta']:continue
 p=Path(x['output_fasta']);n,total,mh,ml,sha=fasta_stats(p)
 rows.append(dict(candidate_id='HOPT_'+x['seed_id']+'_k'+x['kmer'],origin='NOVOPLASTY_FILTERED_OPTIMIZATION_HISTORICAL',path=str(p.relative_to(ROOT)),seed=x['seed_id'],kmer=x['kmer'],number_of_contigs=n,total_fasta_bp=total,main_contig_id=mh,main_contig_bp=ml,SHA256=sha,exact_sequence_class='NOT_AUDITED',documented_structural_group='NOT_EVALUATED',NOVOPlasty_circularization_claim=x['circularized'],existing_BAM='NA',existing_BAI='NA',mean_depth='NA',breadth_1x='NA',breadth_10x='NA',breadth_20x='NA',historical_annotation='NONE; below 12 kb',notes='Historical filtered optimization output; no biological ranking.'))
write('reports/269_candidate_inventory.tsv',rows)
evidence=[
 dict(category='UNFILTERED_LONG_CANDIDATES',value='16 valid single-contig FASTAs; all 16,908 bp; 15 exact whole-FASTA sequence classes; 3 documented structural-equivalence groups',source='co784_unfiltered_audit_summary.tsv; co784_unfiltered_structural_groups.tsv; co784_unfiltered_structural_groups_equivalence.tsv',interpretation='Classes/groups are documentary only; no candidate selected.'),
 dict(category='MAPPED_REPRESENTATIVES',value='C010, C011, C012 each COMPLETE with BAM+BAI; mean depth 99.049/99.042/99.042; breadth10x 1.0; zero coverage 0',source='co784_read_validation_summary.tsv; co784_read_validation_batch_audit.tsv',interpretation='Global metrics only; no discriminating-region or junction analysis done.'),
 dict(category='CIRCULARIZATION_CLAIMS',value='16 filename-based unfiltered NOVOPlasty claims; 3 representative candidate IDs C010–C012 in circularization-claim manifest',source='co784_unfiltered_audit_summary.tsv; co784_circularization_claims.tsv',interpretation='Claims require junction testing and do not establish circularity.'),
 dict(category='HISTORICAL_FILTERED_CANDIDATES',value='GetOrganelle filtered_run2: 2 scaffolds (10,380 and 3,759 bp); NOVOPlasty filtered_run1: 10,650 bp; filtered optimization outputs range 4,478–10,650 bp',source='co784_validated_pipeline.tsv; co784_novoplasty_optimization.tsv',interpretation='All historical filtered candidates are shorter than 12 kb; no MitoFinder annotation was completed.'),
 dict(category='HISTORICAL_MITOFINDER',value='SKIPPED_BELOW_THRESHOLD for historical filtered candidate',source='co784_validated_pipeline.tsv',interpretation='No historical complete annotation.'),
 dict(category='PREVIOUS_REFERENCES',value='NC_045110.1 Microhyla fissipes (complete) used for filtering; MG020774.1 Chiasmocleis ventrimaculata (partial) documented as MitoFinder reference',source='references/references.tsv',interpretation='No annotation run is initiated by this reconstruction.'),
 dict(category='PRIMARY_OR_ALTERNATIVE_DECISION',value='No validated PRIMARY or ALTERNATIVE. C010 is only a provisional metric-based placeholder.',source='co784_candidate_scientific_ranking.tsv; co784_candidates_ready_for_mitofinder.tsv',interpretation='SAMPLE269_PRIMARY remains NOT_YET_DEFINED.')]
write('reports/269_existing_evidence_summary.tsv',evidence)
with (ROOT/'reports/269_curation_reconstruction.md').open('w') as h:h.write('''# Sample 269 — documentary reconstruction

Scope is exclusively *Chiasmocleis gnoma* sample 269. This reconstruction reads existing manifests, historical output inventories, reports and file metadata; it does not run assembly, mapping, annotation, structural alignment, QNAME/junction analysis or circularization testing.

The next pending sample was determined from the project manifest after closed samples 79, 211, 230 and 164. The unfiltered NOVOPlasty record contains 18 expected runs, 16 valid single-contig FASTAs (all 16,908 bp) and two confirmed no-FASTA runs. The 16 FASTAs form 15 exact whole-FASTA sequence classes and are reduced in existing documentation to three structural-equivalence groups: `269_struct_1` (10 seed/k-mer members), `269_struct_2` (five members), and singleton `269_struct_3`. This existing rotation/equivalence documentation is not a read-validation or circularity conclusion.

Three mapped representatives exist: C010 (`269_struct_1`, Seed_B/k21), C011 (`269_struct_2`, Seed_A/k21), and C012 (`269_struct_3`, Seed_A/k33). Each has a preserved BAM/BAI and complete global mapping metrics; C010's historical rank is a provisional global-metric placeholder only. Sixteen unfiltered output filenames claim circularization, but no claim has been tested by an END→START junction assay.

Historical filtered candidates are fragmented GetOrganelle scaffolds (10,380 and 3,759 bp) and a 10,650-bp NOVOPlasty contig, with additional filtered optimization outputs no longer than 10,650 bp. The historical MitoFinder status is `SKIPPED_BELOW_THRESHOLD`; no historical complete annotation or validated primary exists. Prior references are NC_045110.1 (*Microhyla fissipes*, complete) for filtering and MG020774.1 (*Chiasmocleis ventrimaculata*, partial) as the documented MitoFinder reference. Neither is invoked here.

`SAMPLE269_PRIMARY = NOT_YET_DEFINED`. The next decision should be whether to authorize structural consolidation of the three existing long groups and targeted existing-BAM validation of their documented differences/filename circularization claims. No such analysis was started in this reconstruction.
''')
if __name__=='__main__': pass
