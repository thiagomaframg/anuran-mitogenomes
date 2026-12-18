#!/usr/bin/env python3
import csv,hashlib,glob
from pathlib import Path
R=Path('.')
rows=[]
for r in csv.DictReader(open(R/'reports/co784_unfiltered_run_fasta_reconciliation.tsv'),delimiter='\t'):
 if r['sample']=='322' and r.get('matched_fasta','') and Path(r['matched_fasta']).exists():
  p=Path(r['matched_fasta']); seq=''.join(x.strip() for x in open(p) if not x.startswith('>')); rows.append(['322','UF_'+r['seed_id']+'_'+r['kmer'],'UNFILTERED',r['seed_id'],r['kmer'],len(seq),int(r['sequence_count']),r['circularization_claimed'],str(p),hashlib.sha256(p.read_bytes()).hexdigest()])
for cid,p in [('FILTERED_NOVOPLASTY','pilot/CO784/Thoropa_miliaris/novoplasty/filtered_run1Contigs_1_CO784_322_filtered.fasta'),('FILTERED_GETORGANELLE','pilot/CO784/Thoropa_miliaris/getorganelle/filtered_run2/filtered_animal_mt.K105.scaffolds.graph1.1.path_sequence.fasta')]:
 q=R/p
 if q.exists():
  seqs=[]; s=''
  for x in open(q):
   if x.startswith('>'):
    if s: seqs.append(s);s=''
   else:s+=x.strip()
  if s:seqs.append(s)
  rows.append(['322',cid,'FILTERED','NA','NA',sum(map(len,seqs)),len(seqs),'NO',str(q),hashlib.sha256(q.read_bytes()).hexdigest()])
with open(R/'reports/322_candidate_inventory.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['sample','candidate_id','source','seed','kmer','bp','contigs','circularized_filename_claim','FASTA_path','SHA256']);w.writerows(rows)
with open(R/'reports/322_existing_evidence_summary.tsv','w') as f:
 f.write('evidence\tvalue\tsource\nUNFILTERED_CANDIDATES\t18 valid outputs; 6 documented structural groups; lengths 16945–16990\tco784_unfiltered_audit_summary.tsv\nFILTERED_CANDIDATES\tNOVOPlasty 16221 bp near-complete; GetOrganelle 15643 bp\tco784_assembly_optimization_summary.tsv\nBAMS\tC026-C031 existing mapped representatives\tco784_candidate_bam_manifest.tsv\nCIRCULARIZATION\tNo claims reported for sample322\tco784_assembly_optimization_summary.tsv\nREFERENCE\tOR416187.1 invalid/incomplete ORIGIN sequence; not used structurally\treferences documentation\n')
with open(R/'reports/322_curation_reconstruction.md','w') as f:
 f.write('# Sample 322 documentary reconstruction\n\n18 unfiltered FASTAs are documented, with six sequence groups (lengths 16,945–16,990 bp); prior linear pairwise comparisons explicitly could not infer circular rotations. Filtered NOVOPlasty is 16,221 bp (`NEAR-COMPLETE CANDIDATE`) and filtered GetOrganelle 15,643 bp. Existing BAMs are C026–C031; no remapping or structural validation was performed. OR416187.1 is not a valid complete sequence for structural use. MitoFinder, circularization and new analyses remain pending authorization.\n')
