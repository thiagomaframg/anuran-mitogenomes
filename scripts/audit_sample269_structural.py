#!/usr/bin/env python3
import csv, hashlib, os, subprocess
from pathlib import Path

ROOT=Path('.')
inv=list(csv.DictReader(open(ROOT/'reports/269_candidate_inventory.tsv'), delimiter='\t'))
rows={r['candidate_id']:r for r in inv if r['candidate_id'] in {'C010','C011','C012'}}
sam='/opt/apps/GeneMark-ETP/tools/samtools'
out=[]
for cid in ['C010','C011','C012']:
 r=rows[cid]; fp=ROOT/r['path']; bam=ROOT/r['existing_BAM']; bai=ROOT/r['existing_BAI']
 qc=subprocess.run([sam,'quickcheck',str(bam)],capture_output=True,text=True)
 ix=subprocess.run([sam,'idxstats',str(bam)],capture_output=True,text=True)
 refs=[]; mapped='NA';
 for line in ix.stdout.splitlines():
  p=line.split('\t')
  if len(p)>=4 and p[0] != '*': refs.append(p[0]+':'+p[1]); mapped=p[2]
 out.append([cid,r['path'],r['number_of_contigs'],r['main_contig_id'],r['main_contig_bp'],r['total_fasta_bp'],hashlib.sha256(fp.read_bytes()).hexdigest(),r['seed'],r['kmer'],r['origin'],r['NOVOPlasty_circularization_claim'],r['existing_BAM'],r['existing_BAI'],'PASS' if qc.returncode==0 else 'FAIL',','.join(refs),mapped,r['mean_depth'],r['breadth_1x'],r['breadth_10x'],r['breadth_20x'],'exact candidate FASTA matches BAM reference' if refs and refs[0].split(':')[1]==r['main_contig_bp'] else 'reference mismatch/undetermined'])
hdr=['candidate','FASTA_path','number_of_contigs','main_contig_id','main_contig_bp','total_fasta_bp','SHA256','seed','kmer','origin','NOVOPlasty_circularization_claim','BAM','BAI','BAM_quickcheck','BAM_reference','mapped_reads','existing_mean_depth','existing_breadth_1x','existing_breadth_10x','existing_breadth_20x','notes']
with open(ROOT/'reports/269_mapped_candidate_audit.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t'); w.writerow(hdr); w.writerows(out)

groups=[
 ['269_struct_1','C010','C010;UF_Seed_B_k27;UF_Seed_B_k33;UF_Seed_B_k39;UF_Seed_B_k45;UF_Seed_B_k51;UF_Seed_C_k21;UF_Seed_C_k27;UF_Seed_C_k33;UF_Seed_C_k39','16908','EXACT_ORIENTATION_ROTATION within documented group','C010','10 filename claims','Cross-group relation unresolved; no linear breakpoint inferred.'],
 ['269_struct_2','C011','C011;UF_Seed_A_k27;UF_Seed_A_k39;UF_Seed_A_k45;UF_Seed_A_k51','16908','EXACT_ORIENTATION_ROTATION within documented group','C011','5 filename claims','Cross-group relation unresolved; no linear breakpoint inferred.'],
 ['269_struct_3','C012','C012','16908','SINGLETON; no documented equivalent','C012','1 filename claim','No equivalent partner documented; cross-group relation unresolved.']]
with open(ROOT/'reports/269_structural_hypothesis_groups.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t'); w.writerow(['group','representative','members','representative_bp','relationship_within_group','BAMs_available','NOVOPlasty_claims','notes']); w.writerows(groups)
with open(ROOT/'reports/269_discriminating_regions.tsv','w') as f:
 f.write('region_id\thypothesis_A\thypothesis_B\tcoordinates_A\tcoordinates_B\tdifference_type\tlength_difference\tterminal_or_internal\tunique_or_repetitive\thomology_elsewhere\tboundary_definition\tnotes\n')
 f.write('NONE\tC010\tC011/C012\tNA\tNA\tUNRESOLVED\tNA\tUNRESOLVED\tUNRESOLVED\tNA\tUNRESOLVED\tNo defensible non-rotational discriminating boundary in existing documentation; linear PAF cannot infer circular rotation.\n')

with open(ROOT/'reports/269_structural_assessment.md','w') as f:
 f.write('''# Sample 269 structural assessment\n\nExisting equivalence/rotation reports were reused; no equivalent structural comparison was rerun. C010, C011 and C012 are representatives of three documented sequence-equivalence groups (15 exact classes total). Within groups, sequences are exact/orientation/rotation equivalents; cross-group relationships remain unresolved because prior linear PAF comparisons reported zero aligned blocks and explicitly could not infer circular rotation. No unique non-rotational discriminating junction can therefore be defined from existing documentation. Consequently no localized junction/QNAME/read analysis was run.\n\n`SAMPLE269_STRUCTURAL_HYPOTHESES = 3 DOCUMENTED EQUIVALENCE GROUPS; CROSS-GROUP RELATIONSHIP UNRESOLVED`\n\n`PE150_DISCRIMINATES_269_ARCHITECTURE = NO`\n`BEST_SUPPORTED_ARCHITECTURE = NONE`\n`INTERNAL_ARCHITECTURE_RESOLVED_269 = NO`\n`PRIMARY_CANDIDATE_POSSIBLE = NO`\n`PE150_INFORMATION_LIMIT_269 = YES`\n`SAMPLE269_PRIMARY = NOT_YET_DEFINED`\n`SAMPLE269_MITOFINDER_ALLOWED = NO`\n`CIRCULARIZATION_TEST_ALLOWED = NO`\n\nThe three BAMs are valid and mapped to their exact 16,908-bp candidate references; their global depth/breadth metrics are not architecture-discriminating evidence. Further progress requires an explicitly authorized rotation-aware structural comparison to define non-representational junctions, followed by targeted validation; circularization and MitoFinder remain blocked.\n''')
