#!/usr/bin/env python3
import csv,hashlib
from pathlib import Path
R=Path(__file__).resolve().parents[1]
rows=[]
for x in csv.DictReader(open(R/'reports/co784_read_validation_candidates.tsv'),delimiter='\t'):
 if x['sample']!='230':continue
 p=R/x['fasta']; rec=[];h=None;s=[]
 for z in p.read_text().splitlines():
  if z.startswith('>'):
   if h:rec.append((h,''.join(s)))
   h=z[1:];s=[]
  else:s.append(z.strip())
 if h:rec.append((h,''.join(s)))
 bam=R/f"pilot/Nyctimantis brunoi/read_validation/{x['candidate_id']}/{x['candidate_id']}.sorted.bam"
 rows.append(dict(candidate_id=x['candidate_id'],origin=x['group_or_run'],path=x['fasta'],total_fasta_bp=sum(map(lambda a:len(a[1]),rec)),number_of_contigs=len(rec),main_contig_bp=max(map(lambda a:len(a[1]),rec)),seed='NA',kmer='NA',circularization_claim='YES_filename' if 'Circularized' in x['fasta'] else 'NO',existing_BAM='YES' if bam.exists() else 'NO',existing_BAI='YES' if Path(str(bam)+'.bai').exists() else 'NO',mean_depth='NA',breadth_1x='NA',breadth_10x='NA',breadth_20x='NA',existing_annotation='NO',notes=x['candidate_type']))
f=['candidate_id','origin','path','total_fasta_bp','number_of_contigs','main_contig_bp','seed','kmer','circularization_claim','existing_BAM','existing_BAI','mean_depth','breadth_1x','breadth_10x','breadth_20x','existing_annotation','notes']
with open(R/'reports/230_candidate_inventory.tsv','w',newline='') as o:w=csv.DictWriter(o,fieldnames=f,delimiter='\t');w.writeheader();w.writerows(rows)
groups=[['CORE_16397','historical_MitoFinder_core','16397','historical','YES','YES','repeat architecture'],['INTERMEDIATE_17686','C044','17686','C044','YES','NO','relationship to core/Option1'],['EXTENDED_18776','historical_NOVOPlasty_Option1','18776','historical','NA','PARTIAL','repeat copy architecture']]
with open(R/'reports/230_structural_hypothesis_groups.tsv','w') as o:o.write('group_id\trepresentative\tlength\tmembers\tknown_structural_relationship\tread_validation_available\tannotation_available\tmajor_unresolved_question\n'+'\n'.join('\t'.join(x) for x in groups)+'\n')
with open(R/'reports/230_existing_evidence_summary.tsv','w') as o:o.write('item\tvalue\nHISTORICAL_CORE_CIRCULAR_JUNCTION\tNOT_SUPPORTED\nHISTORICAL_OPTION1_CIRCULAR_JUNCTION\tNOT_SUPPORTED\nNOVOPLASTY_CIRCULARIZATION_CLAIMS_230\t0\nHISTORICAL_GENE_COMPLEMENT\t37 genes (13 PCG, 22 tRNA, 2 rRNA)\n')
with open(R/'reports/230_curation_reconstruction.md','w') as o:o.write('# Sample 230 reconstruction\n\nExisting evidence only; no analysis run. Historical core 16,397 bp has complete 37-gene complement; Option1 18,776 bp is repetitive/noncoding-extended with unsupported circularization. C044 is the documented 17,686-bp unfiltered candidate.\n')
