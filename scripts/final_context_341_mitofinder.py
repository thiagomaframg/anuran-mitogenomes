#!/usr/bin/env python3
"""Final representation audit; all native/raw gene coordinates remain untouched."""
import csv,json,hashlib
from pathlib import Path
from Bio import SeqIO
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'working/341_mitofinder_C033/run1'
def read(p):return list(csv.DictReader(open(p),delimiter='\t'))
def write(p,rows):
 with open(p,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
result=json.loads((OUT/'assessment_results.json').read_text());meta=json.loads((OUT/'execution.json').read_text());seq=SeqIO.read(meta['FASTA_path'],'fasta').seq
gb=SeqIO.read(result['final_GenBank_path'],'genbank');assert len(gb)==16797 and str(gb.seq).upper()==str(seq).upper()
digest=hashlib.sha256(str(seq).upper().encode()).hexdigest();assert digest==hashlib.sha256(str(gb.seq).upper().encode()).hexdigest()
features=read(ROOT/'reports/341_mitofinder_gene_content.tsv');pcgs=[f for f in features if f['feature_type']=='PCG']
native={f.qualifiers['gene'][0]:(int(f.location.start)+1,int(f.location.end),f.location.strand) for f in gb.features if f.type=='CDS'}
assert all(native[f['gene']]==(int(f['start']),int(f['end']),1 if f['strand']=='+' else -1) for f in pcgs)
assert len([f for f in gb.features if f.type=='CDS'])==13 and len([f for f in gb.features if f.type=='rRNA'])==2 and len([f for f in gb.features if f.type=='tRNA'])==22
atp=next(f for f in pcgs if f['gene']=='ATP8');assert int(atp['end'])==16797
# Sequence-only diagnostic follows the independently supported circular adjacency;
# it neither rewrites ATP8 coordinates nor installs a new feature.
dna=seq[int(atp['start'])-1:]+seq[:300];protein=str(dna[:len(dna)//3*3].translate(table=2));firststop=protein.find('*');assert firststop>=0
ref=SeqIO.read(meta['reference']['path'],'genbank');refatp=next(f for f in ref.features if f.type=='CDS' and f.qualifiers.get('gene')==['ATP8'])
diagnostic=dict(gene='ATP8',native_raw_start=atp['start'],native_raw_end=atp['end'],native_raw_bp=atp['length'],circular_diagnostic_first_inframe_stop_aa_index=firststop,circular_diagnostic_ORF_bp_including_stop=(firststop+1)*3,circular_diagnostic_amino_acids=firststop,reference_ATP8_translation_aa=len(refatp.qualifiers.get('translation',[''])[0]),feature_coordinates_changed='NO',interpretation='Origin-crossing sequence-only ORF diagnostic; not a finalized joined functional annotation')
write(OUT/'ATP8_origin_representation_audit.tsv',[diagnostic])
atp['annotation_status']='RECOVERED_PARTIAL_AT_LINEAR_END'
atp['notes']+=f'; Native ATP8 feature is {atp["length"]} bp and ends at origin; conceptual circular diagnostic finds {firststop} amino acids before first in-frame stop ({(firststop+1)*3} bp incl stop). Not installed as a joined feature; original bounds unchanged.'
write(ROOT/'reports/341_mitofinder_gene_content.tsv',features)
gaps=read(OUT/'noncoding_intervals.tsv')
for gap in gaps:
 if int(gap['start'])>16797:gap['start']='1';gap['wraps_origin']='NO';gap['notes']='Raw unannotated origin-adjacent interval; ATP8 continuation diagnostic indicates coding context, not demonstrated noncoding sequence'
 else:gap['notes']='Unannotated at raw feature bounds; not automatically functional control region'
write(OUT/'noncoding_intervals.tsv',gaps)
audit=read(ROOT/'reports/341_mitofinder_reference_audit.tsv')
for row in audit:
 row.update(bp=row['sequence_bp'],sequence_length=row['sequence_bp'],LOCUS_present=row['LOCUS'],FEATURES_present=row['FEATURES'],ORIGIN_present=row['ORIGIN'],gene_features_present='YES' if int(row['CDS_features'])+int(row['RNA_features'])>0 else 'NO',GenBank_parse_status='PASS' if row['parseable']=='YES' else 'FAIL')
write(ROOT/'reports/341_mitofinder_reference_audit.tsv',audit)
result.update(ATP8_representation='Native partial linear-end feature; conceptual circular ORF diagnostic supports sequence continuation, coordinates unmodified',final_GenBank_sequence_sha256=digest,final_GenBank_PCG_coordinates_match_raw='YES',canonical_gene_complement='COMPLETE_37',gene_complement_interpretation='COMPLETE CANONICAL MITOCHONDRIAL GENE COMPLEMENT DIRECTLY RECOVERED; raw CDS termini and origin-split ATP8 representation retain annotation limitations')
write(ROOT/'reports/341_mitofinder_execution.tsv',[result]);(OUT/'assessment_results.json').write_text(json.dumps(result,indent=2))
md=ROOT/'reports/341_mitofinder_assessment.md';text=md.read_text()
text+='''

## Final sequence, coordinate and linear-origin audit
Recovered native GenBank has 13 CDS, 2 rRNAs and 22 tRNAs (74 gene/feature entries total, not 74 biological genes). Its 16,797 bp are identical to original C033; all native CDS coordinates and strands equal the raw GFF. Successful explicit-Python2 sorting generated GFF/TBL in a separate recovery directory. No raw coordinates were modified.
ATP8 is a native 84-bp feature at 16,714–16,797: partial at the chosen linear endpoint. A sequence-only conceptual translation following the independently supported END→START adjacency reaches the first in-frame stop after 54 amino acids (165 bp including stop). This supports continuation of ATP8 sequence across the origin but was NOT converted into new coordinates or a joined GenBank feature. The current formal ATP8 representation remains partial. The origin-adjacent raw-unannotated interval 1–71 therefore must not be called noncoding; interval documentation was corrected to mark potential ATP8 coding continuation, not to edit a biological feature. The largest unannotated internal interval remains 7,333–8,744 (1,412 bp), possible noncoding/control-region context rather than a confirmed functional control region.
The 37 canonical gene identities are directly recovered; fully refined PCG termini are not claimed. No incomplete T/TA stop is included within the current raw boundaries. Six calls lack terminal stops at raw bounds (ATP6, COX3, ND3, ND4, ND1, ATP8); none has an internal stop. This limitation does not automatically indicate absent genes or sequence error. Full 37-gene identity/order AND strands were compared to every circular rotation of the annotated NC_045110.1 reference and match; `gene_order_audit.tsv` preserves both lists.
'''
md.write_text(text);assert hashlib.sha256(Path(meta['FASTA_path']).read_bytes()).hexdigest()==meta['SHA256']
print(json.dumps(diagnostic));print('GENBANK_SEQUENCE_AND_CDS_COORDINATES_MATCH = YES')
