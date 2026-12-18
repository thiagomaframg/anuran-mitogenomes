#!/usr/bin/env python3
"""Verify recovered coordinates, canonical anticodons and coding integrity."""
import csv,json,hashlib
from pathlib import Path
from collections import Counter
from Bio import SeqIO
from Bio.Seq import Seq
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'working/322_mitofinder_C028/run2'
meta=json.loads((OUT/'execution.json').read_text());original=SeqIO.read(meta['FASTA_path'],'fasta')
def write(p,rows):
 with open(p,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
features=list(csv.DictReader(open(ROOT/'reports/322_mitofinder_gene_content.tsv'),delimiter='\t'))
mitfi=next((OUT/'sample322_C028_gene_content').rglob('*.mitfi'))
calls=[x.split('\t') for x in mitfi.read_text().splitlines() if x and not x.startswith('#')]
assert len(calls)==22 and len(set((a[5],a[6]) for a in calls))==22
expected={'A','R','N','D','C','Q','E','G','H','I','L1','L2','K','M','F','P','S1','S2','T','W','Y','V'}
assert {a[6] for a in calls}==expected
gbs=list((OUT/'postprocessing_recovery2').glob('*.gb'));assert len(gbs)==1
record=SeqIO.read(gbs[0],'genbank');assert len(record)==16990 and str(record.seq).upper()==str(original.seq).upper()
rawset={(f['gene'],int(f['start']),int(f['end']),f['strand']) for f in features}
gbset={(f.qualifiers['gene'][0],int(f.location.start)+1,int(f.location.end),'+' if f.location.strand==1 else '-') for f in record.features}
assert rawset==gbset and len(rawset)==37
assert len(set(f['gene'] for f in features))==37
integrity=[]
for f in features:
 if f['feature_type']=='tRNA':
  match=[a for a in calls if int(a[1])==int(f['start']) and int(a[2])==int(f['end']) and a[8]==f['strand']];assert len(match)==1
  a=match[0];f['notes']+=f'; MiTFi AA={a[6]}; anticodon={a[5]}; score={a[3]}; Evalue={a[4]}; model={a[7]}'
 if f['feature_type']!='PCG':continue
 dna=original.seq[int(f['start'])-1:int(f['end'])]
 if f['strand']=='-':dna=dna.reverse_complement()
 protein=str(dna.translate(table=2));internal=protein[:-1].count('*');terminal=protein.endswith('*')
 notes='No internal stop; terminal stop present' if terminal and not internal else 'No internal stop; terminal stop not included at raw annotated bounds; boundary refinement unresolved' if not internal else 'Internal stop requires review'
 f['notes']+='; '+notes
 integrity.append(dict(gene=f['gene'],start=f['start'],end=f['end'],strand=f['strand'],bp=len(dna),length_mod3=len(dna)%3,start_codon=str(dna[:3]),last_codon=str(dna[-3:]),internal_stops=internal,terminal_stop='YES' if terminal else 'NO',interpretation=notes))
assert all(r['internal_stops']==0 and r['length_mod3']==0 for r in integrity)
write(ROOT/'reports/322_mitofinder_gene_content.tsv',features)
write(OUT/'PCG_integrity_audit.tsv',integrity)
missingstops=[r['gene'] for r in integrity if r['terminal_stop']=='NO']
result=json.loads((OUT/'assessment_results.json').read_text())
result.update(canonical_gene_complement='COMPLETE_37_DIRECT_MITOFINDER_MITFI',gene_complement_interpretation='13 PCGs + 2 rRNAs + 22 canonical MiTFi tRNAs directly recovered; four PCG terminal boundaries require refinement',apparent_duplications='NONE among 37 canonical calls',gene_order='COHERENT; full order and strands recorded in gene-content TSV',internal_gene_structure='No internal stops in 13 annotated PCGs; terminal stop not included in ND1, COX3, ND3 and CYTB at raw boundaries',final_GenBank_path=str(gbs[0]),final_GenBank_coordinate_match_raw_GFF='YES',MiTFi_canonical_identity_audit='22 distinct expected AA/anticodon identities')
write(ROOT/'reports/322_mitofinder_execution.tsv',[result]);(OUT/'assessment_results.json').write_text(json.dumps(result,indent=2))
md=ROOT/'reports/322_mitofinder_assessment.md'
text=md.read_text()
text=text.replace('full 37-gene order remains limited by formal tRNA annotation.','the full 37-gene order is supported by 22 canonical MiTFi calls in their annotated positions.')
text=text.replace('full 37-gene order remains limited by formal tRNA annotation','the full 37-gene order is supported by 22 canonical MiTFi calls')
text+='''

## Final canonical, coordinate and coding-integrity audit
All 22 distinct expected MiTFi amino-acid/anticodon identities are present (including L1/L2 and S1/S2); no extra or duplicated canonical call. Direct complement: 13 PCGs + 2 rRNAs + 22 MiTFi tRNAs = 37, not an ARWEN-derived combination. ARWEN was unnecessary and not run.
Recovered GenBank has exactly 16,990 unchanged bp and its 37 gene identities, bounds and strands match the preserved raw GFF exactly. `sort_gff.py` completed with explicit Python2 and emitted a 75-line GFF and 168-line TBL. The installed `--out-gb` option is counterintuitively defined as suppressing GenBank output; this was identified after the run. Therefore the required GenBank sorting input was reconstructed from original bases and raw GFF features, as in the documented sample79 recovery, not by repeating biological annotation. The first recovery failed on missing Biopython nucleotide alphabet and remains preserved in `postprocessing_recovery/`; successful recovery is separate in `postprocessing_recovery2/`. Recovered GenBank is explicitly a postprocessing product, not an untouched native final MitoFinder GenBank. Its translation qualifiers were derived from existing raw CDS bounds under code 2.
All 13 raw CDS lengths are divisible by 3, with no internal stop codons under code 2. Nine have terminal stops; ND1, COX3, ND3 and CYTB do not contain terminal stops within their raw annotated bounds. These four are boundary-refinement limitations and are not automatically interpreted as disrupted genes or assembly errors. Incomplete/polyadenylation-completed stops cannot be asserted from these bounds alone; no coordinates were extended to force stop codons. Details: `PCG_integrity_audit.tsv` in the run directory. Canonical gene presence is complete; fully curated CDS termini are not claimed.
Raw annotated features end with CYTB at 14,350–15,489 and begin with tRNA-Leu at 82–153. Intervals 15,490–16,990 (1,501 bp) and 1–81 are unannotated at these raw bounds; they are not concatenated or assumed molecularly adjacent. This supports POSSIBLE control/noncoding context, not a definitive control-region feature. The historical 1,112-bp terminal segment lies in this unannotated tail, but is not automatically labeled control region.
CANONICAL_GENE_COMPLEMENT = COMPLETE_37_DIRECT_MITOFINDER_MITFI
FINAL_GENBANK_STATUS = RECOVERED
FINAL_GENBANK_SEQUENCE_MATCH_C028 = YES
FINAL_GENBANK_COORDINATE_MATCH_RAW_GFF = YES
CIRCULARIZATION_STATUS = NOT_SUPPORTED
PRIMARY_CONFIDENCE = MODERATE
'''
md.write_text(text)
assert hashlib.sha256(Path(meta['FASTA_path']).read_bytes()).hexdigest()==meta['SHA256']
print(json.dumps(result,indent=2))
