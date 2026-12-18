"""Diagnostic origin continuity and native sequence audit; coordinates unchanged."""
import csv,json,hashlib
from pathlib import Path
from Bio import SeqIO
R=Path(__file__).resolve().parents[1];O=R/'working/342_mitofinder_C035/run1'
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows):
    with p.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
m=json.loads((O/'execution.json').read_text());a=json.loads((O/'assessment_results.json').read_text())
s=SeqIO.read(m['FASTA_path'],'fasta').seq;n=len(s)
features=read(R/'reports/342_mitofinder_gene_content.tsv')
diagnostics=[]
for f in features:
    if f['feature_type']!='PCG' or f['start']=='NA':continue
    start,end=int(f['start']),int(f['end'])
    if not (end==n and f['strand']=='+' or start==1 and f['strand']=='-'):continue
    dna=s[start-1:]+s[:600] if f['strand']=='+' else (s[-600:]+s[:end]).reverse_complement()
    protein=str(dna[:len(dna)//3*3].translate(table=2));stop=protein.find('*')
    reference=SeqIO.read(m['reference']['path'],'genbank')
    ref=[g for g in reference.features if g.type=='CDS' and g.qualifiers.get('gene')==[f['gene']]]
    d=dict(gene=f['gene'],raw_start=start,raw_end=end,strand=f['strand'],raw_bp=f['length'],first_stop_aa_index=stop,diagnostic_ORF_bp_including_stop=(stop+1)*3 if stop>=0 else 'NOT_FOUND_WITHIN_600BP_EXTENSION',reference_translation_aa=len(ref[0].qualifiers.get('translation',[''])[0]) if ref else 'NA',coordinates_changed='NO',interpretation='Sequence-only diagnostic across independently supported origin; not a finalized joined feature')
    diagnostics.append(d);f['notes']+='; Circular origin diagnostic: '+json.dumps(d)
if diagnostics:
    write(O/'circular_origin_gene_continuity.tsv',diagnostics)
    continuity='; '.join(f"{d['gene']}: raw {d['raw_bp']} bp; first circular in-frame stop after {d['first_stop_aa_index']} aa; bounds unchanged" for d in diagnostics)
else:continuity='NO_RAW_PCG_TOUCHES_LINEAR_ORIGIN; no origin-truncated PCG diagnostic required'
write(R/'reports/342_mitofinder_gene_content.tsv',features)
if a['final_GenBank_path']!='NA':
    gb=SeqIO.read(a['final_GenBank_path'],'genbank');assert len(gb)==16818 and str(gb.seq).upper()==str(s).upper()
    native={g.qualifiers['gene'][0]:(int(g.location.start)+1,int(g.location.end),g.location.strand) for g in gb.features if g.type=='CDS'}
    assert all(native[f['gene']]==(int(f['start']),int(f['end']),1 if f['strand']=='+' else -1) for f in features if f['feature_type']=='PCG' and f['start']!='NA')
    a['final_GenBank_sequence_sha256']=hashlib.sha256(str(s).upper().encode()).hexdigest()
    a['final_GenBank_PCG_coordinates_match_raw']='YES'
audit=read(R/'reports/342_mitofinder_reference_audit.tsv')
for f in audit:
    f.update(sequence_length=f['sequence_bp'],gene_features_present='YES' if int(f['CDS_features'])+int(f['RNA_features']) else 'NO',GenBank_parse_status='PASS' if f['parseable']=='YES' else 'FAIL')
write(R/'reports/342_mitofinder_reference_audit.tsv',audit)
a['circular_origin_gene_continuity']=continuity
write(R/'reports/342_mitofinder_execution.tsv',[a]);(O/'assessment_results.json').write_text(json.dumps(a,indent=2))
p=R/'reports/342_mitofinder_assessment.md'
with p.open('a') as f:
    f.write('\n\n## Circular-origin diagnostic and final preservation audit\n\n'+continuity+'\n\nGenBank sequence and raw CDS coordinates were checked without modification. Origin continuation, if detected, is diagnostic only; no joined feature or rotated PRIMARY was installed. Raw unannotated intervals are not automatically noncoding when diagnostic gene continuation overlaps them. Reference aid and gene recovery do not replace prior independent circular-junction evidence.\n')
assert hashlib.sha256(Path(m['FASTA_path']).read_bytes()).hexdigest()==m['SHA256']
print(json.dumps(a,indent=2))
