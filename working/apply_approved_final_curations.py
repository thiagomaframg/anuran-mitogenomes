#!/usr/bin/env python3
"""Apply only the three explicitly approved final-copy curation changes."""
from pathlib import Path
import csv, hashlib, re, shutil, tempfile
from collections import Counter
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, CompoundLocation

ROOT=Path.cwd(); SUB=ROOT/'final_curated/submission'; REP=ROOT/'reports'
BACK=ROOT/'final_curated/superseded_20260919_before_approved_corrections'
NAMES={79:'Sphaenorhynchus_palustris_sample79_mitogenome_final',269:'Chiasmocleis_gnoma_sample269_mitogenome_final',322:'Thoropa_miliaris_sample322_mitogenome_final',341:'Dasypops_schirchi_sample341_mitogenome_final',342:'Stereocyclops_incrassatus_sample342_mitogenome_final',355:'Stereocyclops_histrio_sample355_mitogenome_final'}
BACKUP_SHA={
 'Sphaenorhynchus_palustris_sample79_mitogenome_final.fasta':'fc298aa50b86bb4afced0586c5acefc66714186c9cd8142f27c2628629082418',
 'Sphaenorhynchus_palustris_sample79_mitogenome_final.gb':'4d5100969760a00f2ec034e3045860a26e24e34cb9656482c67224fb520819ec',
 'Chiasmocleis_gnoma_sample269_mitogenome_final.fasta':'45845a3e45b977f3fde1c3b11655dc5810265b6c61707c972ca2cc9c4c4fa401',
 'Chiasmocleis_gnoma_sample269_mitogenome_final.gb':'d6652bd38180da05e48fb2dd832b645f9bf825164c930e9452906c756cf6afa4',
 'Thoropa_miliaris_sample322_mitogenome_final.fasta':'fadafc5b58e6fc4c6d2d4a9c00299409aa70ad3f4f1efcf1fca4138218f7a331',
 'Thoropa_miliaris_sample322_mitogenome_final.gb':'a28e92188fb9bd450a9272f4d51b364aaaadb3b5a79f019bf1cfcdc44e6b52e4'}
def sha_bytes(b): return hashlib.sha256(b).hexdigest()
def sha_seq(s): return sha_bytes(re.sub(r'\s+','',s).upper().encode())
def q(f,k,d=''):
 v=f.qualifiers.get(k,[d]); return v[0] if v else d
def write_tsv(name,rows):
 fields=list(dict.fromkeys(k for r in rows for k in r))
 with (REP/name).open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=fields,delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(rows)
def fasta_replace(path,pos0,old,new):
 lines=path.read_text().splitlines(keepends=True); seen=0; out=[]; found=False
 for line in lines:
  if line.startswith('>'): out.append(line);continue
  chars=[]
  for c in line:
   if c in '\r\n': chars.append(c);continue
   if seen==pos0:
    if c.upper()!=old: raise ValueError(f'{path}: expected {old} at 1-based {pos0+1}, observed {c}')
    chars.append(new);found=True
   else: chars.append(c)
   seen+=1
  out.append(''.join(chars))
 if not found or seen<=pos0: raise ValueError(f'FASTA coordinate absent: {path}:{pos0+1}')
 return ''.join(out)
def set_sequence_record(rec,seq): rec.seq=Seq(seq)
def cds_translation(f,seqrecord):
 s=str(f.extract(seqrecord.seq)).upper(); aa=str(Seq(s).translate(table=2,to_stop=False))
 if aa.endswith('*'): aa=aa[:-1]
 f.qualifiers['translation']=[aa]
 return s,aa
def terminal_state(s):
 if len(s)>=3 and s[-3:] in {'TAA','TAG','AGA','AGG'}: return 'COMPLETE_STOP'
 if len(s)%3==1 and s.endswith('T'): return 'VALID_INCOMPLETE_STOP_T'
 if len(s)%3==2 and s.endswith('TA'): return 'VALID_INCOMPLETE_STOP_TA'
 return 'TERMINAL_STOP_NOT_RESOLVED'

# Verify versioned backups are exactly the pre-edit files; refuse to proceed otherwise.
for fn,expected in BACKUP_SHA.items():
 src=SUB/fn; backup=BACK/fn
 if not src.exists() or not backup.exists(): raise RuntimeError(f'missing source or backup: {fn}')
 if sha_bytes(src.read_bytes())!=expected or sha_bytes(backup.read_bytes())!=expected: raise RuntimeError(f'backup/source checksum does not match pre-edit manifest: {fn}')

# Prepare all three modified records in a temporary staging directory; no final is touched yet.
stage=Path(tempfile.mkdtemp(prefix='co784_approved_curations_'))
records={}; staged={}
for n in (79,269,322):
 stem=NAMES[n]; fa=SUB/(stem+'.fasta'); gb=SUB/(stem+'.gb')
 frec=SeqIO.read(fa,'fasta'); grec=SeqIO.read(gb,'genbank'); seq=str(frec.seq).upper()
 if len(seq)!={79:18199,269:16908,322:16990}[n]: raise RuntimeError(f'unexpected length for sample {n}')
 if n==79:
  if seq[6200]!='Y' or seq[7230]!='R' or seq[16476:16478]!='NN': raise RuntimeError('sample79 approved/unapproved IUPAC preconditions fail')
  newfa=fasta_replace(fa,6200,'Y','C'); newseq=seq[:6200]+'C'+seq[6201:]
  cox1=next(f for f in grec.features if f.type=='CDS' and q(f,'gene')=='COX1')
  set_sequence_record(grec,newseq); _,aa=cds_translation(cox1,grec)
  records[n]={'fasta_text':newfa,'record':grec,'sequence':newseq,'change':'6201 Y>C','target_gene':'COX1','translation':aa}
 elif n==269:
  if seq[15068]!='R': raise RuntimeError('sample269 approved R15069 precondition fails')
  newfa=fasta_replace(fa,15068,'R','A'); newseq=seq[:15068]+'A'+seq[15069:]
  set_sequence_record(grec,newseq)
  cy=next(f for f in grec.features if f.type=='CDS' and q(f,'gene')=='CYTB'); _,aa=cds_translation(cy,grec)
  records[n]={'fasta_text':newfa,'record':grec,'sequence':newseq,'change':'15069 R>A','target_gene':'CYTB','translation':aa}
 else:
  # Derive the expected tRNA-Pro nucleotide order from the pre-rotation MitoFinder feature.
  raw=SeqIO.read(ROOT/'working/322_mitofinder_C028/run2/postprocessing_recovery2/sample322_C028_gene_content_mtDNA_contig.gb','genbank')
  original=next(f for f in raw.features if f.type=='tRNA' and 'Pro' in q(f,'gene')+q(f,'product'))
  original_seq=str(original.extract(raw.seq)).upper(); orig_start=int(original.location.start)+1; orig_end=int(original.location.end); strand=original.location.strand
  if (orig_start,orig_end,strand,len(original_seq))!=(224,292,-1,69): raise RuntimeError('sample322 source tRNA-Pro precondition differs')
  mapped=[((p-291)%len(seq))+1 for p in range(orig_start,orig_end+1)]
  bio=list(reversed(mapped)) if strand==-1 else mapped
  groups=[]; start=prev=bio[0]
  for p in bio[1:]:
   if abs(p-prev)!=1: groups.append((min(start,prev),max(start,prev)));start=p
   prev=p
  groups.append((min(start,prev),max(start,prev)))
  parts=[FeatureLocation(a-1,b,strand=strand) for a,b in groups]
  loc=CompoundLocation(parts,operator='join')
  trnp=next(f for f in grec.features if f.type=='tRNA' and 'Pro' in q(f,'gene')+q(f,'product'))
  trnp.location=loc
  extracted=str(trnp.extract(grec.seq)).upper()
  if extracted!=original_seq or len(extracted)!=69 or trnp.location.strand!=-1 or q(original,'anticodon')!=q(trnp,'anticodon'):
   raise RuntimeError('constructed sample322 CompoundLocation fails sequence/length/strand/anticodon validation')
  records[n]={'fasta_text':fa.read_text(),'record':grec,'sequence':seq,'change':'annotation-only tRNA-Pro location','original_trnp':original_seq,'expected_groups':groups,'anticodon':q(original,'anticodon')}
 # Stage bytes and parse again to validate serialization semantics before replacing finals.
 fp=stage/(stem+'.fasta'); gp=stage/(stem+'.gb'); fp.write_text(records[n]['fasta_text']); SeqIO.write(records[n]['record'],gp,'genbank')
 parsed=SeqIO.read(fp,'fasta'); parsedgb=SeqIO.read(gp,'genbank')
 if str(parsed.seq).upper()!=str(parsedgb.seq).upper() or len(parsed.seq)!=len(seq): raise RuntimeError(f'staged FASTA/GB mismatch sample {n}')
 if n==322:
  tf=next(f for f in parsedgb.features if f.type=='tRNA' and 'Pro' in q(f,'gene')+q(f,'product'))
  if str(tf.extract(parsedgb.seq)).upper()!=records[n]['original_trnp'] or len(tf)!=69 or tf.location.strand!=-1 or q(tf,'anticodon')!=records[n]['anticodon']:
   raise RuntimeError('serialized GenBank CompoundLocation no longer extracts original tRNA-Pro')
  if str(tf.location)!='join{[0:2](-), [16923:16990](-)}':
   raise RuntimeError(f'unexpected serialized CompoundLocation: {tf.location}')
 if n in (79,269):
  gene=records[n]['target_gene']; f=next(f for f in parsedgb.features if f.type=='CDS' and q(f,'gene')==gene)
  if q(f,'translation')!=records[n]['translation']: raise RuntimeError(f'translation qualifier not updated for {gene}')
 staged[n]=(fp,gp)

# All staged validations passed. Replace only the six approved final copies.
for n,(fp,gp) in staged.items():
 stem=NAMES[n]; shutil.copyfile(fp,SUB/(stem+'.fasta')); shutil.copyfile(gp,SUB/(stem+'.gb'))

# Per-change provenance.
seq79=str(SeqIO.read(SUB/(NAMES[79]+'.fasta'),'fasta').seq).upper(); gb79=SeqIO.read(SUB/(NAMES[79]+'.gb'),'genbank')
write_tsv('79_final_read_backed_correction.tsv',[{'sample':79,'species':'Sphaenorhynchus palustris','position_standardized':6201,'old_base':'Y','new_base':'C','gene':'COX1','codon_number':288,'codon_position':2,'HQ_reads':28,'A':0,'C':28,'G':0,'T':0,'allele_fraction':1.0,'strand_support':'both','read_pair_support':'R1/R2','classification':'HIGH_CONFIDENCE_READ_BACKED_CORRECTION','sequence_changes':1,'remaining_IUPAC':';'.join(f'{i+1}:{b}' for i,b in enumerate(seq79) if b not in 'ACGT'),'sequence_sha256':sha_seq(seq79),'FASTA_GB_identity':str(gb79.seq).upper()==seq79,'backup_fasta':str(BACK/(NAMES[79]+'.fasta')),'backup_genbank':str(BACK/(NAMES[79]+'.gb'))}])
seq269=str(SeqIO.read(SUB/(NAMES[269]+'.fasta'),'fasta').seq).upper(); gb269=SeqIO.read(SUB/(NAMES[269]+'.gb'),'genbank')
write_tsv('269_final_read_backed_correction.tsv',[{'sample':269,'species':'Chiasmocleis gnoma','position_standardized':15069,'primary_C010_coordinate':7635,'old_base':'R','new_base':'A','gene':'CYTB','codon_before':'GRT','codon_after':'GAT','amino_acid_after':'Asp','HQ_QNAMEs':62,'A':62,'G':0,'C':0,'T':0,'MAPQ_min':30,'BQ_min':30,'A_fraction':1.0,'orientation_support':'both','read_pair_support':'R1/R2','classification':'HIGH_CONFIDENCE_READ_BACKED_CORRECTION','sequence_changes':1,'sequence_sha256':sha_seq(seq269),'FASTA_GB_identity':str(gb269.seq).upper()==seq269,'backup_fasta':str(BACK/(NAMES[269]+'.fasta')),'backup_genbank':str(BACK/(NAMES[269]+'.gb'))}])
seq322=str(SeqIO.read(SUB/(NAMES[322]+'.fasta'),'fasta').seq).upper(); gb322=SeqIO.read(SUB/(NAMES[322]+'.gb'),'genbank'); final_trnp=next(f for f in gb322.features if f.type=='tRNA' and 'Pro' in q(f,'gene')+q(f,'product'))
write_tsv('322_final_annotation_correction.tsv',[{'sample':322,'species':'Thoropa miliaris','sequence_changes':'NONE','original_primary_location':'224..292(-)','corrected_standardized_location':'complement(join(16924..16990,1..2))','biopython_location':str(final_trnp.location),'strand':final_trnp.location.strand,'length':len(final_trnp),'anticodon':q(final_trnp,'anticodon','NOT_RECORDED'),'sequence_match_original':str(final_trnp.extract(gb322.seq)).upper()==records[322]['original_trnp'],'old_rrnS_overlap_removed':'YES','FASTA_SHA256_before':BACKUP_SHA[NAMES[322]+'.fasta'],'FASTA_SHA256_after':sha_bytes((SUB/(NAMES[322]+'.fasta')).read_bytes()),'FASTA_SHA256_unchanged':sha_bytes((SUB/(NAMES[322]+'.fasta')).read_bytes())==BACKUP_SHA[NAMES[322]+'.fasta'],'FASTA_GB_identity':str(gb322.seq).upper()==seq322,'backup_genbank':str(BACK/(NAMES[322]+'.gb'))}])

# Read-only final six-record validation and CDS translation audit.
species={79:'Sphaenorhynchus palustris',269:'Chiasmocleis gnoma',322:'Thoropa miliaris',341:'Dasypops schirchi',342:'Stereocyclops incrassatus',355:'Stereocyclops histrio'}
expected_bp={79:18199,269:16908,322:16990,341:16797,342:16818,355:16832}; pcg_expected=set('ATP6 ATP8 COX1 COX2 COX3 CYTB ND1 ND2 ND3 ND4 ND4L ND5 ND6'.split())
audit=[]; cds_audit=[]
for n,stem in NAMES.items():
 fa=SUB/(stem+'.fasta'); gb=SUB/(stem+'.gb'); fseq=str(SeqIO.read(fa,'fasta').seq).upper(); rec=SeqIO.read(gb,'genbank'); gseq=str(rec.seq).upper()
 cds=[f for f in rec.features if f.type=='CDS']; rr=[f for f in rec.features if f.type=='rRNA']; tr=[f for f in rec.features if f.type=='tRNA']; can=cds+rr+tr
 pcg_names=Counter(q(f,'gene') for f in cds); rr_names={q(f,'gene') for f in rr}; trna_names=Counter(re.sub(r'^tRNA[-_ ]?','',q(f,'gene'),flags=re.I).rstrip('12') for f in tr)
 internal=0; terminal=Counter(); feature_bounds=True
 for f in can:
  feature_bounds &= all(0<=int(p.start)<int(p.end)<=len(gseq) for p in f.location.parts)
 for f in cds:
  nts=str(f.extract(rec.seq)).upper(); protein=str(Seq(nts).translate(table=2,to_stop=False)); status=terminal_state(nts); intr=(protein[:-1] if protein.endswith('*') else protein).count('*'); internal+=intr; terminal[status]+=1
  cds_audit.append({'sample':n,'species':species[n],'gene':q(f,'gene'),'coordinates':str(f.location),'strand':f.location.strand,'nt_length':len(nts),'aa_length_excluding_terminal_stop':len(protein)-int(protein.endswith('*')),'start_codon':nts[:3],'terminal_nucleotides':nts[-3:],'terminal_status':status,'internal_stops':intr,'transl_table':q(f,'transl_table','NOT_EXPLICIT'),'translation_qualifier_matches_code2':q(f,'translation') in {protein,protein[:-1] if protein.endswith('*') else protein}})
 gene_ok=len(cds)==13 and set(pcg_names)==pcg_expected and all(v==1 for v in pcg_names.values()) and len(rr)==2 and len(tr)==22 and len(can)==37
 trnf=next((f for f in tr if 'Phe' in q(f,'gene')+q(f,'product')),None); trnf_start=min(int(p.start) for p in trnf.location.parts)+1 if trnf else 'MISSING'; trnf_ok=trnf_start==2 and trnf is not None and len(trnf.location.parts)==1
 amb=[f'{i+1}:{b}' for i,b in enumerate(fseq) if b not in 'ACGT']; top=rec.annotations.get('topology','UNK/unspecified')
 ready=(len(fseq)==expected_bp[n] and fseq==gseq and gene_ok and internal==0 and feature_bounds and trnf_ok)
 status='REVIEW' if n==79 else 'PASS' if ready else 'FAIL'
 note=''
 if n==79: note='Retained documented IUPAC R7231, N16477-16478 and 504-bp residual noncoding repeat-copy ambiguity; all are non-blocking; corrected Y6201>C.'
 if n==269: note='Integrated 37-gene annotation; ND6 strand corrected annotation-only; circularization not independently supported by available PE150 data; 13 terminal stops unresolved, boundaries preserved.'
 if n==322: note='Circularization not independently supported by available PE150 data; tRNA-Pro coordinate projection corrected as origin-crossing compound feature.'
 circ='SUPPORTED/HIGH' if n in (79,341,342,355) else 'NOT_INDEPENDENTLY_SUPPORTED_BY_AVAILABLE_PE150_DATA'
 audit.append({'sample':n,'species':species[n],'bp':len(fseq),'expected_bp':expected_bp[n],'sequence_sha256':sha_seq(fseq),'fasta_file_sha256':sha_bytes(fa.read_bytes()),'genbank_file_sha256':sha_bytes(gb.read_bytes()),'FASTA_GenBank_identity':'YES' if fseq==gseq else 'NO','trnF_start':trnf_start,'PCGs':len(cds),'rRNAs':len(rr),'tRNAs':len(tr),'canonical_gene_complement':'COMPLETE_37' if gene_ok else 'FAIL','internal_stops':internal,'ambiguous_bases':len(amb),'ambiguous_positions':';'.join(amb) or 'NONE','terminal_COMPLETE_STOP':terminal['COMPLETE_STOP'],'terminal_INCOMPLETE_T':terminal['VALID_INCOMPLETE_STOP_T'],'terminal_INCOMPLETE_TA':terminal['VALID_INCOMPLETE_STOP_TA'],'terminal_NOT_RESOLVED':terminal['TERMINAL_STOP_NOT_RESOLVED'],'feature_coordinates_valid':'YES' if feature_bounds else 'NO','topology_representation':top,'circularization':circ,'annotation_ready':'YES' if ready else 'NO','audit_status':status,'notes':note})
write_tsv('co784_six_final_mitogenomes_audit_v2.tsv',audit); write_tsv('co784_six_final_CDS_audit_v2.tsv',cds_audit)
if sum(x['audit_status']=='FAIL' for x in audit): raise RuntimeError('final six-sample audit has FAIL; inspect v2 report')
print({'samples':audit,'79_sha':sha_seq(seq79),'269_sha':sha_seq(seq269),'322_trnp':str(final_trnp.location),'322_trnp_len':len(final_trnp),'322_trnp_match':str(final_trnp.extract(gb322.seq)).upper()==records[322]['original_trnp'],'terminal_counts':{n:dict(Counter(x['terminal_status'] for x in cds_audit if x['sample']==n)) for n in NAMES}})
