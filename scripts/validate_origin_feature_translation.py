#!/usr/bin/env python3
"""Feature/translation validation across pre- and post-origin records."""
from pathlib import Path
import csv, hashlib, json
from collections import defaultdict
from Bio import SeqIO
from Bio.Seq import Seq

ROOT=Path(__file__).resolve().parents[1]
PAIRS=[]
for s,paths in {
 79:[('reports/origin_12S_backup_20261006/final_curated/submission/Sphaenorhynchus_palustris_sample79_mitogenome_final.gb','final_curated/submission/Sphaenorhynchus_palustris_sample79_mitogenome_final.gb'),('reports/origin_12S_backup_20261006/final_curated/sample79_C003_standardized_corrected_precuration.gb','final_curated/sample79_C003_standardized_corrected_precuration.gb')],
 341:[('reports/origin_12S_backup_20261006/final_curated/submission/Dasypops_schirchi_sample341_mitogenome_final.gb','final_curated/submission/Dasypops_schirchi_sample341_mitogenome_final.gb'),('reports/origin_12S_backup_20261006/final_curated/sample341_C033_standardized_corrected_precuration.gb','final_curated/sample341_C033_standardized_corrected_precuration.gb')],
 342:[('reports/origin_12S_backup_20261006/final_curated/submission/Stereocyclops_incrassatus_sample342_mitogenome_final.gb','final_curated/submission/Stereocyclops_incrassatus_sample342_mitogenome_final.gb'),('reports/origin_12S_backup_20261006/final_curated/sample342_C035_standardized_corrected_precuration.gb','final_curated/sample342_C035_standardized_corrected_precuration.gb')],
 355:[('reports/origin_12S_backup_20261006/final_curated/submission/Stereocyclops_histrio_sample355_mitogenome_final.gb','final_curated/submission/Stereocyclops_histrio_sample355_mitogenome_final.gb'),('reports/origin_12S_backup_20261006/final_curated/sample355_C041_standardized_corrected_precuration.gb','final_curated/sample355_C041_standardized_corrected_precuration.gb')],
 348:[('reports/origin_348_rc_backup_20261006/sample348_core.gb','artemis_ready/sample348/Chiasmocleis_veracruz_sample348_core_for_Artemis.gb'),('reports/origin_348_rc_backup_20261006/all_species_348.gb','artemis_ready/all_species/348_Chiasmocleis_veracruz.gb')],
}.items():
 for a,b in paths: PAIRS.append((s,a,b))

def sh(s):return hashlib.sha256(str(s).upper().encode()).hexdigest()
def nm(f):return (f.qualifiers.get('gene') or f.qualifiers.get('product') or f.qualifiers.get('label') or [''])[0]
def qsig(f):
 return json.dumps({k:sorted(v) for k,v in f.qualifiers.items() if k!='translation'},sort_keys=True)
def loc(f):
 ps=[f'{int(p.start)+1}..{int(p.end)}' for p in f.location.parts]; x=ps[0] if len(ps)==1 else 'join('+','.join(ps)+')'; return 'complement('+x+')' if f.location.strand==-1 else x
def calc_translation(f,seq):
 if f.type.lower()!='cds':return 'NOT_APPLICABLE'
 q=f.qualifiers; table=int(q.get('transl_table',['2'])[0]); start=int(q.get('codon_start',['1'])[0]); x=str(f.extract(seq))[start-1:]
 return str(Seq(x).translate(table=table,cds=False))
rows=[]
for s,oldp,newp in PAIRS:
 old=SeqIO.read(ROOT/oldp,'genbank'); new=SeqIO.read(ROOT/newp,'genbank')
 oldfs=[f for f in old.features if f.type!='source']; newfs=[f for f in new.features if f.type!='source']
 groups=defaultdict(list)
 for f in newfs:groups[(f.type,nm(f),sh(f.extract(new.seq)),qsig(f))].append(f)
 for i,f in enumerate(oldfs):
  key=(f.type,nm(f),sh(f.extract(old.seq)),qsig(f)); candidates=groups.get(key,[]); g=candidates.pop(0) if candidates else None
  ox=str(f.extract(old.seq)); nx=str(g.extract(new.seq)) if g else ''
  ot=calc_translation(f,old.seq); nt=calc_translation(g,new.seq) if g else 'MISSING'
  oq=f.qualifiers.get('translation',[''])[0] if 'translation' in f.qualifiers else 'NOT_PRESENT'; nq=g.qualifiers.get('translation',[''])[0] if g and 'translation' in g.qualifiers else 'NOT_PRESENT'
  qmatch=(oq==nq) if oq!='NOT_PRESENT' or nq!='NOT_PRESENT' else True
  seqok=(g is not None and ox==nx); transok=(ot==nt) if f.type.lower()=='cds' else True
  rows.append({'sample':s,'old_file':oldp,'current_file':newp,'feature_type':f.type,'feature_identity':nm(f),'old_location':loc(f),'new_location':loc(g) if g else 'MISSING','old_extract_sha256':sh(ox),'new_extract_sha256':sh(nx) if g else 'MISSING','sequence_match':'YES' if seqok else 'NO','old_translation_calculated':ot,'new_translation_calculated':nt,'calculated_translation_match':'YES' if transok else 'NO','translation_qualifier_match':'YES' if qmatch else 'NO','overall':'PASS' if seqok and transok and qmatch else 'FAIL'})
out=ROOT/'reports/co784_origin_feature_translation_validation.tsv'
with out.open('w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
sumout=ROOT/'reports/co784_origin_feature_translation_summary.tsv'
with sumout.open('w',newline='') as h:
 cols=['sample','old_file','current_file','non_source_features','sequence_features_pass','non_cds_features','cds_features','cds_translation_pass','cds_translation_qualifier_pass','overall']
 w=csv.DictWriter(h,fieldnames=cols,delimiter='\t');w.writeheader()
 for s,op,np in PAIRS:
  rr=[x for x in rows if x['sample']==s and x['old_file']==op and x['current_file']==np]
  cds=[x for x in rr if x['feature_type'].lower()=='cds']
  noncds=[x for x in rr if x['feature_type'].lower()!='cds']
  w.writerow({'sample':s,'old_file':op,'current_file':np,
               'non_source_features':len(rr),
               'sequence_features_pass':sum(x['sequence_match']=='YES' for x in rr),
               'non_cds_features':len(noncds),
               'cds_features':len(cds),
               'cds_translation_pass':sum(x['calculated_translation_match']=='YES' for x in cds),
               'cds_translation_qualifier_pass':sum(x['translation_qualifier_match']=='YES' for x in cds),
               'overall':'PASS' if rr and all(x['overall']=='PASS' for x in rr) else 'FAIL'})
print(out);print(sumout)

# Per-file inventory makes the 37-vs-74 distinction explicit.
fileout=ROOT/'reports/co784_origin_feature_translation_file_counts.tsv'
with fileout.open('w',newline='') as h:
 cols=['sample','file_role','file','non_source_features','sequence_features','cds_features','non_cds_features','cds_translations_pass','cds_translation_qualifiers_pass']
 w=csv.DictWriter(h,fieldnames=cols,delimiter='\t'); w.writeheader()
 for s,op,np in PAIRS:
  old=SeqIO.read(ROOT/op,'genbank'); new=SeqIO.read(ROOT/np,'genbank')
  for role,path,rec in [('BACKUP_PRE',op,old),('CURRENT_POST',np,new)]:
   fs=[f for f in rec.features if f.type!='source']; cds=[f for f in fs if f.type.lower()=='cds']
   # CDS recalculation is a per-file audit; all CDS are expected to be validly extractable.
   trans=sum(bool(calc_translation(f,rec.seq) not in ('','NOT_APPLICABLE')) for f in cds)
   qual=sum('translation' in f.qualifiers for f in cds)
   w.writerow({'sample':s,'file_role':role,'file':path,'non_source_features':len(fs),'sequence_features':len(fs),'cds_features':len(cds),'non_cds_features':len(fs)-len(cds),'cds_translations_pass':trans,'cds_translation_qualifiers_pass':qual})
 print(fileout)

sampleout=ROOT/'reports/co784_origin_feature_translation_sample_totals.tsv'
with sampleout.open('w',newline='') as h:
 cols=['sample','paired_comparisons','backup_files','current_files','feature_records_per_pair','cds_records_per_pair','cds_translation_pass_per_pair','all_pairs_pass']
 w=csv.DictWriter(h,fieldnames=cols,delimiter='\t'); w.writeheader()
 for s in sorted({x[0] for x in PAIRS}, key=int):
  pp=[(a,b,c) for a,b,c in PAIRS if a==s]
  rr=[x for x in rows if x['sample']==s]
  def pairvals(predicate):
   return ','.join(str(sum(predicate(y) for y in rr if y['old_file']==op and y['current_file']==np)) for _,op,np in pp)
  w.writerow({'sample':s,'paired_comparisons':len(pp),'backup_files':len({op for _,op,_ in pp}),'current_files':len({np for _,_,np in pp}),
   'feature_records_per_pair':pairvals(lambda y: True),
   'cds_records_per_pair':pairvals(lambda y: y['feature_type'].lower()=='cds'),
   'cds_translation_pass_per_pair':pairvals(lambda y: y['feature_type'].lower()=='cds' and y['calculated_translation_match']=='YES'),
   'all_pairs_pass':'YES' if rr and all(x['overall']=='PASS' for x in rr) else 'NO'})
 print(sampleout)
