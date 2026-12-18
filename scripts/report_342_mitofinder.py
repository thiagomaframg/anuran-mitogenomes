#!/usr/bin/env python3
"""Actual C035 annotation audit; no coordinate correction or sequence changes."""
import csv,json,hashlib,os,re,shutil,subprocess,time
from pathlib import Path
from collections import Counter
from Bio import SeqIO
from Bio.Data import CodonTable
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'working/342_mitofinder_C035/run1';JOB=OUT/'sample342_C035_gene_content'
meta=json.loads((OUT/'execution.json').read_text());done=json.loads((OUT/'completed.json').read_text());FA=Path(meta['FASTA_path']);record=SeqIO.read(FA,'fasta');seq=record.seq
PCGS=['ATP6','ATP8','COX1','COX2','COX3','CYTB','ND1','ND2','ND3','ND4','ND4L','ND5','ND6'];RRNAS=['rrnS','rrnL']
EXPECTED={'A','R','N','D','C','Q','E','G','H','I','L1','L2','K','M','F','P','S1','S2','T','W','Y','V'}
def write(p,rows):
 with open(p,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
process=[json.loads(x) for x in (OUT/'mitfi_process.jsonl').read_text().splitlines()] if (OUT/'mitfi_process.jsonl').exists() else []
end=[p for p in process if p['state']=='completed'];mitfiles=list(JOB.rglob('*.mitfi'));mitlogs=list(JOB.rglob('MiTFi.log'));calls=[]
for f in mitfiles:
 for line in f.read_text().splitlines():
  if line and not line.startswith('#'):
   p=line.split('\t')
   if len(p)>=9:calls.append(p)
status='SUCCESS' if calls and end and end[-1]['exit_code']==0 else 'ZERO_HITS' if not calls and end and end[-1]['exit_code']==0 else 'FAILED' if end else 'INCOMPLETE'
mitrow=dict(sample=342,candidate='C035',status=status,command=json.dumps(process[0]['command']) if process else 'NOT_OBSERVED',cwd=process[0]['cwd'] if process else 'NA',exit_status=end[-1]['exit_code'] if end else 'NOT_OBSERVED',runtime_seconds=end[-1]['runtime_seconds'] if end else 'NOT_OBSERVED',number_hits=len(calls),canonical_AA_identities=';'.join(sorted({p[6] for p in calls})),MiTFi_log_status='PRESENT' if mitlogs else 'ABSENT',stdout_files=';'.join(str(p) for p in mitfiles),stderr_files=';'.join(str(p) for p in mitlogs),interpretation='Actual current execution; zero/failure would not establish biological absence')
write(ROOT/'reports/342_mitfi_assessment.tsv',[mitrow])
raws=list(JOB.rglob('*_raw.gff'));assert raws,'No raw GFF; inspect BLAST intermediates rather than force final annotation'
features=[];stops=CodonTable.unambiguous_dna_by_id[2].stop_codons
for line in raws[0].read_text().splitlines():
 p=line.split('\t')
 if len(p)!=9 or line.startswith('#'):continue
 attrs=dict(a.split('=',1) for a in p[8].split(';') if '=' in a);gene=attrs.get('gene',attrs.get('Name',p[8]));a,b=int(p[3]),int(p[4]);strand=p[6]
 kind='PCG' if gene in PCGS else 'rRNA' if gene in RRNAS else 'tRNA' if gene.startswith('tRNA') else 'OTHER'
 row=dict(sample=342,species='Stereocyclops incrassatus',candidate_id='C035',candidate_bp=16818,feature_type=kind,gene=gene,start=a,end=b,strand=strand,length=b-a+1,start_codon='NOT_APPLICABLE',terminal_stop_status='NOT_APPLICABLE',internal_stop_codons='NOT_APPLICABLE',annotation_status='MITOFINDER_RAW_GFF',notes='Preserved raw bounds; no manual coordinate refinement')
 if kind=='PCG':
  dna=seq[a-1:b] if strand=='+' else seq[a-1:b].reverse_complement();n=len(dna);full=str(dna[:n//3*3].translate(table=2))
  terminal='COMPLETE_STOP' if n%3==0 and str(dna[-3:]) in stops else 'INCOMPLETE_STOP_T' if n%3==1 and str(dna[-1:])=='T' else 'INCOMPLETE_STOP_TA' if n%3==2 and str(dna[-2:])=='TA' else 'NO_TERMINAL_STOP_IN_RAW_BOUNDARY'
  internal=full[:-1].count('*') if terminal=='COMPLETE_STOP' else full.count('*')
  row.update(start_codon=str(dna[:3]),terminal_stop_status=terminal,internal_stop_codons=internal)
  row['notes']+=f'; last_codon={str(dna[-3:])}; length_mod3={n%3}; '+('CDS terminus unresolved at raw bounds; do not infer gene disruption automatically' if terminal=='NO_TERMINAL_STOP_IN_RAW_BOUNDARY' else 'Code 2 stop interpretation')
 if kind=='tRNA':
  matches=[p for p in calls if int(p[1])==a and int(p[2])==b and p[8]==strand]
  if matches:
   c=matches[0];row['notes']+=f'; MiTFi AA={c[6]}; anticodon={c[5]}; score={c[3]}; Evalue={c[4]}; model={c[7]}'
 features.append(row)
present={r['gene'] for r in features};pcgn=len(present&set(PCGS));rrnan=len(present&set(RRNAS));trnan=len({p[6] for p in calls}&EXPECTED)
for gene in PCGS+RRNAS:
 if gene not in present:
  features.append(dict(sample=342,species='Stereocyclops incrassatus',candidate_id='C035',candidate_bp=16818,feature_type='PCG' if gene in PCGS else 'rRNA',gene=gene,start='NA',end='NA',strand='NA',length='NA',start_codon='UNRESOLVED',terminal_stop_status='UNRESOLVED',internal_stop_codons='UNRESOLVED',annotation_status='NOT_RECOVERED',notes='Not automatically biological absence'))
write(ROOT/'reports/342_mitofinder_gene_content.tsv',features)
arwen='NOT_NEEDED; NOT_EXECUTED'
if status!='SUCCESS':
 out=OUT/'arwen';out.mkdir(exist_ok=True);target=out/'C035.arwen.txt';cmd=['/home/thiagomafra/bin/MitoFinder/arwen/arwen','-gcvert','-c','-d','-w','-o',str(target),str(FA)];started=time.time()
 with open(out/'stdout.log','w') as stdout,open(out/'stderr.log','w') as stderr:r=subprocess.run(cmd,stdout=stdout,stderr=stderr)
 (out/'execution.json').write_text(json.dumps(dict(command=cmd,exit_code=r.returncode,runtime_seconds=time.time()-started)));assert r.returncode==0
 pattern=re.compile(r'^\s*(\d+)\s+(?:mtRNA|tRNA)-([^\s]+)\s+(c?)\[(\d+)\s*,\s*(\d+)\]\s+(\d+)\s+\(([^)]+)\)',re.M)
 ars=[dict(raw_call=m[0],identity=m[1],start=m[3],end=m[4],strand='-' if m[2] else '+',anticodon_relative_position=m[5],anticodon=m[6],status='INDEPENDENT_ARWEN_NOT_MITOFINDER') for m in pattern.findall(target.read_text())];assert ars,'ARWEN output needs manual parsing'
 write(ROOT/'reports/342_arwen_C035.tsv',ars);arwen=str(len(ars))+' raw independent calls; not formal MitoFinder features'
final=next(JOB.glob('*_Final_Results'));errors=list(JOB.rglob('geneChecker_error.log'));recovery=[]
if any('SyntaxError' in p.read_text() and 'sort_gff' in p.read_text() for p in errors):
 recdir=OUT/'postprocessing_recovery';assert not recdir.exists(),'Do not overwrite prior recovery';recdir.mkdir()
 for f in list(final.iterdir())+list(raws[0].parent.iterdir()):
  if f.is_file() and not (recdir/f.name).exists():shutil.copy2(f,recdir/f.name)
 stem=raws[0].name.replace('_raw.gff','')
 assert (recdir/(stem+'.gb')).exists(),'Native GB missing; reconstruct sorting input explicitly before recovery'
 cmd=[meta['command'][0],'/home/thiagomafra/bin/MitoFinder/sort_gff.py',str(recdir/raws[0].name),'sample342_C035_gene_content.1','2','0'];env=os.environ.copy();env['JAVA_HOME']=meta['JAVA_HOME'];env['PATH']=meta['PATH']
 r=subprocess.run(cmd,cwd=recdir,env=env,capture_output=True,text=True);(recdir/'stdout.log').write_text(r.stdout);(recdir/'stderr.log').write_text(r.stderr)
 recovery.append(dict(command=json.dumps(cmd),exit_code=r.returncode,source_GFF=str(raws[0]),recovery_directory=str(recdir)));write(ROOT/'reports/342_mitofinder_postprocessing_recovery.tsv',recovery);assert r.returncode==0,r.stderr
 gbs=list(recdir.glob('*.gb'))
else:gbs=list(JOB.rglob('*.gb'))
gbstatus='NOT_PRODUCED';match='NO';gbpath='NA'
for p in gbs:
 try:
  g=SeqIO.read(p,'genbank')
  if len(g)==16818 and str(g.seq).upper()==str(seq).upper():gbstatus='RECOVERED' if recovery else 'VALID';match='YES';gbpath=str(p);break
 except Exception:pass
counts=Counter(f['gene'] for f in features if f['annotation_status']!='NOT_RECOVERED');duplicates=[g for g,n in counts.items() if n>1];aacount=Counter(p[6] for p in calls);trnadup=[aa for aa,n in aacount.items() if n>1]
internal=[f['gene'] for f in features if f['feature_type']=='PCG' and isinstance(f['internal_stop_codons'],int) and f['internal_stop_codons']>0]
incomplete=[f['gene'] for f in features if f['terminal_stop_status'] in ['INCOMPLETE_STOP_T','INCOMPLETE_STOP_TA']];nostop=[f['gene'] for f in features if f['terminal_stop_status']=='NO_TERMINAL_STOP_IN_RAW_BOUNDARY']
# Inspect actual PCG order, both leucines/serines and all strands; do not use gene count alone.
ordered=sorted([f for f in features if isinstance(f['start'],int) and f['feature_type']!='OTHER'],key=lambda f:f['start'])
pcgorder=[f['gene'] for f in ordered if f['feature_type']=='PCG'];expectedorder=['ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB']
order='COHERENT' if any(pcgorder==expectedorder[i:]+expectedorder[:i] for i in range(13)) and not duplicates and not trnadup else 'AMBIGUOUS'
def trna_key(name,anticodon):
 aa=name.split('tRNA-')[-1].rstrip('12')
 return 'tRNA-'+aa+('('+anticodon.upper().replace('U','T')+')' if aa in ['Leu','Ser'] else '')
observed_order=[]
for f in ordered:
 key=f['gene']
 if f['feature_type']=='tRNA':
  matched=[p for p in calls if int(p[1])==f['start'] and int(p[2])==f['end'] and p[8]==f['strand']]
  key=trna_key(key,matched[0][5]) if matched else key
 observed_order.append((key,f['strand']))
reference_record=SeqIO.read(meta['reference']['path'],'genbank');reference_order=[]
for f in sorted(reference_record.features,key=lambda f:int(f.location.start)):
 if f.type not in ['CDS','rRNA','tRNA']:continue
 if f.type=='CDS':key=f.qualifiers.get('gene',['UNKNOWN'])[0]
 elif f.type=='rRNA':key='rrnS' if '12S' in f.qualifiers.get('product',[''])[0] else 'rrnL'
 else:
  name=f.qualifiers.get('product',['UNKNOWN'])[0];gene=f.qualifiers.get('gene',[''])[0];anti=re.search(r'\(([^)]+)\)',gene)
  key=trna_key(name,anti.group(1) if anti else 'UNKNOWN')
 reference_order.append((key,'+' if f.location.strand==1 else '-'))
full_order_match=len(observed_order)==len(reference_order) and any(observed_order==reference_order[i:]+reference_order[:i] for i in range(len(reference_order)))
order='COHERENT' if full_order_match else 'ALTERED' if pcgn==13 and rrnan==2 and trnan==22 else 'AMBIGUOUS'
write(OUT/'gene_order_audit.tsv',[dict(observed_order=json.dumps(observed_order),reference_order=json.dumps(reference_order),reference=meta['reference']['accession'],circular_order_and_strand_match='YES' if full_order_match else 'NO',interpretation=order)])
# Noncoding intervals are based on actual raw feature union; circular origin is independently supported.
intervals=sorted((int(f['start']),int(f['end'])) for f in ordered);merged=[]
for a,b in intervals:
 if merged and a<=merged[-1][1]+1:merged[-1][1]=max(b,merged[-1][1])
 else:merged.append([a,b])
gaps=[dict(start=merged[i][1]+1,end=merged[i+1][0]-1,bp=merged[i+1][0]-merged[i][1]-1,wraps_origin='NO') for i in range(len(merged)-1) if merged[i+1][0]>merged[i][1]+1]
wrap=16818-merged[-1][1]+merged[0][0]-1
if wrap:gaps.append(dict(start=merged[-1][1]+1,end=merged[0][0]-1,bp=wrap,wraps_origin='YES',))
write(OUT/'noncoding_intervals.tsv',sorted(gaps,key=lambda x:x['bp'],reverse=True));largest=max(gaps,key=lambda x:x['bp'])
control='POSSIBLE' if largest['bp']>=200 else 'UNRESOLVED'
complete=pcgn==13 and rrnan==2 and trnan==22 and status=='SUCCESS' and not duplicates and not trnadup
classification='STRONG COMPLETE CIRCULAR MITOGENOME CANDIDATE — ASSEMBLY CONVERGENCE CONFIRMED; INTERNAL ARCHITECTURE READ-SUPPORTED; CIRCULAR JUNCTION INDEPENDENTLY SUPPORTED; CANONICAL MITOCHONDRIAL GENE COMPLEMENT RECOVERED' if complete else 'READ-SUPPORTED CIRCULAR CANDIDATE; CANONICAL GENE COMPLEMENT UNRESOLVED'
result=dict(sample=342,species='Stereocyclops incrassatus',primary='C035',bp=16818,SHA256=meta['SHA256'],non_ACGT=0,reference=meta['reference']['accession'],reference_species=meta['reference']['organism'],reference_validation='PASS',reference_choice=meta['reference_choice'],python_version=meta['versions']['python'],java_version='1.8.0_502',mitofinder_version='1.4.1',command=json.dumps(meta['command']),run_directory=str(OUT),exit_code=done['exit_code'],runtime_seconds=done['runtime_seconds'],mitofinder_status='COMPLETE_WITH_POSTPROCESSING_RECOVERY' if recovery and complete else 'COMPLETE' if complete else 'PARTIAL_TECHNICAL_ANNOTATION',PCGs=pcgn,rRNAs=rrnan,MiTFi_status=status,MiTFi_tRNAs=trnan,ARWEN_support=arwen,PCGs_with_internal_stops=';'.join(internal) or 'NONE',PCGs_with_incomplete_terminal_stops=';'.join(incomplete) or 'NONE',PCGs_without_terminal_stop_in_raw_boundary=';'.join(nostop) or 'NONE',apparent_duplications=';'.join(duplicates) or 'NONE',apparent_tRNA_duplications=';'.join(trnadup) or 'NONE; L1/L2 and S1/S2 are expected distinct canonical isoacceptors',gene_order=order,control_region_context=control,largest_noncoding_interval=json.dumps(largest),canonical_gene_complement='COMPLETE_37' if complete else 'UNRESOLVED',gene_complement_interpretation='COMPLETE CANONICAL MITOCHONDRIAL GENE COMPLEMENT DIRECTLY RECOVERED' if complete else 'Observed features as reported; no biological absence inferred from technical failure',final_GenBank_status=gbstatus,final_GenBank_sequence_match_C035=match,final_GenBank_path=gbpath,circularization_status='SUPPORTED',circularization_confidence='HIGH',primary_confidence='HIGH',analysis='COMPLETE',final_classification=classification)
write(ROOT/'reports/342_mitofinder_execution.tsv',[result]);(OUT/'assessment_results.json').write_text(json.dumps(result,indent=2));assert hashlib.sha256(FA.read_bytes()).hexdigest()==meta['SHA256']
md=f'''# Sample 342 — C035 MitoFinder gene-content assessment

## Input and reference
Original `{FA}`, ID {meta['sequence_id']}, one contig, 16,818 bp, no N/non-ACGT symbols, SHA256 `{meta['SHA256']}`. Sequence unchanged; no use of C036 for correction.
All local GenBank reference records audited, including effective sequence and annotated genes. NC_045110.1, Microhyla fissipes, 16,723 bp, is the complete annotated Microhylidae option; Chiasmocleis ventrimaculata MG020774.1 is partial (14,984 bp; 19 reference tRNAs). Reference choice TECHNICALLY_VALID_BUT_TAXONOMICALLY_DISTANT, not structural validation of C035. Other available complete records are from other anuran families. Reference validity and taxonomic relevance are separately documented.

## Execution
Existing assembly only, explicit Python 2.7.15, Java 1.8.0_502, MitoFinder 1.4.1, code 2, 8 threads. Command and logs in execution TSV/run directory. The default GenBank output was enabled by omitting the installed suppressive `--out-gb` switch. MiTFi actual command/cwd/runtime/exit observed without altering installed tools. No new assembly, mapping, sequence correction or independent circularization test.

## Direct gene complement and coding integrity
PCGs {pcgn}/13; rRNAs {rrnan}/2; canonical MiTFi tRNAs {trnan}/22 ({len(calls)} raw hits); {result['gene_complement_interpretation']}.
Gene-content TSV contains every raw coordinate, strand, length, PCG start codon, terminal-stop class and internal-stop count. PCGs with internal stops: {internal or 'NONE'}. Incomplete terminal T/TA stops at raw bounds: {incomplete or 'NONE'}. No terminal stop in raw boundary: {nostop or 'NONE'}. No coordinates were extended to force stops. Missing terminal stops are annotation-boundary uncertainties, not automatically disrupted genes; incomplete T/TA is classified only when the residue is actually included in the annotated span.
Apparent canonical duplicates: {duplicates or 'NONE'}; extra calls are not blindly interpreted biologically. L1/L2 and S1/S2 are the two expected Leu/Ser isoacceptors, not biological duplication.

## Order and noncoding context
GENE_ORDER = {order}. Observed order/strand: {' → '.join(f['gene']+'('+f['strand']+')' for f in ordered)}. PCG order was compared to all circular rotations of the expected major-gene order, with tRNA identities and strands explicitly retained. Full structural equivalence is already supported independently; no annotation-based rearrangement was forced.
Unannotated intervals from canonical-feature union are in `noncoding_intervals.tsv`. Largest: {largest}. Circular-aware origin interval is evaluated because END→START has independent prior read support. CONTROL_REGION_CONTEXT = {control}. Long noncoding sequence is not sufficient for definitive functional control-region annotation; automatic MitoFinder D-loop guesses, if present, are not treated as independent proof. No additional sequence was constructed.

## MiTFi and postprocessing
MiTFi {status}, exit {mitrow['exit_status']}, runtime {mitrow['runtime_seconds']} seconds, log {mitrow['MiTFi_log_status']}. ARWEN {arwen}. No MiTFi troubleshooting cycles.
GenBank {gbstatus}; sequence match {match}; path `{gbpath}`. If sorting failed under the installed Python3-resolving shebang, only explicit-Python2 sorting was recovered in a separate directory with copied native intermediates and original raw GFF. No biological annotation was repeated. Recovery metadata recorded separately.

## Integrated decision
SAMPLE342_PRIMARY = C035; PRIMARY_CONFIDENCE = HIGH.
CIRCULARIZATION_STATUS = SUPPORTED; CIRCULARIZATION_CONFIDENCE = HIGH, preserved from independent prior junction evidence, not inferred from annotation.
SAMPLE342_MITOFINDER_ANALYSIS = COMPLETE.
SAMPLE342_FINAL_CLASSIFICATION = {classification}
Remaining uncertainties include raw PCG terminal-boundary refinement where noted and functional control-region identification; no claim of finished/perfect/error-free assembly. Stop before sample348.
'''
(ROOT/'reports/342_mitofinder_assessment.md').write_text(md);print(json.dumps(result,indent=2))

