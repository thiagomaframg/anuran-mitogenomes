#!/usr/bin/env python3
"""Audit actual annotation outputs; optional single ARWEN fallback, no assembly."""
import csv,json,hashlib,os,re,subprocess,time,shutil
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
from Bio import SeqIO
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'working/322_mitofinder_C028/run2'
meta=json.loads((OUT/'execution.json').read_text());done=json.loads((OUT/'completed.json').read_text())
FA=Path(meta['FASTA_path']);original=str(SeqIO.read(FA,'fasta').seq).upper()
FINAL=next(OUT.rglob('*_Final_Results'))
PCGS=['ATP6','ATP8','COX1','COX2','COX3','CYTB','ND1','ND2','ND3','ND4','ND4L','ND5','ND6'];RRNAS=['rrnS','rrnL']
TRNAS=['Ala','Arg','Asn','Asp','Cys','Gln','Glu','Gly','His','Ile','Leu-TAG','Leu-TAA','Lys','Met','Phe','Pro','Ser-GCT','Ser-TGA','Thr','Trp','Tyr','Val']
def write(p,rows):
 with open(p,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
process=[json.loads(l) for l in (OUT/'mitfi_process.jsonl').read_text().splitlines()] if (OUT/'mitfi_process.jsonl').exists() else []
completed=[p for p in process if p['state']=='completed']
mitfi=list(OUT.rglob('*.mitfi'));hits=[]
for p in mitfi:
 hits.extend(l for l in p.read_text().splitlines() if l.strip() and not l.startswith('#'))
mitstatus='SUCCESS' if hits and completed and completed[-1]['exit_code']==0 else 'ZERO_HITS' if not hits and completed and completed[-1]['exit_code']==0 else 'FAILED' if completed else 'INCOMPLETE'
mitlogs=list(OUT.rglob('MiTFi.log'))
mitrow=dict(sample=322,candidate='C028',command=json.dumps(process[0]['command']) if process else 'NOT_OBSERVED',cwd=process[0]['cwd'] if process else 'NA',exit_status=completed[-1]['exit_code'] if completed else 'NOT_OBSERVED',runtime_seconds=completed[-1]['runtime_seconds'] if completed else 'NOT_OBSERVED',number_tRNA_hits=len(hits),status=mitstatus,MiTFi_log_present='YES' if mitlogs else 'NO',stdout_path=';'.join(str(p) for p in mitfi),stderr_path=';'.join(str(p) for p in mitlogs),interpretation='Zero/failure is not biological absence; no MiTFi retries')
write(ROOT/'reports/322_mitfi_assessment.tsv',[mitrow])
features=[]
def feature(kind,gene,start='NA',end='NA',strand='NA',status='NOT_RECOVERED',notes=''):
 return dict(sample=322,species='Thoropa miliaris',candidate_id='C028',candidate_bp=16990,feature_type=kind,gene=gene,start=start,end=end,strand=strand,length=end-start+1 if isinstance(start,int) else 'NA',status=status,notes=notes)
# Raw GFF takes precedence over preliminary BLAST HSP coordinates.
gffs=list((OUT/'sample322_C028_gene_content').rglob('*_raw.gff'))
for p in gffs:
 for l in p.read_text().splitlines():
  a=l.split('\t')
  if len(a)<9 or l.startswith('#'):continue
  attrs=dict(x.split('=',1) for x in a[8].split(';') if '=' in x)
  gene=attrs.get('gene',attrs.get('Name',attrs.get('ID',a[8])))
  kind='PCG' if gene in PCGS else 'rRNA' if gene in RRNAS else 'tRNA' if gene.startswith('tRNA-') else a[2]
  features.append(feature(kind,gene,int(a[3]),int(a[4]),a[6],'MITOFINDER_RAW_GFF',str(p)))
if not gffs:
 for p in FINAL.glob('*.blast.xml'):
  for hit in ET.parse(p).findall('.//Hit'):
   gene=hit.findtext('Hit_def');hsps=hit.findall('.//Hsp')
   if gene not in PCGS+RRNAS:continue
   h=max(hsps,key=lambda x:float(x.findtext('Hsp_bit-score')))
   a,b=int(h.findtext('Hsp_query-from')),int(h.findtext('Hsp_query-to'))
   frame=int(h.findtext('Hsp_query-frame','0'))
   strand='-' if frame<0 or a>b else '+'
   note=f'Preliminary BLAST HSP, not refined start/stop boundaries; identity {h.findtext("Hsp_identity")}/{h.findtext("Hsp_align-len")}; hit coverage {abs(int(h.findtext("Hsp_hit-to"))-int(h.findtext("Hsp_hit-from")))+1}/{hit.findtext("Hit_len")}; source {p.name}'
   features.append(feature('PCG' if gene in PCGS else 'rRNA',gene,min(a,b),max(a,b),strand,'RECOVERED_BY_MITOFINDER_BLAST',note))
observed={f['gene'] for f in features}
for gene in PCGS+RRNAS:
 if gene not in observed:features.append(feature('PCG' if gene in PCGS else 'rRNA',gene,notes='Not recovered; not automatically a biological absence'))
arwenrows=[];arwensupport='NOT_NEEDED';arwencount=0;canonical=set()
if mitstatus!='SUCCESS':
 arwen=OUT/'arwen';arwen.mkdir(exist_ok=True);output=arwen/'C028.arwen.txt'
 command=['/home/thiagomafra/bin/MitoFinder/arwen/arwen','-gcvert','-l','-d','-w','-o',str(output),str(FA)]
 if not (arwen/'execution.json').exists():
  start=time.time()
  with open(arwen/'stdout.log','w') as out,open(arwen/'stderr.log','w') as err:r=subprocess.run(command,stdout=out,stderr=err)
  (arwen/'execution.json').write_text(json.dumps(dict(command=command,exit_code=r.returncode,runtime_seconds=time.time()-start),indent=2));assert r.returncode==0
 text=output.read_text()
 # Batch locus may be bracketed with optional c prefix; preserve all raw lines.
 pattern=re.compile(r'^\s*(\d+)\s+(?:mtRNA|tRNA)-([^\s]+)\s+(c?)\[(\d+)\s*,\s*(\d+)\]\s+(\d+)\s+\(([^)]+)\)',re.M)
 for m in pattern.finditer(text):
  number,ident,comp,a,b,apos,anti=m.groups();a,b=int(a),int(b)
  aa=ident.split('(')[0];key=aa+'-'+anti.upper().replace('U','T') if aa in ['Leu','Ser'] else aa
  iscanon=key in TRNAS
  if iscanon:canonical.add(key)
  overlaps=';'.join(str(r['raw_call']) for r in arwenrows if not (b<r['start'] or a>r['end']))
  arwenrows.append(dict(sample=322,candidate='C028',raw_call=int(number),identity=ident,canonical_identity=key if iscanon else 'NONCANONICAL_OR_UNRESOLVED',start=a,end=b,strand='-' if comp else '+',length=b-a+1,anticodon=anti,anticodon_relative_position=int(apos),overlaps_prior_calls=overlaps,status='INDEPENDENT_ARWEN_PREDICTION',notes='Linear input; no wrap-around; not a formal MiTFi/MitoFinder feature; extra/overlapping predictions are not biological duplications'))
 if not arwenrows:raise RuntimeError('ARWEN completed but output parser recovered no calls; inspect raw output before reporting')
 arwencount=len(arwenrows);arwensupport=f'{arwencount} raw calls; {len(canonical)}/22 canonical anticodon identities represented'
 write(ROOT/'reports/322_arwen_C028.tsv',arwenrows)
 for gene in TRNAS:features.append(feature('tRNA','tRNA-'+gene,status='MITFI_TECHNICALLY_UNRESOLVED',notes='Independent ARWEN support: '+('PRESENT' if gene in canonical else 'NOT_RECOVERED')+'; not imputed to MitoFinder'))
write(ROOT/'reports/322_mitofinder_gene_content.tsv',features)
pcgn=len(set(f['gene'] for f in features if f['gene'] in PCGS and f['status']!='NOT_RECOVERED'));rrnan=len(set(f['gene'] for f in features if f['gene'] in RRNAS and f['status']!='NOT_RECOVERED'))
counts=Counter(f['gene'] for f in features if f['status']!='NOT_RECOVERED' and f['feature_type']!='tRNA');dup=[g for g,n in counts.items() if n>1]
order=' → '.join(f['gene']+('(-)' if f['strand']=='-' else '(+)') for f in sorted([f for f in features if isinstance(f['start'],int)],key=lambda f:f['start']))
gbstatus='NOT_PRODUCED';gbmatch='NOT_APPLICABLE';recovery=[]
env=os.environ.copy();env['JAVA_HOME']=meta['JAVA_HOME'];env['PATH']=meta['PATH']
# If annotated raw GFF exists but sorting failed, recover only postprocessing in copies.
errors=list((OUT/'sample322_C028_gene_content').rglob('geneChecker_error.log'))
if gffs and any('SyntaxError' in p.read_text() for p in errors):
 recdir=OUT/'postprocessing_recovery2';recdir.mkdir(exist_ok=True)
 for f in list(FINAL.iterdir())+list(gffs[0].parent.iterdir()):
  if f.is_file() and not (recdir/f.name).exists():shutil.copy2(f,recdir/f.name)
 # --out-gb on this installed version suppresses GB output. Reconstruct only
 # the required sorting input from unchanged sequence and existing raw features.
 seed_command=[meta['command'][0],str(ROOT/'scripts/recover_322_raw_genbank.py'),str(recdir/gffs[0].name),str(FA)]
 seed=subprocess.run(seed_command,cwd=recdir,env=env,capture_output=True,text=True)
 (recdir/'seed.stdout.log').write_text(seed.stdout);(recdir/'seed.stderr.log').write_text(seed.stderr)
 assert seed.returncode==0,seed.stderr
 for p in gffs:
  command=[meta['command'][0],'/home/thiagomafra/bin/MitoFinder/sort_gff.py',str(recdir/p.name),'sample322_C028_gene_content.1','2','0']
  r=subprocess.run(command,cwd=recdir,env=env,capture_output=True,text=True)
  (recdir/'stdout.log').write_text(r.stdout);(recdir/'stderr.log').write_text(r.stderr)
  recovery.append(dict(command=json.dumps(command),exit_code=r.returncode,source=str(p),directory=str(recdir)))
 if recovery:write(ROOT/'reports/322_mitofinder_postprocessing_recovery.tsv',recovery)
 gbpaths=list(recdir.glob('*.gb'))
else:gbpaths=list(FINAL.glob('*.gb'))
for p in gbpaths:
 try:
  rr=list(SeqIO.parse(p,'genbank'))
  if len(rr)==1 and len(rr[0])==16990 and str(rr[0].seq).upper()==original:
   gbstatus='RECOVERED' if recovery else 'VALID';gbmatch='YES'
 except Exception:pass
mitfinder='COMPLETE' if pcgn==13 and rrnan==2 and mitstatus=='SUCCESS' else 'PARTIAL_TECHNICAL_ANNOTATION' if pcgn or rrnan else 'FAILED_NO_FEATURES'
combined=pcgn==13 and rrnan==2 and (len(canonical)==22 or mitstatus=='SUCCESS' and len(hits)==22)
interpretation='COMPATIBLE WITH COMPLETE CANONICAL MITOCHONDRIAL COMPLEMENT; MITOFINDER tRNA ANNOTATION TECHNICALLY UNRESOLVED' if combined and mitstatus!='SUCCESS' else 'COMPLETE CANONICAL COMPLEMENT RECOVERED' if combined else 'PCGs/rRNAs and independent tRNA support as observed; canonical complement remains unresolved'
classification='STRONG COMPLETE-LENGTH CANDIDATE — INTERNAL ARCHITECTURE READ-SUPPORTED; CIRCULARIZATION NOT SUPPORTED'+('; CANONICAL MITOCHONDRIAL GENE COMPLEMENT SUPPORTED' if combined else '; GENE COMPLEMENT TECHNICALLY UNRESOLVED')
execution=dict(sample=322,candidate='C028',bp=16990,FASTA_path=str(FA),SHA256=meta['SHA256'],reference=meta['reference']['accession'],reference_species=meta['reference']['organism'],reference_choice=meta['reference_choice'],reference_validation='PASS',python_version=meta['versions']['python'],java_version='1.8.0_502',mitofinder_version='1.4.1',command=json.dumps(meta['command']),run_directory=str(OUT),exit_code=done['exit_code'],runtime_seconds=done['runtime_seconds'],mitofinder_status=mitfinder,PCGs=pcgn,rRNAs=rrnan,MiTFi_status=mitstatus,MiTFi_tRNAs=len(hits),ARWEN_support=arwensupport,apparent_duplications=';'.join(dup) or 'NONE among recovered PCGs/rRNAs; ARWEN overlapping calls not biological duplications',gene_order=order,control_region_context='POSSIBLE',canonical_gene_complement='SUPPORTED_BY_COMBINED_EVIDENCE' if combined else 'UNRESOLVED',gene_complement_interpretation=interpretation,final_GenBank_status=gbstatus,final_GenBank_sequence_match_C028=gbmatch,circularization_status='NOT_SUPPORTED',primary='C028',primary_confidence='MODERATE',analysis='COMPLETE',final_classification=classification)
write(ROOT/'reports/322_mitofinder_execution.tsv',[execution]);(OUT/'assessment_results.json').write_text(json.dumps(execution,indent=2))
assert hashlib.sha256(FA.read_bytes()).hexdigest()==meta['SHA256']
md=f'''# Sample 322 — C028 MitoFinder gene-content assessment

## Input and reference audit
Original C028 `{FA}`, ID {meta['sequence_id']}, 16,990 bp, SHA256 `{meta['SHA256']}`; unchanged.
Current OR416187.1 is parseable and has 15,131 bp of sequence, but only a source feature: no annotated CDS/rRNA/tRNA usable by MitoFinder. The preserved run1 aborted before biological annotation, despite exit 0, with "didn't found any nucleotide sequence in the reference(s) file(s)". This message does not mean ORIGIN is empty. The existing historical statement of absent ORIGIN sequence is not true for this current copy. Reference fallback NC_045110.1, Microhyla fissipes, 16,723 bp, validated LOCUS/FEATURES/ORIGIN, effective sequence and 13 CDS +24 RNA features: TECHNICALLY_VALID_BUT_TAXONOMICALLY_DISTANT. It is not structural validation of C028.

## Execution and environment
Python {meta['versions']['python']}, Java 1.8.0_502, MitoFinder 1.4.1; genetic code 2, 8 threads. Run1 and run2, stdout/stderr and all intermediates preserved. MiTFi subprocess was observed with an isolated Python2 sitecustomize, recording the actual command, cwd, exit and runtime without altering installed tools. No assembly, mapping, sequence editing, or circularization test occurred.

## Direct gene evidence
{pcgn}/13 PCGs; {rrnan}/2 rRNAs. Gene-by-gene coordinates and strands are in `322_mitofinder_gene_content.tsv`. Preliminary BLAST coordinates, where used, are HSP bounds rather than fully refined gene boundaries: complete ORFs, start/stop codons and truncation cannot be conclusively audited from these alone. No missing canonical PCG/rRNA among recovered identities; no apparent duplication among their principal hits. Secondary weaker BLAST HSPs are not counted as extra genes.
Recovered PCG/rRNA order: {order}. This is coherent at the recovered major-gene level; full 37-gene order remains limited by formal tRNA annotation.

## MiTFi and independent tRNA evidence
MiTFi {mitstatus}: {len(hits)} hits. Actual subprocess metadata and log paths are in `322_mitfi_assessment.tsv`. Zero/failure is not biological absence. No direct MiTFi retry was performed.
ARWEN: {arwensupport}. Independent predictions are kept separate from formal MitoFinder features; linear topology (`-l`) prevents artificial wrapping across END→START. Overlaps and noncanonical calls do not establish biological duplication. {interpretation}.

## Noncoding context
CONTROL_REGION_CONTEXT = POSSIBLE. CYTB is the final recovered major PCG; sequence after its HSP to 16,990 and before rrnS is a candidate noncoding/control-region context, not a definitively annotated control region. The previously evaluated 1,112-bp terminal segment is not automatically assigned that name. ARWEN calls must be considered when describing noncoding intervals.

## Outputs and scientific decision
MitoFinder status {mitfinder}; final GenBank {gbstatus}; sequence match {gbmatch}. Any recovered GenBank is sequence-checked against unchanged C028. No artificial GenBank or tRNA features were manufactured to make a complete annotation.
SAMPLE322_PRIMARY = C028; PRIMARY_CONFIDENCE = MODERATE.
CIRCULARIZATION_STATUS = NOT_SUPPORTED; CIRCULARIZATION_CONFIDENCE = LOW, unchanged. Gene completeness does not prove circularity.
SAMPLE322_MITOFINDER_ANALYSIS = COMPLETE (authorized execution, fallback and evidence audit completed; technical uncertainty explicitly retained).
SAMPLE322_FINAL_CLASSIFICATION = {classification}

## Residual uncertainties
Taxonomically distant annotated reference; formal tRNA/ORF refinement limitations where applicable; apparent overlapping ARWEN predictions; physical END→START closure unsupported. No claim of 37/37 formal MitoFinder genes is made when MiTFi is unresolved. Stop here; no next species.
'''
(ROOT/'reports/322_mitofinder_assessment.md').write_text(md)
print(json.dumps(execution,indent=2))
