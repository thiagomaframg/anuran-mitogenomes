#!/usr/bin/env python3
"""Validate local references and annotate unchanged C035, in a new isolated run."""
import os, csv, json, hashlib, subprocess, time, warnings
from pathlib import Path
from Bio import SeqIO
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'working/342_mitofinder_C035/run1'
PY='/home/thiagomafra/bin/anaconda3/envs/mitofinder_py2/bin/python'
MF='/home/thiagomafra/bin/MitoFinder/mitofinder'
FA=ROOT/'pilot/Stereocyclops incrassatus/novoplasty_unfiltered_optimization/seed_A/k21Circularized_assembly_1_CO784_342_unfiltered_Seed_A_k21.fasta'
def write(p,rows):
 with open(p,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
records=list(SeqIO.parse(FA,'fasta'))
assert len(records)==1 and len(records[0])==16818 and set(str(records[0].seq).upper())<=set('ACGT')
sha=hashlib.sha256(FA.read_bytes()).hexdigest()
assert not OUT.exists(), 'Preserve previous attempts: choose a new isolated run directory'
OUT.mkdir(parents=True)
audit=[]
files=set((ROOT/'references').rglob('*.gb'))|set((ROOT/'references').rglob('*.gbk'))
for name in ['OR416187.1','NC_045110.1']:
 files.update(p for p in ROOT.rglob(name+'*') if p.is_file() and p.suffix.lower() in ['.gb','.gbk','.genbank'])
for p in sorted(files):
 raw=p.read_text(errors='replace');error='';rr=[];notes=[]
 try:
  with warnings.catch_warnings(record=True) as ww:
   rr=list(SeqIO.parse(p,'genbank'));notes=[str(w.message) for w in ww]
 except Exception as e:error=str(e)
 for r in rr or [None]:
  seq=''
  try:seq=str(r.seq) if r is not None else ''
  except Exception as e:error+=' '+str(e)
  length=len(seq); valid=all(x in raw for x in ['LOCUS','FEATURES','ORIGIN']) and 12000<=length<=30000 and bool(seq) and set(seq.upper())<=set('ACGTRYSWKMBDHVN') and r is not None and bool(r.features)
  cds=sum(f.type=='CDS' for f in r.features) if r is not None else 0
  rna=sum(f.type in ['rRNA','tRNA'] for f in r.features) if r is not None else 0
  usable=valid and cds>0 and rna>0
  audit.append(dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),LOCUS='YES' if 'LOCUS' in raw else 'NO',FEATURES='YES' if 'FEATURES' in raw else 'NO',ORIGIN='YES' if 'ORIGIN' in raw else 'NO',sequence_present='YES' if seq else 'NO',sequence_bp=length,organism=r.annotations.get('organism','NA') if r else 'NA',accession=r.id if r else 'NA',parseable='YES' if rr else 'NO',validation='PASS' if valid else 'FAIL',CDS_features=cds,RNA_features=rna,taxonomic_relevance='SAME_FAMILY_MICROHYLIDAE_PARTIAL_REFERENCE' if r and r.id=='MG020774.1' else 'SAME_FAMILY_MICROHYLIDAE_COMPLETE_DISTANT_GENUS' if r and r.id=='NC_045110.1' else 'OTHER_ANURAN_FAMILY',mitofinder_reference_usable='YES' if usable else 'NO',notes='; '.join(notes+[error, 'Sequence present but lacks annotated gene features required by MitoFinder' if valid and not usable else ''])))
write(ROOT/'reports/342_mitofinder_reference_audit.tsv',audit)
preferred=[a for a in audit if a['accession']=='NC_045110.1' and a['validation']=='PASS' and a['mitofinder_reference_usable']=='YES']
fallback=[a for a in audit if a['accession']=='NC_045110.1' and a['validation']=='PASS' and a['mitofinder_reference_usable']=='YES']
if not preferred and not fallback:raise RuntimeError('No valid authorized GenBank reference; stopping before MitoFinder')
ref=(preferred or fallback)[0]
env=os.environ.copy();env['JAVA_HOME']='/usr/lib/jvm/java-8-openjdk-amd64';env['PATH']=env['JAVA_HOME']+'/bin:'+str(Path(PY).parent)+':'+env['PATH']
# Read-only subprocess observation, using isolated sitecustomize; installed tools unchanged.
env['PYTHONPATH']=str(ROOT/'scripts/322_mitofinder_observer')
env['MITFI_OBSERVER_LOG']=str(OUT/'mitfi_process.jsonl')
def capture(c):
 p=subprocess.run(c,env=env,capture_output=True,text=True);assert p.returncode==0,(c,p.stderr);return p.stdout+p.stderr
versions=dict(python=capture([PY,'--version']).strip(),java=capture([env['JAVA_HOME']+'/bin/java','-version']).strip(),java_path=capture(['which','java']).strip(),mitofinder=capture([PY,MF,'--version']).strip())
assert '2.7.' in versions['python'] and '1.8.' in versions['java'] and '1.4.1' in versions['mitofinder']
job='sample342_C035_gene_content'
command=[PY,MF,'-a',str(FA),'-r',ref['path'],'-j',job,'-p','8','-o','2']
meta=dict(sample=342,species='Stereocyclops incrassatus',candidate='C035',sequence_id=records[0].id,bp=16818,number_of_contigs=len(records),number_of_N=str(records[0].seq).upper().count('N'),number_of_non_ACGT_symbols=sum(x not in 'ACGT' for x in str(records[0].seq).upper()),FASTA_path=str(FA),SHA256=sha,reference=ref,reference_choice='TECHNICALLY_VALID_BUT_TAXONOMICALLY_DISTANT',versions=versions,command=command,cwd=str(OUT),JAVA_HOME=env['JAVA_HOME'],PATH=env['PATH'])
(OUT/'execution.json').write_text(json.dumps(meta,indent=2))
print('VALIDATION PASS',json.dumps(meta),flush=True)
if (OUT/'completed.json').exists():raise RuntimeError('Existing run already completed; do not overwrite it')
if (OUT/'stdout.log').exists():raise RuntimeError('Existing attempt found; preserve it and choose another run directory')
start=time.time()
with open(OUT/'stdout.log','w') as stdout,open(OUT/'stderr.log','w') as stderr:
 result=subprocess.run(command,cwd=OUT,env=env,stdout=stdout,stderr=stderr)
assert hashlib.sha256(FA.read_bytes()).hexdigest()==sha
(OUT/'completed.json').write_text(json.dumps(dict(exit_code=result.returncode,runtime_seconds=time.time()-start),indent=2))
print('MITOFINDER FINISHED',result.returncode,'seconds',time.time()-start,flush=True)


