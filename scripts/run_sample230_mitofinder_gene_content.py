#!/usr/bin/env python3
"""Run MitoFinder only for C044 and Option 1 gene-content comparison.

The historical 16,397-bp core has a complete recoverable annotation and is
deliberately not rerun.  Inputs below are single-record FASTAs copied byte for
byte into new run directories.  This script makes no structural inference.
"""
import csv, hashlib, os, shutil, subprocess
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
PY2='/home/thiagomafra/bin/anaconda3/envs/mitofinder_py2/bin/python'
MITOFINDER='/home/thiagomafra/bin/MitoFinder/mitofinder'
JAVA_HOME='/usr/lib/jvm/java-8-openjdk-amd64'
REFERENCE=ROOT/'references/co784_mitofinder/OP572192.1.gb'
OUT=ROOT/'working/230_mitofinder_gene_content'
CANDIDATES={
 'C044_17686':'pilot/Nyctimantis brunoi/novoplasty_unfiltered_optimization/seed_B/k45Option_1_CO784_230_unfiltered_Seed_B_k45.fasta',
 'OPTION1_18776':'pilot/Nyctimantis_brunoi/candidates/Option_1.fasta',
}
def fasta_stats(path):
 records=[]; header=None; seq=[]
 for line in path.read_text().splitlines():
  if line.startswith('>'):
   if header is not None: records.append((header,''.join(seq)))
   header=line[1:].strip(); seq=[]
  else: seq.append(line.strip())
 if header is not None: records.append((header,''.join(seq)))
 return records
def reference_validation():
 text=REFERENCE.read_text(); locus=next((x for x in text.splitlines() if x.startswith('LOCUS')), '')
 sequence=''.join(x.strip().replace(' ','') for x in text.split('ORIGIN',1)[1].split('//',1)[0].splitlines()[1:]) if 'ORIGIN' in text else ''
 sequence=''.join(c for c in sequence if c.upper() in 'ACGTN')
 return bool(locus and 'FEATURES' in text and 'ORIGIN' in text and len(sequence)>12000),len(sequence)
def main():
 valid,rlen=reference_validation()
 if not valid: raise SystemExit('Reference validation failed')
 OUT.mkdir(parents=True,exist_ok=True); rows=[]
 for candidate,source in CANDIDATES.items():
  src=ROOT/source; records=fasta_stats(src)
  if len(records)!=1: raise SystemExit(f'{candidate} is not single-contig; refusing concatenation')
  header,seq=records[0]; run=OUT/candidate/'run1'
  if run.exists(): raise SystemExit(f'Preserving existing run: {run}')
  run.mkdir(parents=True); staged=run/'main_contig_exact.fasta'; shutil.copyfile(src,staged)
  source_hash=hashlib.sha256(src.read_bytes()).hexdigest(); staged_hash=hashlib.sha256(staged.read_bytes()).hexdigest()
  if source_hash!=staged_hash: raise SystemExit('Staged FASTA hash mismatch')
  (run/'input_provenance.tsv').write_text('candidate\tFASTA_path\tnumber_of_contigs\tmain_contig_id\tmain_contig_length\ttotal_FASTA_length\tSHA256_source\tSHA256_staged\n'+f'{candidate}\t{source}\t1\t{header.split()[0]}\t{len(seq)}\t{len(seq)}\t{source_hash}\t{staged_hash}\n')
  shim=run/'python2_shim'; shim.mkdir(); (shim/'python2').symlink_to(PY2)
  env=os.environ.copy(); env['JAVA_HOME']=JAVA_HOME; env['PATH']=f'{shim}:{JAVA_HOME}/bin:'+env['PATH']
  job=f'sample230_{candidate}_gene_content'; command=[PY2,MITOFINDER,'-a',str(staged),'-r',str(REFERENCE),'-j',job,'-p','8','-o','2','--out-gb']
  with open(run/'run.log','w') as log:
   log.write('JAVA_HOME='+JAVA_HOME+'\nCOMMAND='+' '.join(command)+'\n'); log.flush()
   code=subprocess.run(command,cwd=run,env=env,stdout=log,stderr=subprocess.STDOUT).returncode
  raws=list(run.rglob('*_raw.gff')); gffs=[p for p in run.rglob('*.gff') if not p.name.endswith('_raw.gff')]; gbs=list(run.rglob('*.gb')); tbls=list(run.rglob('*.tbl')); mitfi=list(run.rglob('*.mitfi'))
  rows.append(dict(candidate=candidate,FASTA_path=source,number_of_contigs=1,main_contig_length=len(seq),total_FASTA_length=len(seq),SHA256=source_hash,MITOFINDER_REFERENCE='OP572192.1.gb',REFERENCE_SPECIES='Trachycephalus coriaceus',REFERENCE_LENGTH=rlen,REFERENCE_VALIDATION='PASS',JAVA_HOME=JAVA_HOME,java_version='1.8.0_502',exit_code=code,status='COMPLETE_RAW_GFF' if raws else 'FAILED_OR_PARTIAL',run_directory=str(run.relative_to(ROOT)),raw_gff=';'.join(str(x.relative_to(ROOT)) for x in raws),gff=';'.join(str(x.relative_to(ROOT)) for x in gffs),genbank=';'.join(str(x.relative_to(ROOT)) for x in gbs),tbl=';'.join(str(x.relative_to(ROOT)) for x in tbls),mitfi=';'.join(str(x.relative_to(ROOT)) for x in mitfi),notes='Gene-content comparison only; source FASTA is single-contig and staged byte-for-byte; no concatenation or structural validation.'))
 with open(ROOT/'reports/230_mitofinder_execution.tsv','w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t'); w.writeheader(); w.writerows(rows)
if __name__=='__main__': main()
