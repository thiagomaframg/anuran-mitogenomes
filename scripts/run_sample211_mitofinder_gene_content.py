#!/usr/bin/env python3
"""MitoFinder gene-content comparison only for sample-211 representatives.

Each input is an exact copy of the designated main contig from its preserved
multi-FASTA (or C001's sole contig).  No contigs are concatenated, no bases are
edited, and no structural inference is made by this script.
"""
import csv, hashlib, os, re, shutil, subprocess
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
PY2='/home/thiagomafra/bin/anaconda3/envs/mitofinder_py2/bin/python'
MITOFINDER='/home/thiagomafra/bin/MitoFinder/mitofinder'
JAVA_HOME='/usr/lib/jvm/java-8-openjdk-amd64'
REF=ROOT/'references/co784_mitofinder/OP572192.1.gb'
OUT=ROOT/'working/211_mitofinder_gene_content'
CANDIDATES={
 'H001':('pilot/Trachycephalus_mesophaeus/novoplastyContigs_1_Tmesophaeus_CO065_R0001.fasta','Contig01+26039641'),
 'C049':('pilot/Trachycephalus_mesophaeus/novoplasty_unfiltered_validation/seed_A/k33Contigs_1_CO065_211_unfiltered_seed_A_k33.fasta','Contig04+34929872'),
 'C048':('pilot/Trachycephalus_mesophaeus/novoplasty_unfiltered_validation/seed_A/k21Contigs_1_CO065_211_unfiltered_seed_A_k21.fasta','Contig05+34929872'),
 'C001':('pilot/Trachycephalus mesophaeus/novoplasty_unfiltered_optimization/seed_B/k51Circularized_assembly_1_CO784_211_unfiltered_Seed_B_k51.fasta','Contig1'),
}

def fasta(path):
 out=[]; name=None; seq=[]
 for x in Path(path).read_text().splitlines():
  if x.startswith('>'):
   if name is not None: out.append((name,''.join(seq)))
   name=x[1:].strip(); seq=[]
  else: seq.append(x.strip())
 if name is not None: out.append((name,''.join(seq)))
 return out

def ref_valid():
 t=REF.read_text()
 locus=next((x for x in t.splitlines() if x.startswith('LOCUS')), '')
 seq=''.join(re.findall(r'[acgtn]+',t.split('ORIGIN',1)[1].split('//',1)[0],re.I)) if 'ORIGIN' in t else ''
 return bool(locus and 'FEATURES' in t and 'ORIGIN' in t and len(seq)>12000),locus,len(seq)

def main():
 OUT.mkdir(parents=True,exist_ok=True)
 valid,locus,rlen=ref_valid()
 if not valid: raise SystemExit('Reference validation failed')
 rows=[]
 for candidate,(source,main_id) in CANDIDATES.items():
  source_path=ROOT/source; records=fasta(source_path)
  selected=[(h,s) for h,s in records if h.split()[0]==main_id]
  if len(selected)!=1: raise ValueError(f'{candidate}: main record not unique')
  header,seq=selected[0]
  # Preserve the interrupted direct-attempt directory (OUT/candidate) and
  # use a fresh immutable run directory for the controlled execution.
  run=OUT/candidate/'run1'; run.mkdir(parents=True,exist_ok=False)
  inp=run/'main_contig_exact.fasta'
  inp.write_text(f'>{header}\n{seq}\n')
  (run/'input_provenance.tsv').write_text('candidate\tFASTA_path\tnumber_of_contigs\tmain_contig_id\tmain_contig_length\ttotal_FASTA_length\tSHA256_source\n'+f'{candidate}\t{source}\t{len(records)}\t{main_id}\t{len(seq)}\t{sum(len(s) for _,s in records)}\t{hashlib.sha256(source_path.read_bytes()).hexdigest()}\n')
  shim=run/'python2_shim'; shim.mkdir(exist_ok=True)
  link=shim/'python2'
  if link.exists() or link.is_symlink(): link.unlink()
  link.symlink_to(PY2)
  env=os.environ.copy(); env['JAVA_HOME']=JAVA_HOME; env['PATH']=f'{shim}:{JAVA_HOME}/bin:'+env['PATH']
  cmd=[PY2,MITOFINDER,'-a',str(inp),'-r',str(REF),'-j',f'sample211_{candidate}_gene_content','-p','8','-o','2','--out-gb']
  log=run/'run.log'
  with open(log,'w') as fh:
   fh.write('JAVA_HOME='+JAVA_HOME+'\nCOMMAND='+' '.join(cmd)+'\n')
   fh.flush(); p=subprocess.run(cmd,cwd=run,env=env,stdout=fh,stderr=subprocess.STDOUT)
  raw=list(run.rglob('*_raw.gff')); gb=list(run.rglob('*.gb')); tbl=list(run.rglob('*.tbl')); mitfi=list(run.rglob('*.mitfi'))
  rows.append(dict(candidate=candidate,FASTA_path=source,number_of_contigs=len(records),main_contig_length=len(seq),total_FASTA_length=sum(len(s) for _,s in records),SHA256=hashlib.sha256(source_path.read_bytes()).hexdigest(),MITOFINDER_REFERENCE='OP572192.1',REFERENCE_LENGTH=rlen,REFERENCE_VALIDATION='PASS',JAVA_HOME=JAVA_HOME,exit_code=p.returncode,status=('COMPLETE' if raw else 'FAILED_OR_PARTIAL'),run_directory=str(run.relative_to(ROOT)),raw_gff=';'.join(str(x.relative_to(ROOT)) for x in raw),genbank=';'.join(str(x.relative_to(ROOT)) for x in gb),tbl=';'.join(str(x.relative_to(ROOT)) for x in tbl),mitfi=';'.join(str(x.relative_to(ROOT)) for x in mitfi),notes='Gene-content comparison only; main contig copied exactly from preserved multi-FASTA; no contigs concatenated.'))
 with open(ROOT/'reports/211_mitofinder_execution.tsv','w',newline='') as fh:
  fields=list(rows[0]); w=csv.DictWriter(fh,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)

if __name__=='__main__': main()
