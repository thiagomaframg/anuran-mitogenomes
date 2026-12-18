#!/usr/bin/env python3
"""MitoFinder gene-content-only comparison for sample 164 structural groups.

Each run receives only the preserved main contig that defines its group.  The
source multi-contig FASTAs and all auxiliary contigs remain untouched and are
never concatenated.  This script makes no inference about structure or
circularization.
"""
import csv, hashlib, os, shutil, subprocess, sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
PY2='/home/thiagomafra/bin/anaconda3/envs/mitofinder_py2/bin/python'
MITOFINDER='/home/thiagomafra/bin/MitoFinder/mitofinder'
JAVA_HOME='/usr/lib/jvm/java-8-openjdk-amd64'
REFERENCE=ROOT/'references/co784_mitofinder/NC_045110.1.gb'
OUT=ROOT/'working/164_mitofinder_gene_content'
CANDIDATES={
 'G01':('C063','pilot/Chiasmocleis schubarti/novoplasty_unfiltered_optimization/seed_A/k33Contigs_1_CO784_164_unfiltered_Seed_A_k33.fasta'),
 'G02':('C009','pilot/Chiasmocleis schubarti/novoplasty_unfiltered_optimization/seed_A/k21Contigs_1_CO784_164_unfiltered_Seed_A_k21.fasta'),
 'G03':('C065','pilot/Chiasmocleis schubarti/novoplasty_unfiltered_optimization/seed_B/k21Contigs_1_CO784_164_unfiltered_Seed_B_k21.fasta'),
 'G04':('C071','pilot/Chiasmocleis schubarti/novoplasty_unfiltered_optimization/seed_C/k33Contigs_1_CO784_164_unfiltered_Seed_C_k33.fasta'),
 'G05':('C064','pilot/Chiasmocleis schubarti/novoplasty_unfiltered_optimization/seed_A/k39Contigs_1_CO784_164_unfiltered_Seed_A_k39.fasta'),
}
IUPAC=set('ACGTRYSWKMBDHVN')
def fasta(path):
 out=[]; h=None; s=[]
 for line in path.read_text().splitlines():
  if line.startswith('>'):
   if h is not None: out.append((h,''.join(s)))
   h=line[1:].strip(); s=[]
  else: s.append(line.strip())
 if h is not None: out.append((h,''.join(s)))
 return out
def ref_validation():
 text=REFERENCE.read_text()
 loc=next((x for x in text.splitlines() if x.startswith('LOCUS')), '')
 seq=''
 if 'ORIGIN' in text:
  seq=''.join(c for c in text.split('ORIGIN',1)[1].split('//',1)[0].upper() if c in 'ACGTN')
 valid=bool(loc and 'FEATURES' in text and 'ORIGIN' in text and 12000 <= len(seq) <= 25000)
 return valid,len(seq),loc
def main():
 valid,rlen,locus=ref_validation()
 if not valid: raise SystemExit('Reference validation failed: '+locus)
 java=subprocess.run([JAVA_HOME+'/bin/java','-version'],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
 jline=(java.stderr or java.stdout).splitlines()[0] if (java.stderr or java.stdout) else 'UNKNOWN'
 if java.returncode or '1.8.' not in jline: raise SystemExit('Java 8 validation failed: '+jline)
 OUT.mkdir(parents=True,exist_ok=True); rows=[]
 requested=set(sys.argv[1:]) if len(sys.argv)>1 else set(CANDIDATES)
 unknown=requested-set(CANDIDATES)
 if unknown: raise SystemExit('Unknown group(s): '+','.join(sorted(unknown)))
 for group,(candidate,rel) in CANDIDATES.items():
  if group not in requested: continue
  src=ROOT/rel; records=fasta(src); header,seq=max(records,key=lambda z:len(z[1]))
  main_non=''.join(sorted(set(seq.upper())-IUPAC)) or 'NONE'
  full_non=''.join(sorted(set(''.join(x[1] for x in records).upper())-IUPAC)) or 'NONE'
  if main_non!='NONE':
   rows.append(dict(group=group,candidate=candidate,FASTA_path=rel,number_of_contigs=len(records),main_contig_id=header.split()[0],main_contig_length=len(seq),total_FASTA_length=sum(len(x[1]) for x in records),SHA256=hashlib.sha256(seq.encode()).hexdigest(),non_IUPAC_characters_main=main_non,non_IUPAC_characters_full_FASTA=full_non,MITOFINDER_REFERENCE='NC_045110.1.gb',REFERENCE_SPECIES='Microhyla fissipes',REFERENCE_LENGTH=rlen,REFERENCE_VALIDATION='PASS',JAVA_HOME=JAVA_HOME,java_version=jline,exit_code='NA',status='BLOCKED_NON_IUPAC_MAIN_CONTIG',run_directory='NA',raw_gff='NA',gff='NA',genbank='NA',tbl='NA',mitfi='NA',notes='No sanitization performed; main contig blocked before MitoFinder.'))
   continue
  groupdir=OUT/group
  n=1
  while (groupdir/f'run{n}').exists(): n+=1
  run=groupdir/f'run{n}'
  run.mkdir(parents=True)
  # The staged nucleotide string is exactly the selected source main-contig
  # string; auxiliary contigs are not present in this derived input.
  staged=run/'main_contig_exact.fasta'
  staged.write_text('>'+header+'\n'+seq+'\n')
  seqhash=hashlib.sha256(seq.encode()).hexdigest()
  staged_seq=fasta(staged)[0][1]
  if staged_seq != seq or hashlib.sha256(staged_seq.encode()).hexdigest()!=seqhash: raise SystemExit('Main-contig sequence provenance mismatch')
  with (run/'input_provenance.tsv').open('w',newline='') as h:
   w=csv.DictWriter(h,fieldnames=['group','candidate','source_FASTA','number_of_source_contigs','source_main_contig_id','source_main_contig_length','source_total_fasta_length','main_contig_sequence_SHA256','staged_sequence_SHA256','full_FASTA_non_IUPAC','main_contig_non_IUPAC','provenance_note'],delimiter='\t'); w.writeheader(); w.writerow(dict(group=group,candidate=candidate,source_FASTA=rel,number_of_source_contigs=len(records),source_main_contig_id=header.split()[0],source_main_contig_length=len(seq),source_total_fasta_length=sum(len(x[1]) for x in records),main_contig_sequence_SHA256=seqhash,staged_sequence_SHA256=seqhash,full_FASTA_non_IUPAC=full_non,main_contig_non_IUPAC=main_non,provenance_note='Staged FASTA contains exactly the selected main-contig nucleotide sequence; no bases modified and no contigs concatenated.'))
  shim=run/'python2_shim'; shim.mkdir(); (shim/'python2').symlink_to(PY2)
  env=os.environ.copy(); env['JAVA_HOME']=JAVA_HOME; env['PATH']=str(shim)+':'+JAVA_HOME+'/bin:'+env['PATH']
  job='sample164_'+group+'_'+candidate+'_gene_content'
  command=[PY2,MITOFINDER,'-a',str(staged),'-r',str(REFERENCE),'-j',job,'-p','4','-o','2','--out-gb']
  with (run/'run.log').open('w') as log:
   log.write('JAVA_HOME='+JAVA_HOME+'\nJAVA_VERSION='+jline+'\nCOMMAND='+' '.join(command)+'\n'); log.flush()
   result=subprocess.run(command,cwd=run,env=env,stdout=log,stderr=subprocess.STDOUT)
  raws=list(run.rglob('*_raw.gff')); gffs=[x for x in run.rglob('*.gff') if not x.name.endswith('_raw.gff')]; gbs=list(run.rglob('*.gb')); tbls=list(run.rglob('*.tbl')); mitfis=list(run.rglob('*.mitfi'))
  status='COMPLETE_RAW_GFF' if result.returncode==0 and raws else 'FAILED_OR_PARTIAL'
  note='Gene-content comparison only. Multi-contig source retained; exactly one selected main contig staged without base changes.'
  if full_non!='NONE': note+=' Non-IUPAC characters exist only in nonselected auxiliary contig(s): '+full_non+'.'
  rows.append(dict(group=group,candidate=candidate,FASTA_path=rel,number_of_contigs=len(records),main_contig_id=header.split()[0],main_contig_length=len(seq),total_FASTA_length=sum(len(x[1]) for x in records),SHA256=seqhash,non_IUPAC_characters_main=main_non,non_IUPAC_characters_full_FASTA=full_non,MITOFINDER_REFERENCE='NC_045110.1.gb',REFERENCE_SPECIES='Microhyla fissipes',REFERENCE_LENGTH=rlen,REFERENCE_VALIDATION='PASS',JAVA_HOME=JAVA_HOME,java_version=jline,exit_code=result.returncode,status=status,run_directory=str(run.relative_to(ROOT)),raw_gff=';'.join(str(x.relative_to(ROOT)) for x in raws) or 'NA',gff=';'.join(str(x.relative_to(ROOT)) for x in gffs) or 'NA',genbank=';'.join(str(x.relative_to(ROOT)) for x in gbs) or 'NA',tbl=';'.join(str(x.relative_to(ROOT)) for x in tbls) or 'NA',mitfi=';'.join(str(x.relative_to(ROOT)) for x in mitfis) or 'NA',notes=note))
 fields=list(rows[0]) if rows else []
 with (ROOT/'reports/164_mitofinder_execution.tsv').open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
if __name__=='__main__': main()
