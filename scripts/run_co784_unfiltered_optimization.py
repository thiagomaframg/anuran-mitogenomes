#!/usr/bin/env python3
from pathlib import Path
import csv, gzip, os, re, subprocess, sys, time, fcntl
ROOT=Path(__file__).resolve().parents[1]; NOVO='/opt/apps/NOVOPlasty/NOVOPlasty4.3.1.pl'; SEEDROOT=ROOT/'seeds/co784_unfiltered'
OUT=ROOT/'reports/co784_unfiltered_optimization.tsv'; LOGDIR=ROOT/'logs'; MASTER=LOGDIR/'co784_unfiltered_optimization_master.log'; LOCK=LOGDIR/'co784_unfiltered_optimization.lock'
KMERS=[21,27,33,39,45,51]
# Explicit original-read manifest. These are never replaced by filtered files.
M=[
('211','Trachycephalus mesophaeus','/data/reads/mitogenomas/anuros/2696-2bacteria/Data/Unknown_CO065-001R0001_good_1.fq.gz','/data/reads/mitogenomas/anuros/2696-2bacteria/Data/Unknown_CO065-001R0001_good_2.fq.gz'),
('79','Sphaenorhynchus palustris','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0001_good_1.fq','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0001_good_2.fq'),
('164','Chiasmocleis schubarti','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0002_good_1.fq','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0002_good_2.fq'),
('269','Chiasmocleis gnoma','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0003_good_1.fq','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0003_good_2.fq'),
('283','Phyllodytes maculosus','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0004_good_1.fq','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0004_good_2.fq'),
('284','Phyllodytes melanomystax','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0005_good_1.fq','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0005_good_2.fq'),
('322','Thoropa miliaris','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0006_good_1.fq','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0006_good_2.fq'),
('341','Dasypops schirchi','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0007_good_1.fq','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0007_good_2.fq'),
('342','Stereocyclops incrassatus','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0008_good_1.fq','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0008_good_2.fq'),
('348','Chiasmocleis veracruz','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0009_good_1.fq','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0009_good_2.fq'),
('355','Stereocyclops histrio','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0010_good_1.fq','/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0010_good_2.fq'),
('230','Nyctimantis brunoi','/data/reads/mitogenomas/anuros/2696-2bacteria/Data/Unknown_CO065-001R0002_good_1.fq.gz','/data/reads/mitogenomas/anuros/2696-2bacteria/Data/Unknown_CO065-001R0002_good_2.fq.gz')]
H=['sample','species','read_source','R1','R2','seed_id','seed_origin','seed_length','seed_source_file','seed_accession','seed_coordinates','kmer','run_status','novoplasty_status','num_output_sequences','contig_lengths','max_contig_bp','total_output_bp','has_12kb_candidate','has_15kb_candidate','circularization_claimed','output_fasta','run_directory','log_file','error','notes']
def recs(p):
 op=gzip.open if str(p).endswith('.gz') else open; out=[];n=None;q=[]
 for x in op(p,'rt',errors='ignore'):
  if x.startswith('>'):
   if n:out.append((n,''.join(q)))
   n=x[1:].strip();q=[]
  else:q.append(x.strip())
 if n:out.append((n,''.join(q)))
 return out
def dry_run():
 print("MODE: ORIGINAL_UNFILTERED_READS; expected_slots=216")
 existing=set()
 if OUT.exists():
  for r in csv.DictReader(OUT.open(),delimiter="\t"): existing.add((r["sample"],r["seed_id"],r["kmer"]))
 print("existing_unique",len(existing),sorted(existing))
 for code,species,r1,r2 in M: print(code,species,"R1",r1,"R2",r2,"filtered_path_check",("reads_filtered" in r1 or "reads_filtered" in r2))
 pending=[]
 for code,_,_,_ in M:
  for sid in ("Seed_A","Seed_B","Seed_C"):
   for k in KMERS:
    if (code,sid,str(k)) not in existing: pending.append((code,sid,k))
 print("pending",len(pending),"first",pending[0] if pending else None)
 if pending and pending[0] != ("211","Seed_B",33): print("DRY-RUN FAIL: unexpected first pending")
 elif len(existing)!=8: print("DRY-RUN NOTE: existing TSV count differs from expected 8")
 else: print("DRY-RUN PASS")

def main():
 if '--dry-run' in sys.argv: dry_run(); return
 LOGDIR.mkdir(exist_ok=True); OUT.parent.mkdir(exist_ok=True)
 for _,_,r1,r2 in M:
  if 'reads_filtered' in r1 or 'reads_filtered' in r2: raise SystemExit('ABORT: filtered input path detected')
  if not Path(r1).exists() or not Path(r2).exists(): raise SystemExit(f'ABORT: missing original FASTQ {r1} {r2}')
 with LOCK.open('w') as lf:
  try: fcntl.flock(lf,fcntl.LOCK_EX|fcntl.LOCK_NB)
  except BlockingIOError: raise SystemExit('ABORT: another unfiltered executor is active')
  lf.write(f'pid={os.getpid()} start={time.ctime()}\n');lf.flush()
  log=open(MASTER,'a'); log.write(f'[{time.ctime()}] START pid={os.getpid()}\n');log.flush()
  existing={}
  if OUT.exists():
   for r in csv.DictReader(OUT.open(),delimiter='\t'): existing[(r['sample'],r['seed_id'],r['kmer'])]=r
  # Seed files must be prepared explicitly before execution; use existing validation seeds when present.
  for code,species,r1,r2 in M:
   base=ROOT/'pilot'/species/'novoplasty_unfiltered_optimization';base.mkdir(parents=True,exist_ok=True)
   seed_paths={'Seed_A':SEEDROOT/code/'seed_A.fasta','Seed_B':(SEEDROOT/code/'seed_B.validated.fasta' if code in ('283','355') else SEEDROOT/code/'seed_B.fasta'),'Seed_C':SEEDROOT/code/'seed_C.fasta'}
   if not all(p.exists() for p in seed_paths.values()): log.write(f'[{time.ctime()}] SEED_INPUT_MISSING {code}\n');continue
   for sid,seed in seed_paths.items():
    seq=recs(seed)[0][1]
    for k in KMERS:
     key=(code,sid,str(k));
     if key in existing and existing[key].get('run_status')=='COMPLETE_VALID_OUTPUT': continue
     d=base/f'seed_{sid[-1]}'/f'k{k}';d.mkdir(parents=True,exist_ok=True);cfg=d/'config.txt';outlog=d/'pipeline.log'
     if 'reads_filtered' in str(r1)+str(r2): raise SystemExit('ABORT: filtered input detected')
     cfg.write_text(f'Project:\nProject name = CO784_{code}_unfiltered_{sid}_k{k}\nType = mito\nGenome Range = 12000-22000\nK-mer = {k}\nExtended log = 1\nSave assembled reads = no\nSeed Input = {seed}\nDataset 1:\nRead Length = 150\nInsert size = 300\nPlatform = illumina\nSingle/Paired = PE\nForward reads = {r1}\nReverse reads = {r2}\nInsert size auto = yes\nUse Quality Scores = no\nOutput path = {d}\n')
     rc=subprocess.run(['perl',NOVO,'-c',str(cfg)],cwd=d,stdout=outlog.open('w'),stderr=subprocess.STDOUT).returncode
     fs=list(d.glob('*Contigs*.fasta'))+list(d.glob('*Circularized*.fasta')); vals=[]
     for f in fs:
      for n,s in recs(f): vals.append((f,n,len(s)))
     lens=[x[2] for x in vals];status='COMPLETE_VALID_OUTPUT' if rc==0 and lens else 'FAILED'
     circ='yes' if any('Circularized' in str(f) for f,_,_ in vals) else 'no'
     row=[code,species,'ORIGINAL_UNFILTERED',r1,r2,sid,'explicit_manifest',len(seq),str(seed),'','','%d'%k,status,'SUCCESS' if lens else 'FAILED',len(lens),','.join(map(str,lens)),max(lens or [0]),sum(lens),'yes' if any(x>=12000 for x in lens) else 'no','yes' if any(x>=15000 for x in lens) else 'no',circ,str(fs[0]) if fs else '',str(d),str(outlog),'' if lens else f'exit_code={rc}','checkpointed']
     old=list(csv.DictReader(OUT.open(),delimiter='\t')) if OUT.exists() else []
     old=[x for x in old if (x['sample'],x['seed_id'],x['kmer'])!=key];old.append(dict(zip(H,row)))
     with OUT.open('w',newline='') as fh:
      w=csv.DictWriter(fh,fieldnames=H,delimiter='\t');w.writeheader();w.writerows(old);fh.flush();os.fsync(fh.fileno())
     log.write(f'[{time.ctime()}] DONE {key} status={status} max={max(lens or [0])}\n');log.flush()
if __name__=='__main__': main()
