#!/usr/bin/env python3
import csv,os,subprocess,statistics,shlex,datetime
from pathlib import Path
samtools='/opt/apps/GeneMark-ETP/tools/samtools'; minimap='/opt/apps/minimap2/minimap2'
manifest={r['biological_code']:r for r in csv.DictReader(open('metadata/sample_manifest.tsv'),delimiter='\t')}
cands=list(csv.DictReader(open('reports/co784_read_validation_candidates.tsv'),delimiter='\t'))
out='reports/co784_read_validation_summary.tsv'; header='candidate_id sample species fasta max_bp candidate_type R1 R2 total_reads mapped_reads mapped_percent properly_paired mean_depth median_depth min_depth max_depth breadth_1x breadth_5x breadth_10x breadth_20x zero_coverage_positions bam log status'.split()
existing={}
if os.path.exists(out):
 for r in csv.DictReader(open(out),delimiter='\t'): existing[r['candidate_id']]=r
with open(out,'a') as f:
 if os.path.getsize(out)==0: csv.writer(f,delimiter='\t').writerow(header)
for i,c in enumerate(cands,1):
 cid=c['candidate_id']; m=manifest[c['sample']]; R1,R2=m['R1'],m['R2']; assert 'reads_filtered' not in R1+R2
 d=Path('pilot')/c['species']/'read_validation'/cid; d.mkdir(parents=True,exist_ok=True); prefix=d/cid; bam=Path(str(prefix)+'.sorted.bam'); bai=Path(str(bam)+'.bai'); log=Path(str(prefix)+'.log'); sam=Path(str(prefix)+'.sam')
 valid=bam.exists() and bai.exists() and subprocess.run([samtools,'quickcheck',str(bam)]).returncode==0
 if not valid:
  with open(log,'a') as lf: lf.write(f'[{datetime.datetime.now()}] COMMAND minimap2 -ax sr -t 8 {c["fasta"]} {R1} {R2}\n')
  with open(sam,'w') as sf, open(log,'a') as lf: rc=subprocess.run([minimap,'-ax','sr','-t','8',c['fasta'],R1,R2],stdout=sf,stderr=lf).returncode
  if rc==0: subprocess.run([samtools,'sort','-@','4','-o',str(bam),str(sam)],check=False,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL); subprocess.run([samtools,'index',str(bam)],check=False,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
  try: sam.unlink()
  except: pass
  valid=bam.exists() and bai.exists() and subprocess.run([samtools,'quickcheck',str(bam)]).returncode==0
 if not valid:
  row=[cid,c['sample'],c['species'],c['fasta'],c['max_bp'],c['candidate_type'],R1,R2]+['']*16+[str(bam),str(log),'FAILED']
 else:
  flag=subprocess.run([samtools,'flagstat',str(bam)],capture_output=True,text=True).stdout; total=mapd=proper=0
  for l in flag.splitlines():
   a=l.split();
   if a and a[0].isdigit():
    if ' in total' in l: total=int(a[0])
    elif ' mapped (' in l: mapd=int(a[0])
    elif ' properly paired' in l: proper=int(a[0])
  depths=[]; p=subprocess.Popen([samtools,'depth','-aa',str(bam)],stdout=subprocess.PIPE,text=True)
  for l in p.stdout:
   a=l.split('\t');
   if len(a)>=3:
    try: depths.append(int(a[2]))
    except: pass
  p.wait(); n=len(depths); mean=sum(depths)/n if n else 0; med=statistics.median(depths) if n else 0
  fr=lambda x: sum(v>=x for v in depths)/n if n else 0
  row=[cid,c['sample'],c['species'],c['fasta'],c['max_bp'],c['candidate_type'],R1,R2,total,mapd,(mapd/total*100 if total else 0),proper,mean,med,min(depths) if depths else 0,max(depths) if depths else 0,fr(1),fr(5),fr(10),fr(20),sum(v==0 for v in depths),str(bam),str(log),'COMPLETE']
 with open(out,'a') as f: csv.writer(f,delimiter='\t').writerow(row)
 print(f'{i}/{len(cands)} {cid} {row[-1]}',flush=True)
