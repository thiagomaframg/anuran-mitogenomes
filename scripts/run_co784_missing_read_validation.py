#!/usr/bin/env python3
import csv,os,subprocess,statistics,datetime
from pathlib import Path
sm={r['biological_code']:r for r in csv.DictReader(open('metadata/sample_manifest.tsv'),delimiter='\t')}
w=list(csv.DictReader(open('reports/co784_read_validation_resume_worklist.tsv'),delimiter='\t'))
assert len(w)==28
out='reports/co784_read_validation_resume_status.tsv'; h=['sample','species','candidate_id','candidate_fasta','status','bam','bai','mapping_log','mapped_reads','mapped_percent','properly_paired','mean_depth','median_depth','min_depth','max_depth','breadth_1x','breadth_5x','breadth_10x','breadth_20x','zero_coverage_bp','error','notes']
open(out,'w').write('\t'.join(h)+'\n')
for i,c in enumerate(w,1):
 R1,R2=sm[c['sample']]['R1'],sm[c['sample']]['R2']; d=Path('pilot')/c['species']/'read_validation'/c['candidate_id'];d.mkdir(parents=True,exist_ok=True); pre=d/c['candidate_id'];bam=Path(str(pre)+'.sorted.bam');bai=Path(str(bam)+'.bai');log=Path(str(pre)+'.log');sam=Path(str(pre)+'.sam'); status='FAILED'; err=''
 ok=bam.exists() and bai.exists() and subprocess.run(['/opt/apps/GeneMark-ETP/tools/samtools','quickcheck',str(bam)],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL).returncode==0
 if not ok:
  with open(log,'a') as lf: lf.write(f'[{datetime.datetime.now()}] minimap2 -ax sr -t 8 {c["candidate_fasta"]} {R1} {R2}\n')
  with open(sam,'w') as sf,open(log,'a') as lf: rc=subprocess.run(['/opt/apps/minimap2/minimap2','-ax','sr','-t','8',str(Path('mapping_references')/(c['candidate_id']+'.mapping_unique_ids.fasta')) if Path('mapping_references/'+c['candidate_id']+'.mapping_unique_ids.fasta').exists() else c['candidate_fasta'],R1,R2],stdout=sf,stderr=lf).returncode
  if rc==0: subprocess.run(['/opt/apps/GeneMark-ETP/tools/samtools','sort','-@','4','-o',str(bam),str(sam)],check=False);subprocess.run(['/opt/apps/GeneMark-ETP/tools/samtools','index',str(bam)],check=False)
  try:sam.unlink()
  except:pass
 ok=bam.exists() and bai.exists() and subprocess.run(['/opt/apps/GeneMark-ETP/tools/samtools','quickcheck',str(bam)],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL).returncode==0
 if ok:
  flag=subprocess.run(['/opt/apps/GeneMark-ETP/tools/samtools','flagstat',str(bam)],capture_output=True,text=True).stdout;tot=mp=pp=0
  for l in flag.splitlines():
   a=l.split();
   if a and a[0].isdigit():
    if ' in total' in l:tot=int(a[0])
    elif ' mapped (' in l:mp=int(a[0])
    elif ' properly paired' in l:pp=int(a[0])
  ds=[];p=subprocess.Popen(['/opt/apps/GeneMark-ETP/tools/samtools','depth','-aa',str(bam)],stdout=subprocess.PIPE,text=True)
  for l in p.stdout:
   try: ds.append(int(l.split('\t')[2]))
   except: pass
  p.wait();n=len(ds);fr=lambda x:sum(v>=x for v in ds)/n if n else 0
  row=[c['sample'],c['species'],c['candidate_id'],c['candidate_fasta'],'COMPLETE',str(bam),str(bai),str(log),mp,mp/tot*100 if tot else 0,pp,sum(ds)/n if n else 0,statistics.median(ds) if n else 0,min(ds) if ds else 0,max(ds) if ds else 0,fr(1),fr(5),fr(10),fr(20),sum(v==0 for v in ds),'','']
 else: row=[c['sample'],c['species'],c['candidate_id'],c['candidate_fasta'],'FAILED',str(bam),str(bai),str(log),'','','','','','','','','','','','','mapping failed','']
 with open(out,'a') as f:csv.writer(f,delimiter='\t').writerow(row)
 print(f'{i}/28 {c["candidate_id"]} {row[4]}',flush=True)
