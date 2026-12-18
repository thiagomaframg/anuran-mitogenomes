#!/usr/bin/env python3
import csv,hashlib,os,re,subprocess,shlex,gzip
from pathlib import Path
R=Path(__file__).resolve().parents[1]; O=R/'reports'/'end_start_standardized'; O.mkdir(parents=True,exist_ok=True)
MM='/opt/apps/minimap2/minimap2'; SM='/opt/apps/GeneMark-ETP/tools/samtools'
S=[('79','Sphaenorhynchus palustris','079_Sphaenorhynchus_palustris','Unknown_CO784-001R0001_good_1.fq','Unknown_CO784-001R0001_good_2.fq','good_reads'),('164','Chiasmocleis schubarti','164_Chiasmocleis_schubarti','Unknown_CO784-001R0002_good_1.fq','Unknown_CO784-001R0002_good_2.fq','good_reads'),('211','Trachycephalus mesophaeus','211_Trachycephalus_mesophaeus','Unknown_CO065-001R0001_good_1.fq.gz','Unknown_CO065-001R0001_good_2.fq.gz','2696-2bacteria/Data'),('230','Nyctimantis brunoi','230_Nyctimantis_brunoi','Unknown_CO065-001R0002_good_1.fq.gz','Unknown_CO065-001R0002_good_2.fq.gz','2696-2bacteria/Data'),('269','Chiasmocleis gnoma','269_Chiasmocleis_gnoma','Unknown_CO784-001R0003_good_1.fq','Unknown_CO784-001R0003_good_2.fq','good_reads'),('284','Phyllodytes melanomystax','284_Phyllodytes_melanomystax','Unknown_CO784-001R0005_good_1.fq','Unknown_CO784-001R0005_good_2.fq','good_reads'),('322','Thoropa miliaris','322_Thoropa_miliaris','Unknown_CO784-001R0006_good_1.fq','Unknown_CO784-001R0006_good_2.fq','good_reads'),('341','Dasypops schirchi','341_Dasypops_schirchi','Unknown_CO784-001R0007_good_1.fq','Unknown_CO784-001R0007_good_2.fq','good_reads'),('342','Stereocyclops incrassatus','342_Stereocyclops_incrassatus','Unknown_CO784-001R0008_good_1.fq','Unknown_CO784-001R0008_good_2.fq','good_reads'),('348','Chiasmocleis veracruz','348_Chiasmocleis_veracruz','Unknown_CO784-001R0009_good_1.fq','Unknown_CO784-001R0009_good_2.fq','good_reads'),('355','Stereocyclops histrio','355_Stereocyclops_histrio','Unknown_CO784-001R0010_good_1.fq','Unknown_CO784-001R0010_good_2.fq','good_reads')]
BASE='/data/reads/mitogenomas/anuros/'
def fasta(p): return ''.join(x.strip() for x in Path(p).read_text().splitlines() if not x.startswith('>')).upper()
def cigar(c): return [(int(n),o) for n,o in re.findall(r'(\d+)([MIDNSHP=X])',c)]
def blocks(pos,c):
 r=pos; z=[]
 for n,o in cigar(c):
  if o in 'M=X': z.append((r,r+n-1)); r+=n
  elif o in 'DN': r+=n
 return z
def pairs(p):
 op=gzip.open if p.endswith('.gz') else open
 with op(p,'rt',errors='ignore') as f:return sum(1 for _ in f)//4
def run(bam,seq):
 d={n:{'a':set(),'m':set(),'u':set()} for n in (20,30,40)}; P={}
 q=subprocess.Popen([SM,'view','-F','2308',str(bam)],text=True,stdout=subprocess.PIPE)
 for l in q.stdout:
  x=l.rstrip().split('\t')
  if len(x)<11 or x[3]=='0' or x[5]=='*':continue
  name,flag,pos,mq,c=x[0],int(x[1]),int(x[3]),int(x[4]),x[5]; bs=blocks(pos,c)
  for n in (20,30,40):
   if any(a<=501-n and b>=500+n for a,b in bs):
    d[n]['a'].add(name)
    if mq>=30:d[n]['m'].add(name)
    if seq.count(seq[-n:]+seq[:n])==1:d[n]['u'].add(name)
  if flag&64 or flag&128:P.setdefault(name,[]).append((flag,mq,bs))
 q.wait(); pa=pp=pm=0
 for rs in P.values():
  if len(rs)<2:continue
  # one mate aligns across/near the left flank and one near the right flank
  left=any(any(a<=500<=b for a,b in z[2]) for z in rs); right=any(any(a<=501<=b for a,b in z[2]) for z in rs)
  if left and right:
   pa+=1; pp+=all(x[0]&2 for x in rs); pm+=all(x[1]>=30 for x in rs)
 return d,(pa,pp,pm)
rows=[]
for sid,sp,stem,n1,n2,sub in S:
 fa=R/'artemis_ready'/'all_species'/(stem+'.fasta'); seq=fasta(fa); L=len(seq); h=hashlib.sha256(seq.encode()).hexdigest(); r1=BASE+sub+'/'+n1; r2=BASE+sub+'/'+n2
 ref=O/(sid+'_end_start_1000bp.fasta'); rs=seq[-500:]+seq[:500]; ref.write_text('>'+sid+'_END_START\n'+rs+'\n'); bam=O/(sid+'.sorted.bam'); log=O/(sid+'.log'); cmd=f'{MM} -ax sr -t 8 {ref} {r1} {r2} | {SM} sort -@ 8 -o {bam} -'
 with log.open('w') as f:
  f.write('COMMAND '+cmd+'\n'); subprocess.run(cmd,shell=True,stdout=f,stderr=subprocess.STDOUT,check=True)
 subprocess.run([SM,'index',str(bam)],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL); d,p=run(bam,seq)
 rows.append({'sample':sid,'species':sp,'selected_fasta':str(fa.relative_to(R)),'bp':L,'sequence_sha256':h,'R1':r1,'R2':r2,'number_of_read_pairs':pairs(r1),'junction_reference':str(ref.relative_to(R)),'junction_reference_sha256':hashlib.sha256(rs.encode()).hexdigest(),'spanning_anchor20':len(d[20]['a']),'spanning_anchor20_mapq30':len(d[20]['m']),'spanning_anchor20_unique':len(d[20]['u']),'spanning_anchor30':len(d[30]['a']),'spanning_anchor30_mapq30':len(d[30]['m']),'spanning_anchor30_unique':len(d[30]['u']),'spanning_anchor40':len(d[40]['a']),'spanning_anchor40_mapq30':len(d[40]['m']),'spanning_anchor40_unique':len(d[40]['u']),'junction_compatible_pairs':p[0],'junction_compatible_pairs_proper':p[1],'junction_compatible_pairs_mapq30':p[2],'minimap2_command':cmd,'samtools':'sort,index'} )
 with (R/'reports'/'mitogenome_end_start_standardized_test.tsv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t'); w.writeheader(); w.writerows(rows)
print('DONE')
