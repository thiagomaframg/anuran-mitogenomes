#!/usr/bin/env python3
import csv,datetime,pathlib,subprocess,shlex,sys
PY2='/home/thiagomafra/bin/anaconda3/envs/mitofinder_py2/bin/python'; MF='/home/thiagomafra/bin/MitoFinder/mitofinder'
ROOT=pathlib.Path(__file__).resolve().parents[1]; GO='/home/thiagomafra/bin/anaconda3/envs/getOrganelle/bin/get_organelle_from_reads.py'; NOVO='/opt/apps/NOVOPlasty/NOVOPlasty4.3.1.pl'
FREF={'79':'OR398489.1','164':'NC_045110.1','269':'NC_045110.1','283':'OR398489.1','284':'OR398489.1','322':'OR416187.1','341':'NC_045110.1','342':'NC_045110.1','348':'NC_045110.1','355':'NC_045110.1','211':'OR398489.1','230':'OR398489.1'}
MREF={'79':'OR398489.1','164':'MG020774.1','269':'MG020774.1','283':'OR398489.1','284':'OR398489.1','322':'OR416187.1','341':'NC_045110.1','342':'NC_045110.1','348':'MG020774.1','355':'NC_045110.1','211':'OP572192.1','230':'OP572192.1'}
rows=list(csv.DictReader((ROOT/'metadata/sample_manifest.tsv').open(),delimiter='\t'))
def run(c,cwd,l):
 with l.open('a') as f:f.write('\nDATE '+datetime.datetime.now().isoformat()+'\nCMD '+shlex.join(map(str,c))+'\n');p=subprocess.run(c,cwd=cwd,stdout=f,stderr=subprocess.STDOUT);f.write('EXIT '+str(p.returncode)+'\n');return p.returncode
def lens(d):
 a=[]
 for p in pathlib.Path(d).rglob('*.fasta'):
  n=0;seen=0
  try:
   for x in p.open(errors='ignore'):
    if x.startswith('>'):
     if seen:a.append((p,n))
     seen=1;n=0
    else:n+=len(x.strip())
   if seen:a.append((p,n))
  except OSError:pass
 return a
def valgo(d,rc):
 files=list(d.rglob('*.fastg'))+list(d.rglob('*.gfa'))+list(d.rglob('*.fasta')); logs='\n'.join(p.read_text(errors='ignore') for p in d.glob('*.log*'))
 ok=rc==0 and bool(files) and 'existed! Please use a new output directory' not in logs and 'Traceback' not in logs
 return ('SUCCESS' if ok else 'FAILED',rc,ok,'outputs present' if ok else 'missing outputs/fatal log',str(d))
def valnovo(d,rc):
 a=lens(d);ok=rc==0 and bool(a);return ('SUCCESS' if ok else 'FAILED',rc,ok,'FASTA candidate present' if ok else 'no FASTA candidate',str([(str(p),n) for p,n in a]))
def row(out,r,step,v):
 with out.open('a') as f:f.write('\t'.join([r['biological_code'],r['species'],step,*map(str,v)])+'\n')
def main():
 only=sys.argv[1] if len(sys.argv)>1 else None;out=ROOT/'reports/co784_validated_pipeline.tsv'
 if not out.exists():out.write_text('code\tspecies\tstep\tstatus\texit_code\toutputs_valid\treason\toutput\n')
 for r in rows:
  if only and r['biological_code']!=only:continue
  code=r['biological_code'];base=ROOT/'pilot/CO784'/r['species'].replace(' ','_') if r['sequencing_project']=='CO784' else ROOT/'pilot'/r['species'].replace(' ','_');fd=base/'reads_filtered'/'run1';f1=fd/f'Filtered_reads_CO784_{code}_R1.fastq';f2=fd/f'Filtered_reads_CO784_{code}_R2.fastq'
  if not(f1.exists() and f2.exists()):row(out,r,'filtered_reads',('FAILED',1,False,'filtered FASTQs missing',str(fd)));continue
  gp=base/'getorganelle';i=2
  while (gp/f'filtered_run{i}').exists():i+=1
  go=gp/f'filtered_run{i}';v=valgo(go,run([GO,'-1',str(f1),'-2',str(f2),'-F','animal_mt','-o',str(go),'-R','10','-k','21,45,65,85,105','--reduce-reads-for-coverage','500','-t','32','--prefix','filtered_'],ROOT,gp/f'filtered_run{i}.pipeline.log'));row(out,r,'GetOrganelle',v)
  old=base/'novoplasty'/'filtered_run1';a=lens(old) if old.exists() else []
  if a:v=('SKIPPED_VALID_EXISTING',0,True,'existing FASTA reused',str(old));row(out,r,'NOVOPlasty',v)
  else:
   np=base/'novoplasty';i=2
   while (np/f'filtered_run{i}').exists():i+=1
   no=np/f'filtered_run{i}';no.mkdir(parents=True);cfg=no/'config.txt';cfg.write_text(f'Project:\nProject name = CO784_{code}_filtered_run{i}\nType = mito\nGenome Range = 12000-22000\nK-mer = 21\nExtended log = 1\nSave assembled reads = no\nSeed Input = {ROOT}/references/co784_filter/FREF\nDataset 1:\nRead Length = 150\nInsert size = 300\nPlatform = illumina\nSingle/Paired = PE\nForward reads = {f1}\nReverse reads = {f2}\nInsert size auto = yes\nOutput path = {no}\n'.replace('FREF',FREF[code]));row(out,r,'NOVOPlasty',valnovo(no,run(['perl',NOVO,'-c',str(cfg)],no,no/'pipeline.log')));a=lens(no)
  candidates=[]
  for source,vals in [('GetOrganelle',lens(go)),('NOVOPlasty',a)]:
   candidates.extend((source,p,n) for p,n in vals if n>=12000)
  if not candidates: row(out,r,'MitoFinder',('SKIPPED_BELOW_THRESHOLD',0,True,'no candidate >=12000 bp',str(base/'mitofinder')))
  for source,fp,n in candidates:
   mp=base/'mitofinder'/f'{source.lower()}_{fp.stem}';mp.mkdir(parents=True,exist_ok=True);gb=ROOT/'references/co784_mitofinder'/f'{MREF[code]}.gb'
   rc=run([PY2,MF,'-a',str(fp),'-r',str(gb),'-j',f'CO784_{code}_{source}_{fp.stem}','-p','32','-o','2','--out-gb'],mp,mp/'pipeline.log');outs=list(mp.glob('*.gb'))+list(mp.glob('*.gff*'))+list(mp.glob('*.fasta'))+list(mp.glob('*.tsv'));row(out,r,'MitoFinder('+source+')',('SUCCESS' if rc==0 and outs else 'FAILED',rc,bool(rc==0 and outs),'annotation outputs present' if outs else 'no annotation outputs',str(mp)))
if __name__=='__main__':main()
