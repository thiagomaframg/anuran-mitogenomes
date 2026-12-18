from pathlib import Path
import subprocess,csv,re,sys
ROOT=Path(__file__).resolve().parents[1]; NOVO='/opt/apps/NOVOPlasty/NOVOPlasty4.3.1.pl'
SAMPLES=[('164','Chiasmocleis_schubarti','NC_045110.1'),('269','Chiasmocleis_gnoma','NC_045110.1'),('283','Phyllodytes_maculosus','OR398489.1'),('284','Phyllodytes_melanomystax','OR398489.1'),('322','Thoropa_miliaris','OR416187.1'),('341','Dasypops_schirchi','NC_045110.1'),('342','Stereocyclops_incrassatus','NC_045110.1'),('348','Chiasmocleis_veracruz','NC_045110.1'),('355','Stereocyclops_histrio','NC_045110.1'),('211','Trachycephalus_mesophaeus','OR398489.1'),('230','Nyctimantis_brunoi','OR398489.1')]

def recs(p):
 out=[];n=None;q=[]
 for x in Path(p).read_text(errors='ignore').splitlines():
  if x.startswith('>'):
   if n:out.append((n,''.join(q)))
   n=x[1:].strip();q=[]
  else:q.append(x.strip())
 if n:out.append((n,''.join(q)))
 return out

def fasta_stats(files):
 vals=[]
 for f in files:
  for n,s in recs(f): vals.append((f,n,len(s)))
 return vals

def main():
 outtsv=ROOT/'reports/co784_novoplasty_optimization.tsv'; existing=set()
 if outtsv.exists():
  for r in csv.DictReader(outtsv.open(),delimiter='\t'): existing.add((r['sample'],r['seed_id'],r['kmer']))
 new=[]
 for code,species,acc in SAMPLES:
  base=ROOT/'pilot'/'CO784'/species if code not in ('211','230') else ROOT/'pilot'/species
  rf=base/'reads_filtered'/'run1'; r1=next(rf.glob('*R1.fastq'));r2=next(rf.glob('*R2.fastq'))
  gofs=list((base/'getorganelle'/'filtered_run2').glob('*scaffolds*.fasta')) or list((base/'getorganelle'/'filtered_run2').glob('*.fasta'))
  novfs=list((base/'novoplasty').glob('filtered_run1Contigs*.fasta'))
  if not gofs: gofs=list((base/'getorganelle').rglob('*scaffolds*.fasta'))
  if not novfs: novfs=list((base/'novoplasty').rglob('*.fasta'))
  go=max(fasta_stats(gofs),key=lambda x:x[2]) if gofs else None
  no=max(fasta_stats(novfs),key=lambda x:x[2]) if novfs else None
  ref=ROOT/'references/co784_filter'/f'{acc}.fasta'; rr=recs(ref)[0][1][:500]
  od=base/'novoplasty_optimization';od.mkdir(parents=True,exist_ok=True)
  seeds=[]
  for sid,origin,gene,source,seq,coord in [('GO_scaffold','GetOrganelle_previous','animal_mt_scaffold',str(go[0]) if go else '',go[0] and recs(go[0])[0][1] or '', 'unknown'),('NOVO_contig','NOVOPlasty_previous','mitochondrial_contig',str(no[0]) if no else '',no[0] and recs(no[0])[0][1] or '', 'unknown'),('ref_fragment','GenBank','conserved_mitogenome_fragment',str(ref),rr,'1-500')]:
   if not seq: continue
   (od/f'seed_{sid}.fasta').write_text(f'>{sid}\n{seq}\n');seeds.append((sid,origin,gene,source,seq,coord))
  for sid,origin,gene,source,seq,coord in seeds:
   for k in [21,27,33,39,45,51]:
    key=(code,sid,str(k)); d=od/f'seed_{sid}'/f'k{k}'; d.mkdir(parents=True,exist_ok=True)
    log=d/'pipeline.log'; fs=list((od/f'seed_{sid}').glob(f'k{k}Contigs_*.fasta'))
    txt=log.read_text(errors='ignore') if log.exists() else ''
    if key not in existing or 'Thank you for using NOVOPlasty' not in txt:
     cfg=d/'config.txt';cfg.write_text(f'Project:\nProject name = CO784_{code}_opt_{sid}_k{k}\nType = mito\nGenome Range = 12000-22000\nK-mer = {k}\nExtended log = 1\nSave assembled reads = no\nSeed Input = {od/f"seed_{sid}.fasta"}\nDataset 1:\nRead Length = 150\nInsert size = 300\nPlatform = illumina\nSingle/Paired = PE\nForward reads = {r1}\nReverse reads = {r2}\nInsert size auto = yes\nUse Quality Scores = no\nOutput path = {d}\n')
     with log.open('w') as h: subprocess.run(['perl',NOVO,'-c',str(cfg)],cwd=d,stdout=h,stderr=subprocess.STDOUT)
    fs=list((od/f'seed_{sid}').glob(f'k{k}Contigs_*.fasta')); vals=fasta_stats(fs); txt=log.read_text(errors='ignore') if log.exists() else ''
    lens=[x[2] for x in vals]; status='COMPLETE_VALID_OUTPUT' if ('Thank you for using NOVOPlasty' in txt and lens) else ('COMPLETE_NO_VALID_ASSEMBLY' if 'Thank you for using NOVOPlasty' in txt else 'FAILED')
    new.append([code,species,sid,origin,len(seq),source,coord,k,status,'SUCCESS' if lens else status,len(lens),max(lens or [0]),sum(lens),'not reported',str(fs[0]) if fs else '','', 'sequential optimization'])
 if new:
  H=['sample','species','seed_id','seed_origin','seed_length','seed_source_file','seed_reference_coordinates','kmer','run_status','novoplasty_status','num_output_sequences','max_contig_bp','total_output_bp','circularized','output_fasta','error','notes']
  old=list(csv.reader(outtsv.open(),delimiter='\t')) if outtsv.exists() else [H]
  with outtsv.open('w',newline='') as f:
   w=csv.writer(f,delimiter='\t');w.writerows(old);w.writerows(new)
 print('completed rows',len(new))
if __name__=='__main__': main()
