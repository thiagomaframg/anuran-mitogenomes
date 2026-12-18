from pathlib import Path
import csv, subprocess, statistics
from Bio import SeqIO
R=Path.cwd(); rep=R/'reports'; S='/opt/apps/GeneMark-ETP/tools/samtools'
inv=list(csv.DictReader(open(rep/'283_candidate_inventory.tsv'),delimiter='\t'))
mat=list(csv.DictReader(open(rep/'283_candidate_gene_matrix.tsv'),delimiter='\t'))
ids=list(csv.DictReader(open(rep/'283_candidate_identity.tsv'),delimiter='\t'))
supports={r['candidate_id']:r for r in csv.DictReader(open(rep/'283_candidate_read_support.tsv'),delimiter='\t')}
rows=[]
for cand in ['C013','C014','C015','C016','C017','C018','C073']:
  ir=next(x for x in inv if x['candidate_id']==cand); bam=ir['BAM']
  if not bam: continue
  recs=list(SeqIO.parse(ir['absolute_path'],'fasta'))
  for rec in recs:
    seq=str(rec.seq).upper(); bp=len(seq)
    if bp<18000: continue
    h=subprocess.run([S,'view','-H',bam],capture_output=True,text=True,check=True).stdout
    sq={z.split('\t')[1][3:]:int(z.split('\t')[2][3:]) for z in h.splitlines() if z.startswith('@SQ\t')}
    if sq.get(rec.id)!=bp: raise SystemExit(f'BAM header mismatch {cand}/{rec.id}: {sq.get(rec.id)} vs {bp}')
    d=subprocess.run([S,'depth','-aa','-d','0',bam],capture_output=True,text=True,check=True).stdout
    dep=[0]*bp
    for line in d.splitlines():
      x=line.split('\t')
      if x[0]==rec.id: dep[int(x[1])-1]=int(x[2])
    fs=[x for x in mat if x['candidate']==cand and x['contig']==rec.id and x['start'] and x['end'] and x['status']!='NOT_DETECTED']
    lo=min(int(x['start']) for x in fs); hi=max(int(x['end']) for x in fs)
    def st(a,b):
      v=dep[a-1:b]
      return [statistics.mean(v),statistics.median(v),sum(q>=1 for q in v)/len(v),sum(q>=10 for q in v)/len(v),sum(q>=20 for q in v)/len(v),sum(q>=30 for q in v)/len(v),sum(q==0 for q in v)]
    for name,a,b in [('whole_candidate',1,bp),('detected_gene_envelope',lo,hi),('unannotated_prefix',1,lo-1),('unannotated_suffix',hi+1,bp)]:
      if a>b:continue
      v=st(a,b)
      rows.append([cand,rec.id,name,a,b,b-a+1,*[f'{x:.6f}' for x in v],ir['mapping_status'],bam])
out=rep/'283_segmented_read_support.tsv'
with out.open('w') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(['candidate','contig','region','start','end','bp','mean_depth','median_depth','breadth_1x','breadth_10x','breadth_20x','breadth_30x','zero_coverage_bp','mapping_status','BAM']);w.writerows(rows)
for r in rows: print('\t'.join(map(str,r[:13])))
