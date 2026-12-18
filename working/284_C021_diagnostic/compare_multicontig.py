import csv,subprocess,hashlib
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
R=Path(__file__).resolve().parents[2]/'reports'; W=Path(__file__).resolve().parent
inv=list(csv.DictReader(open(R/'284_candidate_inventory.tsv'),delimiter='\t'))
queries=[]
for row in inv:
 if row['candidate_id'] not in ('C075','C076','C077'): continue
 for rec in SeqIO.parse(row['absolute_path'],'fasta'):
  queries.append((row['candidate_id'],row['absolute_path'],rec))
multi=W/'C075_C077_contigs_for_C021_comparison.fasta'
renamed=[]; idmap={}
for i,(c,path,q) in enumerate(queries):
 q2=q[:]; q2.id=f'{c}_record{i}'; q2.name=q2.id; q2.description=''; renamed.append(q2); idmap[q2.id]=(c,path,q)
SeqIO.write(renamed,multi,'fasta')
p=subprocess.run(['/opt/apps/minimap2/minimap2','-x','asm5','-c','--secondary=no',str(W/'C021_exact_copy.fasta'),str(multi)],capture_output=True,text=True)
idx=idmap; rows=[]
for line in p.stdout.splitlines():
 x=line.split('\t'); qid=x[0]; c,path,q=idx[qid]
 rows.append([c,path,q.id,int(x[1]),hashlib.sha256(str(q.seq).upper().encode()).hexdigest(),x[4],int(x[7])+1,int(x[8]),int(x[2])+1,int(x[3]),int(x[10]),round(100*int(x[9])/int(x[10]),4),x[12] if len(x)>12 else ''])
f=R/'284_candidate_comparison.tsv'; old=list(csv.reader(open(f),delimiter='\t'))
old=[x for x in old if not (x and x[0] in ('C075','C076','C077'))]
with open(f,'w') as out:
 w=csv.writer(out,delimiter='\t',lineterminator='\n'); w.writerows(old); w.writerows(rows)
print('records',len(queries),'alignments',len(rows))
for r in rows: print(r[0],r[2],r[3],r[8],r[9],r[10],r[11])
