from pathlib import Path
root=Path('sample283_autologous_mt_recruitment'); q=set()
for line in open(root/'01_recruitment/round2_all.sam'):
 if line.startswith('@'): continue
 f=line.rstrip().split('\t')
 if len(f)>=2 and int(f[1])&4==0:q.add(f[0])
def scan(inp,outp):
 n=0; out=open(outp,'w')
 with open(inp) as f:
  while True:
   h=f.readline()
   if not h:break
   s=f.readline(); p=f.readline(); qv=f.readline()
   if h.split()[0].lstrip('@') in q:out.write(h+s+p+qv);n+=1
 out.close();return n
n1=scan('/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0004_good_1.fq',root/'02_reads/final_recruited_R1.fastq')
n2=scan('/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0004_good_2.fq',root/'02_reads/final_recruited_R2.fastq')
round1=sum(1 for _ in open(root/'02_reads/round1_qnames.txt'))-1
open(root/'02_reads/recruitment_counts.tsv','w').write('ORIGINAL_READ_PAIRS\t7416228\nROUND1_RECRUITED_PAIRS\t5952\nROUND2_TOTAL_UNIQUE_QNAMES\t%d\nFINAL_RECRUITED_PAIRS\t%d\nFINAL_RECRUITED_PERCENT\t%.6f\n'%(len(q),n1,(100*n1/7416228)))
open(root/'02_reads/final_qnames.txt','w').write('\n'.join(sorted(q))+'\n')
