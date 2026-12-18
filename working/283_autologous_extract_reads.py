from pathlib import Path
import gzip
root=Path('sample283_autologous_mt_recruitment')
sam=root/'01_recruitment/round1.sam'; qset=set()
for line in open(sam):
 if line.startswith('@'): continue
 f=line.rstrip().split('\t')
 if len(f)>=11 and int(f[1]) & 4 == 0: qset.add(f[0])
def scan(inp,outp):
 out=open(outp,'w'); n=0
 with open(inp) as f:
  while True:
   h=f.readline()
   if not h: break
   s=f.readline(); p=f.readline(); q=f.readline()
   if h.split()[0].lstrip('@') in qset:
    out.write(h+s+p+q); n+=1
 out.close(); return n
n1=scan('/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0004_good_1.fq',root/'02_reads/round1_R1.fastq')
n2=scan('/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0004_good_2.fq',root/'02_reads/round1_R2.fastq')
open(root/'02_reads/round1_qnames.txt','w').write('\n'.join(sorted(qset))+'\n')
open(root/'02_reads/round1_pair_counts.tsv','w').write('round1_aligned_qnames\t%d\nround1_R1_records\t%d\nround1_R2_records\t%d\n'%(len(qset),n1,n2))
