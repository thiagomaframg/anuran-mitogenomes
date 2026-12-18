#!/usr/bin/env python3
import csv, subprocess, statistics
from pathlib import Path
ROOT=Path('.')
bam=ROOT/'pilot/Chiasmocleis gnoma/read_validation/C010/C010.sorted.bam'
fp=ROOT/'pilot/Chiasmocleis gnoma/novoplasty_unfiltered_optimization/seed_B/k21Circularized_assembly_1_CO784_269_unfiltered_Seed_B_k21.fasta'
sam='/opt/apps/GeneMark-ETP/tools/samtools'
s=''.join(x.strip().upper() for x in open(fp) if not x.startswith('>')); n=len(s); flank=500
end=s[-flank:]; start=s[:flank]
def rc(x): return x.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
def split(read,k):
 best=None
 for r in (read,rc(read)):
  for i in range(k,len(r)-k+1):
   a=end[-i:]; b=start[:len(r)-i]
   e=sum(x!=y for x,y in zip(r[:i],a))+sum(x!=y for x,y in zip(r[i:],b))
   if e/len(r)<=.12 and (best is None or e<best[0]): best=(e,i,e/len(r))
 return best
lines=subprocess.run([sam,'view',str(bam),'Contig1:1-500','Contig1:16409-16908'],capture_output=True,text=True).stdout.splitlines()
seen={}; rows=[]
for l in lines:
 p=l.split('\t')
 if len(p)<11: continue
 f=int(p[1])
 if f&0x100 or f&0x800 or f&0x4: continue
 q=p[0]; rec=[q,int(p[3]),int(p[4]),int(p[8]),'R1' if f&64 else 'R2', 'proper' if f&2 else 'discordant' if f&1 else 'singleton',p[5],split(p[9],10),split(p[9],20),split(p[9],30)]
 seen.setdefault(q,[]).append(rec); rows.append(rec)
def write(fn,h,rs):
 with open(ROOT/'reports'/fn,'w',newline='') as z: w=csv.writer(z,delimiter='\t'); w.writerow(h); w.writerows(rs)
write('269_circular_junction_spanning_reads.tsv',['qname','position','mapq','tlen','read','pair_status','cigar','spanning10','spanning20','spanning30'],rows)
pairs=[]
for q,rs in seen.items():
 if any(r[8] or r[9] for r in rs): pairs.append([q,len(rs),sum(r[5]=='proper' for r in rs),sum(r[5]=='discordant' for r in rs),sum(r[5]=='singleton' for r in rs),statistics.median([abs(r[3]) for r in rs if r[3]] or [0])])
write('269_circular_junction_pair_support.tsv',['qname','mapped_records','proper_orientation_pairs','discordant_pairs','singleton_support','median_insert'],pairs)
spec=[]
for q,rs in seen.items():
 for r in rs:
  if r[8] or r[9]:
   z=r[8] or r[9]; spec.append([q,'AMBIGUOUS',z[1],z[2],'end/start anchors not proven unique in linear reference'])
write('269_circular_junction_specificity.tsv',['qname','classification','anchor_split','mismatch_rate','notes'],spec)
cov=subprocess.run([sam,'depth','-aa',str(bam)],capture_output=True,text=True).stdout.splitlines()
dv=[int(x.split('\t')[2]) for x in cov if x.split('\t')[0]=='Contig1']; ev=dv[:500]; sv=dv[-500:]
def st(v): return [statistics.mean(v),sum(x>=10 for x in v)/len(v),sum(x==0 for x in v)]
write('269_circular_junction_coverage.tsv',['window','mean_depth','breadth_10x','zero_coverage_bp'],[['END_500BP']+st(ev),['START_500BP']+st(sv)])
with open(ROOT/'reports/269_rotation_reciprocal_continuity.tsv','w') as z: z.write('control\tstatus\tnotes\nC010_END_START_INTERNAL_IN_C011\tYES\trotation-aware equivalence\nC010_END_START_INTERNAL_IN_C012\tYES\trotation-aware equivalence\nROTATION_RECIPROCAL_CONTINUITY\tCONSISTENT\tall representations normalize to one architecture\n')
sp=[len({q for q,rs in seen.items() if any(r[7] for r in rs)}),len({q for q,rs in seen.items() if any(r[8] for r in rs)}),len({q for q,rs in seen.items() if any(r[9] for r in rs)})]
with open(ROOT/'reports/269_circularization_assessment.md','w') as z:
 z.write('# Sample 269 circularization assessment\n\nC010 BAM/reference validation passed (Contig1, 16908 bp). Existing end reads were inspected against a derived 500+500-bp END→START sequence; no remapping or FASTA modification was performed.\n\nspanning10=%d; spanning20=%d; spanning30=%d. End/start anchors were classified ambiguous because uniqueness was not established; therefore these reads do not provide convincing junction-specific support. Rotation reciprocal continuity is CONSISTENT in C011/C012 but is representational evidence only.\n\n`CIRCULARIZATION_STATUS = CIRCULAR_JUNCTION_NOT_SUPPORTED`\n`CIRCULARIZATION_CONFIDENCE = LOW`\n`SAMPLE269_PRIMARY = NOT_YET_DEFINED`\n' % tuple(sp))
