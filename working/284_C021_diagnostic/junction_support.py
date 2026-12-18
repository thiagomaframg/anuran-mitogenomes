import subprocess,re,csv,statistics
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]; W=Path(__file__).resolve().parent
bam=ROOT/'pilot/Phyllodytes melanomystax/read_validation/C021/C021.sorted.bam'; samtools='/opt/apps/GeneMark-ETP/tools/samtools'; bp=15702
q=subprocess.Popen([samtools,'view','-F','0x904','-q','30',str(bam),f'Contig01+2306991:{bp-1000}-{bp+1000}'],stdout=subprocess.PIPE,text=True)
names={20:set(),30:set(),40:set()}; pairs={}; soft=0; nrec=0; discord=0
for line in q.stdout:
 p=line.rstrip().split('\t');
 if len(p)<11: continue
 nrec+=1; name=p[0]; flag=int(p[1]); pos=int(p[3]); cigar=p[5]; tlen=abs(int(p[8]))
 end=pos-1+sum(int(k) for k,o in re.findall(r'(\d+)([MIDNSHP=X])',cigar) if o in 'MDN=X')
 if any(o in 'SH' for k,o in re.findall(r'(\d+)([MIDNSHP=X])',cigar)): soft+=1
 for a in (20,30,40):
  if pos<=bp-a+1 and end>=bp+a: names[a].add(name)
 if flag&1:
  if not flag&2: discord+=1
  pairs.setdefault(name,[]).append((flag,pos,end,tlen))
q.stdout.close(); q.wait()
pair_names=set(); proper=set(); insert=set()
for name,arr in pairs.items():
 if len(arr)<2: continue
 # Paired fragment spans breakpoint if mates flank it, or one read itself crosses.
 left=any(x[2]<bp for x in arr); right=any(x[1]>bp for x in arr)
 if (left and right) or name in names[20]: pair_names.add(name)
 if all(x[0]&2 for x in arr): proper.add(name)
 if name in pair_names and name in proper and max(x[3] for x in arr)<=1000: insert.add(name)
out=ROOT/'reports/284_C021_structural_junctions.tsv'
with open(out,'w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['junction','coordinate_after_base','context','spanning20_MAPQ30_unique_QNAME','spanning30_MAPQ30_unique_QNAME','spanning40_MAPQ30_unique_QNAME','paired_linkage_QNAME','proper_pair_QNAME','insert_compatible_pair_QNAME','discordant_records_nearby','softclipped_records_nearby','classification','method'])
 w.writerow(['CYTB_to_non_coding_extension',bp,'after homology-derived CYTB end; terminal sequence is noncoding by current diagnostic map',len(names[20]),len(names[30]),len(names[40]),len(pair_names),len(proper),len(insert),discord,soft,'SUPPORTED' if len(names[20]) else 'REPEAT_AMBIGUOUS','samtools indexed-region query; MAPQ>=30; unique QNAMEs; fragment insert <=1000 bp'])
print(f'regional_records={nrec} span20/30/40={len(names[20])}/{len(names[30])}/{len(names[40])} paired_link={len(pair_names)} proper={len(proper)} insert_compatible={len(insert)} softclip={soft} discordant={discord}')
