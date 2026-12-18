import csv,subprocess,edlib,tempfile
from pathlib import Path
R=Path('.'); out=R/'working/322_rotation_normalized';out.mkdir(parents=True,exist_ok=True)
gs=[]
for r in csv.DictReader(open(R/'reports/co784_unfiltered_structural_groups_equivalence.tsv'),delimiter='\t'):
 if r['sample']=='322': gs.append((r['structural_group_id'],r['representative_fasta'],r['representative_bp'],r['members_seed_kmer']))
def read(p): return ''.join(x.strip().upper() for x in open(R/p) if not x.startswith('>'))
def rc(s): return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
S={g[0]:read(g[1]) for g in gs}
rows=[]
for i in range(6):
 for j in range(i+1,6):
  a,b=gs[i][0],gs[j][0]; best=None
  for orient,lab in [(S[b],'FORWARD'),(rc(S[b]),'REVERSE_COMPLEMENT')]:
   with tempfile.TemporaryDirectory(dir=str(out)) as d:
    q=Path(d)/'q';t=Path(d)/'t';q.write_text('>q\n'+S[a]+'\n');t.write_text('>t\n'+orient+orient+'\n')
    p=subprocess.run(['/opt/apps/minimap2/minimap2','-x','asm5','-c',str(t),str(q)],capture_output=True,text=True)
    off=0
    for l in p.stdout.splitlines():
     x=l.split('\t');
     if len(x)>2: off=int(x[2])%len(orient);break
   rb=orient[off:]+orient[:off]; z=edlib.align(S[a],rb,mode='NW',task='path'); score=z['editDistance']
   if best is None or score<best[0]: best=(score,lab,off)
  score,lab,off=best; aligned=min(len(S[a]),len(S[b]))-score; ident=100*(aligned)/max(len(S[a]),len(S[b]))
  rel='NEAR_IDENTICAL_SAME_STRUCTURE' if score<max(len(S[a]),len(S[b]))*.01 else 'AMBIGUOUS_REPEAT_MEDIATED_DIFFERENCE'
  rows.append([a,b,len(S[a]),len(S[b]),lab,off,aligned,ident,score,abs(len(S[a])-len(S[b])),abs(len(S[a])-len(S[b])),rel])
with open(R/'reports/322_rotation_aware_comparison.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['candidate_A','candidate_B','bp_A','bp_B','best_orientation','best_circular_offset','aligned_bp','identity','mismatches','unaligned_A_bp','unaligned_B_bp','relation']);w.writerows(rows)
with open(R/'reports/322_unfiltered_structural_hypotheses.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['hypothesis','representative_group','representative_bp','member_groups','member_seed_kmers','structural_interpretation']);w.writerow(['H1','322_struct_1/2/3/4/5/6','16945–16990','all six','all documented seed/k-mer members','UNRESOLVED; rotation-aware comparisons completed but length/sequence differences require cautious interpretation'])
with open(R/'reports/322_unfiltered_discriminating_regions.tsv','w') as f:f.write('candidate_A\tcandidate_B\tregion\tstatus\tnotes\nALL\tALL\tNA\tUNRESOLVED\tNo regions localized in this no-read stage; filtered comparison deferred.\n')
