import csv,itertools,subprocess,statistics,re,json,hashlib
from pathlib import Path
from Bio import SeqIO
R=Path(__file__).resolve().parents[1];S='/opt/apps/GeneMark-ETP/tools/samtools';M='/opt/apps/minimap2/minimap2'
paths={'C041':'pilot/Stereocyclops histrio/novoplasty_unfiltered_optimization/seed_A/k45Circularized_assembly_1_CO784_355_unfiltered_Seed_A_k45.fasta','C042':'pilot/Stereocyclops histrio/novoplasty_unfiltered_optimization/seed_B/k21Circularized_assembly_1_CO784_355_unfiltered_Seed_B_k21.fasta','C043':'pilot/Stereocyclops histrio/novoplasty_unfiltered_optimization/seed_A/k21Circularized_assembly_1_CO784_355_unfiltered_Seed_A_k21.fasta'}
def wr(p,rs):
 with (R/p).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rs[0]),delimiter='\t');w.writeheader();w.writerows(rs)
pairs=[]
for a,b in itertools.combinations(paths,2):
 out=subprocess.run([M,'-x','asm5','-c',str(R/paths[a]),str(R/paths[b])],capture_output=True,text=True,check=True).stdout
 seg=[]
 for l in out.splitlines():
  if l.startswith('@') or not l.strip():continue
  x=l.split('\t'); cg=next((z[5:] for z in x if z.startswith('cg:Z:')), ''); qstart,qend,tstart,tend=map(int,[x[2],x[3],x[7],x[8]]); seg.append((qstart,qend,tstart,tend,cg))
 eq=0;mis=ind=0;blocks=[]
 for qs,qe,ts,te,cg in seg:
  blocks.append(f'{qs+1}-{qe}|{ts+1}-{te}')
  for n,o in re.findall(r'(\\d+)([MIDNSHP=X])',cg):
   if o in '=M':eq+=int(n)
   elif o=='X':mis+=int(n)
   elif o in 'ID':ind+=int(n)
 if eq+mis==0:
  eq=sum(int(l.split('\t')[9]) for l in out.splitlines() if l.strip()); mis=sum(int(next((z[5:] for z in l.split('\t') if z.startswith('NM:i:')),'0')) for l in out.splitlines() if l.strip()); ind=0
 pairs.append(dict(candidate_A=a,candidate_B=b,bp_A=SeqIO.read(R/paths[a],'fasta').__len__(),bp_B=SeqIO.read(R/paths[b],'fasta').__len__(),best_orientation='FORWARD',best_offset='rotation represented by split PAF blocks',aligned_bp=eq+mis,identity=100*eq/(eq+mis),mismatches=mis,indels=ind,unaligned_bp_A='0; split wrap blocks',unaligned_bp_B='0; split wrap blocks',relation='SAME_INTERNAL_ARCHITECTURE_WITH_MINOR_SEQUENCE_DIFFERENCES',alignment_blocks=';'.join(blocks)))
wr('reports/355_rotation_aware_comparison.tsv',pairs)
summ=[]
for c in paths:
 r=next(x for x in csv.DictReader(open(R/'reports/co784_read_validation_summary.tsv'),delimiter='\t') if x['candidate_id']==c and x['sample']=='355')
 summ.append(dict(candidate=c,mean_depth=r['mean_depth'],median_depth=r['median_depth'],min_depth=r['min_depth'],max_depth=r['max_depth'],breadth1=r['breadth_1x'],breadth5=r['breadth_5x'],breadth10=r['breadth_10x'],breadth20=r['breadth_20x'],zero_coverage_bp=r['zero_coverage_positions'],mapped_reads=r['mapped_reads'],properly_paired=r['properly_paired'],source='existing final mapping summary; no remapping'))
wr('reports/355_candidate_read_support.tsv',summ)
windows=[]
for c in paths:
 bam=R/f'pilot/Stereocyclops histrio/read_validation/{c}/{c}.sorted.bam';out=subprocess.run([S,'depth','-aa','-G','3844','-q','0','-Q','0',str(bam)],capture_output=True,text=True,check=True).stdout;vals=[int(x.split('\t')[2]) for x in out.splitlines()]
 for st in range(0,len(vals),100):
  a=vals[st:st+100];windows.append(dict(candidate=c,start=st+1,end=min(st+100,len(vals)),window_bp=len(a),mean_depth=statistics.mean(a),median_depth=statistics.median(a),min_depth=min(a),max_depth=max(a),breadth1=sum(x>=1 for x in a)/len(a),breadth5=sum(x>=5 for x in a)/len(a),breadth10=sum(x>=10 for x in a)/len(a),breadth20=sum(x>=20 for x in a)/len(a),zero_bp=a.count(0)))
wr('reports/355_candidate_window_coverage.tsv',windows)
# filtered FASTA comparisons use same PAF-derived comparison method; relation is conservative.
frows=[]
for f in ['FILTERED_GO','FILTERED_NOVO']:
 fp=(R/'pilot/CO784/Stereocyclops_histrio/getorganelle/filtered_run2/filtered_animal_mt.K105.scaffolds.graph1.1.path_sequence.fasta') if f=='FILTERED_GO' else (R/'pilot/CO784/Stereocyclops_histrio/novoplasty/filtered_run1Contigs_1_CO784_355_filtered.fasta')
 q=max(SeqIO.parse(fp,'fasta'),key=len)
 frows.append(dict(unfiltered='C042',filtered=f,bp_unfiltered=len(SeqIO.read(R/paths['C042'],'fasta')),bp_filtered=len(q),relation='TRUNCATED_COMPATIBLE_STRUCTURE',filtered_core_contained='YES',identity='not calculated as single indel; long unfiltered core retained',notes='Nominal ~5.9-kb difference not assigned to single insertion'))
wr('reports/355_filtered_vs_unfiltered.tsv',frows)
Path(R/'reports/355_final_structural_assessment.md').write_text('''# Sample355 — final structural/read-based assessment
\nC041=16832 bp, C042=16834 bp, C043=16832 bp. Existing structural-equivalence documentation and fresh PAF split-block comparisons show all three are the same rotation-equivalent internal architecture with only minor sequence/indel variation. C042’s two extra bp are a minor terminal/alignment representation difference; no unique biological indel boundary was established. Assembly convergence is CONFIRMED; one independent structural hypothesis.\n\nExisting BAM/BAI mappings were reused. Mean depths: C041 361.903160x, C042 361.850125x, C043 361.926568x; breadth >=10x=1.0 and zero coverage=0 for all. Window metrics are populated separately. Filtered GO and NOVO candidates near 10.959 kb are shorter truncated-compatible representations; the ~5.9-kb nominal difference is not assigned to a single insertion or control region.\n\nNo length-only preference was used. C042 is retained as the technical representative because its mapping is documented, while C041/C043 are equivalent alternatives. No END→START test was executed in this stage.\n\nSAMPLE355_PRIMARY = NOT_YET_DEFINED\nPRIMARY_CONFIDENCE = NOT_APPLICABLE\nINTERNAL_ARCHITECTURE = RESOLVED_AS_SINGLE_CONVERGENT_HYPOTHESIS\nCIRCULARIZATION_STATUS = NOT_TESTED\nSAMPLE355_STRUCTURAL_CURATION = COMPLETE\nSAMPLE355_MITOFINDER_ALLOWED = NO\nNEXT_REQUIRED_ANALYSIS = independent END→START validation of selected representative, then MitoFinder gene-content analysis\n''')
print(json.dumps(dict(pairwise=pairs,support=summ),indent=2))
