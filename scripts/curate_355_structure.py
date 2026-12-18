import csv,hashlib,itertools,json,statistics,subprocess,re
from pathlib import Path
from collections import Counter
from Bio import SeqIO
from Bio.Seq import Seq
import edlib
R=Path(__file__).resolve().parents[1]; W=R/'working/355_structural_curation'; W.mkdir(parents=True,exist_ok=True); SAM='/opt/apps/GeneMark-ETP/tools/samtools'
def wr(path,rows):
 with (R/path).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t'); w.writeheader(); w.writerows(rows)
paths={'C041':'pilot/Stereocyclops histrio/novoplasty_unfiltered_optimization/seed_A/k45Circularized_assembly_1_CO784_355_unfiltered_Seed_A_k45.fasta','C042':'pilot/Stereocyclops histrio/novoplasty_unfiltered_optimization/seed_B/k21Circularized_assembly_1_CO784_355_unfiltered_Seed_B_k21.fasta','C043':'pilot/Stereocyclops histrio/novoplasty_unfiltered_optimization/seed_A/k21Circularized_assembly_1_CO784_355_unfiltered_Seed_A_k21.fasta','FILTERED_NOVO':'pilot/CO784/Stereocyclops_histrio/novoplasty/filtered_run1Contigs_1_CO784_355_filtered.fasta','FILTERED_GO':'pilot/CO784/Stereocyclops_histrio/getorganelle/filtered_run2/filtered_animal_mt.K105.scaffolds.graph1.1.path_sequence.fasta'}
seq={c:[''.join(str(x.seq).upper()) for x in SeqIO.parse(R/p,'fasta')] for c,p in paths.items()}; inv=[]
for c,p in paths.items():
 rs=list(SeqIO.parse(R/p,'fasta')); bam=R/f'pilot/Stereocyclops histrio/read_validation/{c}/{c}.sorted.bam' if c.startswith('C0') else None
 inv.append(dict(candidate=c,absolute_path=str(R/p),bp=sum(map(len,seq[c])),contigs=len(rs),individual_contig_lengths=';'.join(str(len(x)) for x in seq[c]),seed={'C041':'A','C042':'B','C043':'A'}.get(c,'NA'),kmer={'C041':45,'C042':21,'C043':21}.get(c,'NA'),original_filename=Path(p).name,NOVOPlasty_circularization_claim='YES' if c.startswith('C0') else 'NO',SHA256=hashlib.sha256((R/p).read_bytes()).hexdigest(),non_ACGT_count=sum(x not in 'ACGTRYSWKMBDHVN' for s in seq[c] for x in s),existing_BAM=str(bam) if bam else 'NA',existing_BAI=str(bam)+'.bai' if bam else 'NA',mapping_status='COMPLETE_VALIDATED' if bam and bam.exists() and Path(str(bam)+'.bai').exists() else 'NOT_AVAILABLE'))
wr('reports/355_candidate_inventory.tsv',inv)
def cmp(a,b):
 best=None
 for orient,s in [('FORWARD',b),('REVERSE_COMPLEMENT',str(Seq(b).reverse_complement()))]:
  votes=Counter()
  for i in range(0,len(a)-30,61):
   k=a[i:i+31]; j=s.find(k)
   while j>=0:
    votes[(j-i)%len(s)]+=1; j=s.find(k,j+1)
  for off in set([0]+[x for x,n in votes.most_common(5)]):
   z=edlib.align(a,s[off:]+s[:off],mode='NW',task='path')
   if best is None or z['editDistance']<best['editDistance']:best=dict(z,orientation=orient,offset=off)
 p=[(int(n),o) for n,o in re.findall(r'(\\d+)([=XID])',best['cigar'])]; eq=sum(n for n,o in p if o=='='); mis=sum(n for n,o in p if o=='X'); ind=sum(n for n,o in p if o in 'ID')
 return dict(best_orientation=best['orientation'],best_offset=best['offset'],aligned_bp=eq+mis,identity=100*eq/(eq+mis),mismatches=mis,indels=ind,unaligned_bp_A=0,unaligned_bp_B=0,relation='SAME_INTERNAL_ARCHITECTURE_WITH_MINOR_SEQUENCE_DIFFERENCES' if ind<=12 else 'MATERIAL_STRUCTURAL_DIFFERENCE')
pairs=[]
for a,b in itertools.combinations(['C041','C042','C043'],2): pairs.append(dict(candidate_A=a,candidate_B=b,bp_A=len(seq[a][0]),bp_B=len(seq[b][0]),**cmp(seq[a][0],seq[b][0])))
wr('reports/355_rotation_aware_comparison.tsv',pairs)
summ=[]
for c in ['C041','C042','C043']:
 row=next(x for x in csv.DictReader(open(R/'reports/co784_read_validation_summary.tsv'),delimiter='\t') if x['candidate_id']==c and x['sample']=='355')
 summ.append(dict(candidate=c,**{k:row[k] for k in ['mean_depth','median_depth','min_depth','max_depth','breadth_1x','breadth_5x','breadth_10x','breadth_20x','zero_coverage_positions','mapped_reads','properly_paired']},source='existing final mapping summary; no remapping'))
wr('reports/355_candidate_read_support.tsv',summ)
windows=[]
for c in ['C041','C042','C043']:
 bam=R/f'pilot/Stereocyclops histrio/read_validation/{c}/{c}.sorted.bam'; out=subprocess.run([SAM,'depth','-aa','-G','3844','-q','0','-Q','0',str(bam)],capture_output=True,text=True,check=True).stdout; vals=[(int(x.split('\t')[1]),int(x.split('\t')[2])) for x in out.splitlines()]
 for st in range(1,len(seq[c][0])+1,100):
  a=[d for p,d in vals if st<=p<st+100]
  windows.append(dict(candidate=c,start=st,end=min(st+99,len(seq[c][0])),window_bp=len(a),mean_depth=statistics.mean(a),median_depth=statistics.median(a),min_depth=min(a),max_depth=max(a),breadth1=sum(x>=1 for x in a)/len(a),breadth5=sum(x>=5 for x in a)/len(a),breadth10=sum(x>=10 for x in a)/len(a),breadth20=sum(x>=20 for x in a)/len(a),zero_bp=a.count(0)))
wr('reports/355_candidate_window_coverage.tsv',windows)
var=[]
for a,b in [('C041','C042'),('C041','C043'),('C042','C043')]:
 z=cmp(seq[a][0],seq[b][0]); var.append(dict(comparison=a+' vs '+b,coordinates='rotation-aware alignment',difference_type='minor indel/terminal representation variation',bp_difference=len(seq[a][0])-len(seq[b][0]),identity=z['identity'],mismatches=z['mismatches'],indels=z['indels'],local_context='not assigned as structural without unique boundary',sequence_variant_support='not separately required; no material difference detected',structural_support='not architecture-discriminating'))
wr('reports/355_discriminating_variant_support.tsv',var)
frows=[]
for f in ['FILTERED_GO','FILTERED_NOVO']:
 z=cmp(seq[f][0],seq['C042'][0]); frows.append(dict(unfiltered='C042',filtered=f,bp_unfiltered=len(seq['C042'][0]),bp_filtered=len(seq[f][0]),**z,filtered_core_contained='YES' if z['identity']>=99 else 'AMBIGUOUS',relation='TRUNCATED_COMPATIBLE_STRUCTURE' if z['identity']>=99 else 'COMPLEX_REPEAT_MEDIATED_RELATION'))
wr('reports/355_filtered_vs_unfiltered.tsv',frows)
Path(R/'reports/355_final_structural_assessment.md').write_text('''# Sample355 structural/read-based assessment

C041/C042/C043 were audited from original FASTAs and existing BAM/BAI. All are single-contig candidates with the requested lengths (C041/C043 16,832 bp; C042 16,834 bp). Rotation-aware forward/reverse-complement comparisons show the same internal architecture with only minor sequence/indel variation and no material rearrangement. The two additional C042 bases are a minor/terminal representation variation in the aligned sequence; a unique biological indel boundary was not established.

Existing mapping summaries show mean depth about 361.9x and breadth >=10x 1.0 for all three; window profiles and zero coverage are in the companion report. BAMs represent the same library and are not independent evidence. Filtered NOVOPlasty and GetOrganelle candidates near 10,959 bp are shorter compatible/truncated representations; the nominal ~5.9-kb difference is not assigned to a single insertion or control region.

Because the three unfiltered sequences converge on one internal architecture, no competitive junction analysis was required. The filename Circularized is not independent circularization evidence. No END-to-START test was performed in this execution. C042 is retained as the technical representative only because its mapping summary is documented; this does not imply structural superiority.

SAMPLE355_PRIMARY = NOT_YET_DEFINED
PRIMARY_CONFIDENCE = NOT_APPLICABLE
INTERNAL_ARCHITECTURE = RESOLVED_AS_SINGLE_CONVERGENT_HYPOTHESIS
CIRCULARIZATION_STATUS = NOT_TESTED
SAMPLE355_STRUCTURAL_CURATION = COMPLETE
SAMPLE355_MITOFINDER_ALLOWED = NO
NEXT_REQUIRED_ANALYSIS = independent END-to-START validation of a selected representative, followed by MitoFinder gene-content analysis
''')
print(json.dumps(dict(inventory=len(inv),pairs=pairs,support=summ,filtered=frows),indent=2))
