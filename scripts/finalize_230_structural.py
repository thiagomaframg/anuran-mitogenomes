#!/usr/bin/env python3
"""Local, existing-BAM-only structural audit for sample 230."""
import csv, re, statistics, subprocess
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]; SAMTOOLS='/opt/apps/GeneMark-ETP/tools/samtools'
# Coordinates are apparent alignment transitions only, not asserted unique joins.
TESTS=[
 ('CORE_TO_C044','C044','pilot/Nyctimantis brunoi/read_validation/C044/C044.sorted.bam','Contig1',15876,600,1289,'C044 alignment transition relative to core'),
 ('CORE_TO_OPTION1','OPTION1','pilot/Nyctimantis_brunoi/mapping/manual_option1/reads.sorted.bam','Contig1',16007,600,2379,'Option 1 alignment transition relative to core'),
 ('C044_TO_OPTION1','OPTION1','pilot/Nyctimantis_brunoi/mapping/manual_option1/reads.sorted.bam','Contig1',17554,600,1090,'Option 1 terminal transition relative to C044')]
def cmd(a): return subprocess.check_output(a,text=True)
def rend(pos,cigar):
 for n,o in re.findall(r'(\d+)([MIDNSHP=X])',cigar):
  if o in 'M=XDN': pos+=int(n)
 return pos-1
def orient(f): return ('R' if f&16 else 'F')+('R' if f&32 else 'F')
def assess(t):
 rid,hyp,rel,cont,b,flank,nominal,note=t; bam=ROOT/rel
 raw=cmd([SAMTOOLS,'view',str(bam),f'{cont}:{max(1,b-flank)}-{b+flank}'])
 rs=[]
 for line in raw.splitlines():
  x=line.split('\t')
  if len(x)<11 or x[5]=='*': continue
  f,p,mq,mp=int(x[1]),int(x[3]),int(x[4]),int(x[7]); rs.append(dict(q=x[0],f=f,p=p,mp=mp,e=rend(p,x[5]),mq=mq,c=x[5]))
 prim=[r for r in rs if not(r['f']&0x904) and r['mq']>=20]
 s20=[r for r in prim if r['p']<=b-19 and r['e']>=b+20]
 s30=[r for r in prim if r['p']<=b-29 and r['e']>=b+30]
 q20={r['q'] for r in s20}; q30={r['q'] for r in s30}
 paired={r['q'] for r in s20 if r['f']&1 and not(r['f']&8)}
 proper={r['q'] for r in s20 if r['f']&2}; disc={r['q'] for r in s20 if r['f']&1 and not(r['f']&2)}
 # FR is assessed in coordinate order: the left record must be F/right mate R;
 # inspecting a right-hand read alone naturally yields RF and is not abnormal.
 abnormal={r['q'] for r in s20 if r['f']&1 and r['mp']>0 and ((r['p']<=r['mp'] and orient(r['f'])!='FR') or (r['p']>r['mp'] and orient(r['f'])!='RF'))}
 clips={r['q'] for r in prim if 'S' in r['c'] and (abs(r['p']-b)<=100 or abs(r['e']-b)<=100)}
 d=cmd([SAMTOOLS,'depth','-aa','-Q','20','-q','20','-r',f'{cont}:{max(1,b-flank)}-{b+flank}',str(bam)])
 vals=[int(x.split('\t')[2]) for x in d.splitlines()]
 cov=dict(region_id=rid,candidate=hyp,coordinates=f'{max(1,b-flank)}-{b+flank}',mean_depth=f'{statistics.mean(vals):.3f}',median_depth=f'{statistics.median(vals):.3f}',min_depth=min(vals),max_depth=max(vals),breadth_1x=f'{sum(x>=1 for x in vals)/len(vals):.6f}',breadth_5x=f'{sum(x>=5 for x in vals)/len(vals):.6f}',breadth_10x=f'{sum(x>=10 for x in vals)/len(vals):.6f}',breadth_20x=f'{sum(x>=20 for x in vals)/len(vals):.6f}',zero_coverage_bp=sum(x==0 for x in vals))
 sup=dict(region_id=rid,hypothesis=hyp,boundary_coordinate=b,boundary_definition='REPEAT_AMBIGUOUS',spanning20=len(q20),spanning30=len(q30),supporting_pairs=len(paired),proper_pairs=len(proper),discordant_pairs=len(disc),abnormal_orientation=len(abnormal),soft_clipped_reads=len(clips),mean_boundary_depth=f'{statistics.mean(vals):.3f}',repeat_context='AMBIGUOUS_REPEAT_CONTEXT',structural_status='AMBIGUOUS_REPETITIVE_EXTENSION',notes=note)
 comp=[dict(region_id=rid,qname=q,evidence_class='REPEAT_AMBIGUOUS',notes='Direct boundary-spanning alignment; homologous/repetitive context prevents architecture-specific assignment.') for q in sorted(q20)]
 return cov,sup,comp
def write(path,rows):
 with open(ROOT/path,'w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
out=[assess(t) for t in TESTS]
write('reports/230_discriminating_region_coverage.tsv',[x[0] for x in out]);write('reports/230_extension_boundary_support.tsv',[x[1] for x in out])
comp=[z for _,_,g in out for z in g] or [dict(region_id='NA',qname='NA',evidence_class='NA',notes='No mapQ>=20 direct spanning QNAMEs.')];write('reports/230_competing_read_evidence.tsv',comp)
write('reports/230_structural_pairwise_comparison.tsv',[
 dict(comparison='CORE_16397_vs_C044',principal_aligned_bp=15863,nucleotide_identity='99.96%',orientation='FORWARD',unaligned_core_bp=534,unaligned_other_bp=1810,structural_relation='COMPLEX_REPETITIVE_DIFFERENCE',details='C044 0-15876 aligns to core 365-16233; separate C044 17263-17593/core 0-336 terminal homology prevents a unique boundary.'),
 dict(comparison='CORE_16397_vs_OPTION1',principal_aligned_bp=15924,nucleotide_identity='99.97%',orientation='FORWARD',unaligned_core_bp=315,unaligned_other_bp=2769,structural_relation='COMPLEX_REPETITIVE_DIFFERENCE; CIRCULAR_REPRESENTATION_DIFFERENCE',details='Option1 0-16007 aligns to core 315-16397; Option1 17726-18776 homologous to core 0-1365.'),
 dict(comparison='C044_vs_OPTION1',principal_aligned_bp=17178,nucleotide_identity='99.92%',orientation='FORWARD',unaligned_core_bp=495,unaligned_other_bp=1272,structural_relation='COMPLEX_REPETITIVE_DIFFERENCE',details='C044 0-17191 aligns to Option1 50-17554; alignment contains 313-bp reference deletion. Nonaligned ends are not a uniquely bounded insertion.')])
regions=[
 dict(region_id='CORE_TO_C044',candidate='C044',coordinates='C044:15877-17686 (apparent extra interval)',length_bp=1289,difference_type='COMPLEX_REPETITIVE_DIFFERENCE',comparison='CORE_16397_vs_C044',unique_or_repetitive='AMBIGUOUS_REPEAT_CONTEXT',homology_elsewhere='YES: terminal C044/core homology',boundary_definition='REPEAT_AMBIGUOUS',notes='Nominal difference 1,289 bp; 1,810 bp outside principal PAF block includes terminally homologous sequence.'),
 dict(region_id='CORE_TO_OPTION1',candidate='OPTION1',coordinates='Option1:16008-18776 (apparent extra interval)',length_bp=2379,difference_type='COMPLEX_REPETITIVE_DIFFERENCE',comparison='CORE_16397_vs_OPTION1',unique_or_repetitive='AMBIGUOUS_REPEAT_CONTEXT',homology_elsewhere='YES: Option1 17726-18776 homologous to core 0-1365',boundary_definition='REPEAT_AMBIGUOUS',notes='Nominal difference 2,379 bp; mapped/unmapped representation affected by terminal homology.'),
 dict(region_id='C044_TO_OPTION1',candidate='OPTION1',coordinates='Option1:17555-18776 plus 1-50 (apparent nonaligned ends)',length_bp=1090,difference_type='REPEAT_COPY_NUMBER_DIFFERENCE/COMPLEX_REPETITIVE_DIFFERENCE',comparison='C044_vs_OPTION1',unique_or_repetitive='AMBIGUOUS_REPEAT_CONTEXT',homology_elsewhere='YES: 313-bp alignment deletion and terminal end homology',boundary_definition='REPEAT_AMBIGUOUS',notes='Nominal difference 1,090 bp; apparent nonaligned ends total 1,272 bp and are not a unique insertion.')]
write('reports/230_discriminating_regions.tsv',regions)
write('reports/230_repeat_context.tsv',[dict(region_id=r['region_id'],classification='AMBIGUOUS_REPEAT_CONTEXT',homology_elsewhere=r['homology_elsewhere'],interpretation='Repeated/terminally homologous sequence prevents assigning a spanning read to one copy or architecture.') for r in regions])
write('reports/230_architecture_evidence_matrix.tsv',[
 dict(hypothesis='CORE_16397',length=16397,unique_structural_support=0,shared_support='Internal shared sequence only',repeat_ambiguous_support='All extension alternatives',unsupported_boundaries='Direct core-to-extended alternative not uniquely supported',discordant_pairs='See boundary report',soft_clipping='See boundary report',coverage_anomalies='No global inference made',major_counterevidence='Historical direct circular junction not supported; terminal homologous repeat',overall_structural_status='AMBIGUOUS_REPETITIVE_CORE_REFERENCE'),
 dict(hypothesis='INTERMEDIATE_17686',length=17686,unique_structural_support=0,shared_support='Direct transition reads in repeat context',repeat_ambiguous_support='CORE_TO_C044',unsupported_boundaries='No architecture-specific C044 extension boundary',discordant_pairs='See boundary report',soft_clipping='See boundary report',coverage_anomalies='Localized coverage only',major_counterevidence='C044 extra sequence has terminal/core homology',overall_structural_status='AMBIGUOUS_REPETITIVE_EXTENSION'),
 dict(hypothesis='EXTENDED_18776',length=18776,unique_structural_support=0,shared_support='Direct transition reads in repeat context',repeat_ambiguous_support='CORE_TO_OPTION1; C044_TO_OPTION1',unsupported_boundaries='No architecture-specific Option1 boundary',discordant_pairs='See boundary report',soft_clipping='See boundary report',coverage_anomalies='Historical gaps/clipping documented',major_counterevidence='Terminal homology; 313-bp indel in C044/Option1 alignment; circular junction unsupported',overall_structural_status='AMBIGUOUS_REPETITIVE_EXTENSION')])
with open(ROOT/'reports/230_structural_assessment.md','w') as h:h.write('''# Sample 230 — structural assessment (existing PE150 evidence only)\n\n## Scope\n\nOnly pre-existing BAM/BAI files for the 16,397-bp historical core, C044 (17,686 bp), and historical Option 1 (18,776 bp), plus local assembly alignments, were used. No remapping, assembly, MitoFinder, or circular-junction test was performed.\n\n## Structural comparison\n\nCore/C044, core/Option1, and C044/Option1 retain long high-identity primary alignments (15,863 bp at 99.96%; 15,924 bp at 99.97%; 17,178 bp at 99.92%). Terminal homology and a 313-bp indel representation prevent unique placement of nominal length differences. Thus 1,289 bp, 1,090 bp, and 2,379 bp are repeat-complex differences, not uniquely delimited simple extensions.\n\n## PE150 conclusion\n\nDirect boundary-spanning reads are tabulated separately, but all occur in repeat-ambiguous context and do not give architecture-specific linkage. No hypothesis can be selected defensibly.\n\n`PE150_DISCRIMINATES_230_ARCHITECTURE = NO`  \n`BEST_SUPPORTED_ARCHITECTURE = NONE`  \n`PE150_INFORMATION_LIMIT_230 = YES`\n\nThe historical unsupported circular junction was not retested. `SAMPLE230_PRIMARY = NOT_YET_DEFINED`; `SAMPLE230_MITOFINDER_ALLOWED = NO`; `CIRCULARIZATION_TEST_ALLOWED = NO`.\n''')
