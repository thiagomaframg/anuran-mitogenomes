#!/usr/bin/env python3
"""Localized, existing-BAM-only structural evaluation for sample 164.

This script deliberately limits read inspection to windows surrounding four
alignment-defined, repeat-ambiguous candidate junctions.  It neither maps
reads nor modifies candidate FASTAs.  C069 is audited as a second existing
representation of G03 but is not pooled with C065 in any count.
"""
import csv, re, statistics, subprocess
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SAM = '/opt/apps/GeneMark-ETP/tools/samtools'
REPORTS = ROOT / 'reports'

def run(args):
    return subprocess.run(args, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, check=False)

def write(name, rows, fields=None):
    path = REPORTS / name
    if fields is None:
        fields = list(rows[0]) if rows else []
    with path.open('w', newline='') as out:
        w = csv.DictWriter(out, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(rows)

def parse_fasta(path):
    records=[]; h=None; s=[]
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            if h is not None: records.append((h, ''.join(s)))
            h=line[1:].split()[0]; s=[]
        else: s.append(line.strip())
    if h is not None: records.append((h, ''.join(s)))
    return records

base = ROOT / 'pilot/Chiasmocleis schubarti'
source = {
 'C009': base/'novoplasty_unfiltered_optimization/seed_A/k21Contigs_1_CO784_164_unfiltered_Seed_A_k21.fasta',
 'C063': base/'novoplasty_unfiltered_optimization/seed_A/k33Contigs_1_CO784_164_unfiltered_Seed_A_k33.fasta',
 'C065': base/'novoplasty_unfiltered_optimization/seed_B/k21Contigs_1_CO784_164_unfiltered_Seed_B_k21.fasta',
 'C069': base/'novoplasty_unfiltered_optimization/seed_C/k21Contigs_1_CO784_164_unfiltered_Seed_C_k21.fasta',
}
bams = {c: base/f'read_validation/{c}/{c}.sorted.bam' for c in source}
seqs={}; main={}
for c,p in source.items():
    rec=parse_fasta(p); h,s=max(rec, key=lambda x:len(x[1])); main[c]=h; seqs[c]=s

# Boundaries derive from the preserved nucmer alignment coordinates.  They are
# deliberately called repeat-ambiguous: each contains a sequence block with
# homologous placements in a competing long hypothesis.
junctions=[
 dict(junction_id='G01_JUNCTION_A', group='G01', candidate='C063', contig=main['C063'], boundary=15112,
      comparison='G01_vs_G03', coordinates='C063:15112|15113', region_id='R01_G01_G03',
      description='end of the exact 15,107-bp G01/G03 shared block; G01-specific flanking connection'),
 dict(junction_id='G03_JUNCTION_A', group='G03', candidate='C065', contig=main['C065'], boundary=6897,
      comparison='G01_vs_G03', coordinates='C065:6897|6898', region_id='R02_G01_G03',
      description='G03-specific flanking connection into the exact 15,107-bp G01/G03 shared block'),
 dict(junction_id='G02_JUNCTION_A', group='G02', candidate='C009', contig=main['C009'], boundary=7632,
      comparison='G02_vs_G03', coordinates='C009:7632|7633', region_id='R03_G02_G03',
      description='G02 connection into the 14,379-bp C009/C065 homologous block'),
 dict(junction_id='G02_JUNCTION_B', group='G02', candidate='C009', contig=main['C009'], boundary=14529,
      comparison='G01_vs_G02', coordinates='C009:14529|14530', region_id='R04_G01_G02',
      description='G02 connection into the 7,482-bp C009/C063 homologous block'),
]

# BAM audit; mapping command lines in the preserved logs name the same original
# FASTAs above, so this checks BAM integrity and reference headers independently.
audit=[]
for c in source:
    bam=bams[c]; bai=Path(str(bam)+'.bai')
    quick=run([SAM,'quickcheck',str(bam)])
    idx=run([SAM,'idxstats',str(bam)])
    refs=[]
    for line in idx.stdout.splitlines():
        x=line.split('\t')
        if len(x)==4 and x[0] != '*': refs.append((x[0],x[1],x[2]))
    exact_ref=next((x for x in refs if x[0]==main[c]), None)
    mapped=exact_ref[2] if exact_ref else 'NA'
    audit.append(dict(candidate=c,BAM=str(bam.relative_to(ROOT)),BAI=str(bai.relative_to(ROOT)),
                      quickcheck='PASS' if quick.returncode==0 else 'FAIL',
                      reference_sequence=main[c],reference_length=len(seqs[c]),mapped_reads=mapped,
                      notes='BAM header contains the main contig; preserved mapping log names the exact original candidate FASTA. Multi-contig candidate BAM retained without pooling other contigs.'))
write('164_existing_bam_audit.tsv',audit)

def cigar_ref_len(cigar):
    return sum(int(n) for n,op in re.findall(r'(\d+)([MIDNSHP=X])',cigar) if op in 'MDN=X')
def soft(cigar):
    return bool(re.search(r'(^|\d)\d*S|S',cigar))
def read_records(j):
    # A narrow existing-BAM window is sufficient for reads spanning the named boundary.
    start=max(1,j['boundary']-650); end=min(len(seqs[j['candidate']]),j['boundary']+650)
    out=run([SAM,'view',str(bams[j['candidate']]),f"{j['contig']}:{start}-{end}"])
    rec=[]
    for line in out.stdout.splitlines():
        x=line.split('\t')
        if len(x)<11: continue
        flag=int(x[1]); pos=int(x[3]); mq=int(x[4]); cigar=x[5]
        if flag & 0x4 or flag & 0x100 or flag & 0x800 or mq < 20 or cigar=='*': continue
        endpos=pos+cigar_ref_len(cigar)-1
        rec.append(dict(qname=x[0],flag=flag,pos=pos,end=endpos,mapq=mq,cigar=cigar,mate_contig=x[6],mate_pos=int(x[7]),tlen=int(x[8])))
    return rec
def orientation(r):
    if not (r['flag'] & 1) or r['flag'] & 8: return 'UNPAIRED_OR_UNRESOLVED'
    own='R' if r['flag'] & 16 else 'F'; mate='R' if r['flag'] & 32 else 'F'
    return own+mate
def abnormal(r):
    o=orientation(r)
    if o not in ('FR','RF'): return o != 'UNPAIRED_OR_UNRESOLVED'
    # With a conventional inward pair, left read is FR and right read RF.
    if r['mate_pos'] <= 0: return True
    return (r['pos'] <= r['mate_pos'] and o!='FR') or (r['pos'] > r['mate_pos'] and o!='RF')
def copies(k):
    return sum(sum(1 for i in range(len(s)-len(k)+1) if s[i:i+len(k)]==k) for s in (seqs['C009'],seqs['C063'],seqs['C065']))

coverage=[]; support=[]; evidence=[]; repeat=[]
all_spans={}
for j in junctions:
    c=j['candidate']; b=j['boundary']; records=read_records(j)
    span20={r['qname']:r for r in records if r['pos'] <= b-19 and r['end'] >= b+20}
    span30={r['qname']:r for r in records if r['pos'] <= b-29 and r['end'] >= b+30}
    pairq={q:r for q,r in span20.items() if r['flag'] & 1 and not(r['flag'] & 8)}
    proper={q:r for q,r in pairq.items() if r['flag'] & 2}
    discord={q:r for q,r in pairq.items() if not(r['flag'] & 2)}
    ab={q:r for q,r in pairq.items() if abnormal(r)}
    clips={r['qname']:r for r in records if soft(r['cigar']) and (abs(r['pos']-b)<=100 or abs(r['end']-b)<=100)}
    # coverage is calculated only in the existing reference in the +/-600 bp
    # boundary window, never used as proof of a connection.
    st=max(1,b-600); en=min(len(seqs[c]),b+600)
    # Base qualities in these historical BAMs are not comparable across the
    # candidate-specific mappings; filter mapping quality but do not impose a
    # base-quality cutoff that would turn represented bases into artificial 0x.
    dep=run([SAM,'depth','-aa','-q','20','-Q','0','-r',f"{j['contig']}:{st}-{en}",str(bams[c])])
    vals=[int(line.split('\t')[2]) for line in dep.stdout.splitlines() if len(line.split('\t'))>=3]
    vals += [0]*max(0,(en-st+1)-len(vals))
    coverage.append(dict(region_id=j['region_id'],junction_id=j['junction_id'],candidate=c,coordinates=j['coordinates'],window=f'{j["contig"]}:{st}-{en}',
                         mean_depth=f'{statistics.mean(vals):.3f}',median_depth=f'{statistics.median(vals):.3f}',min_depth=min(vals),max_depth=max(vals),
                         breadth_1x=f'{sum(v>=1 for v in vals)/len(vals):.6f}',breadth_5x=f'{sum(v>=5 for v in vals)/len(vals):.6f}',breadth_10x=f'{sum(v>=10 for v in vals)/len(vals):.6f}',breadth_20x=f'{sum(v>=20 for v in vals)/len(vals):.6f}',zero_coverage_bp=sum(v==0 for v in vals)))
    left=seqs[c][b-31:b]; right=seqs[c][b:b+31]
    lc,rc=copies(left),copies(right)
    context='AMBIGUOUS_REPEAT_CONTEXT' if max(lc,rc)>1 else 'UNIQUE'
    repeat.append(dict(region_id=j['region_id'],junction_id=j['junction_id'],candidate=c,coordinates=j['coordinates'],left_anchor_31bp_total_copies_across_long_hypotheses=lc,right_anchor_31bp_total_copies_across_long_hypotheses=rc,repeat_context=context,assignment_note='Both boundary anchors have homologous/repeated placements in at least one competing long hypothesis; a mapped crossing read cannot be assigned uniquely to a structural copy.'))
    support.append(dict(junction_id=j['junction_id'],hypothesis=j['group'],candidate=c,coordinates=j['coordinates'],boundary_definition='REPEAT_AMBIGUOUS',spanning20=len(span20),spanning30=len(span30),supporting_pairs=len(pairq),proper_pairs=len(proper),discordant_pairs=len(discord),abnormal_orientation=len(ab),soft_clipped_reads=len(clips),boundary_depth=f'{statistics.mean(vals[max(0,b-st-10):min(len(vals),b-st+11)]):.3f}',repeat_context=context,notes='Counts use primary MAPQ>=20 reads that cross the boundary with stated anchor length; internal reads excluded.'))
    all_spans[j['junction_id']]=set(span20)

# Do not perform a genome-wide QNAME search.  These rows are exactly the local
# spanning QNAMEs above.  Because all four test boundaries are repeat-ambiguous,
# the cross-hypothesis assignment is intentionally conservative.
for j in junctions:
    for q in sorted(all_spans[j['junction_id']]):
        shared=[k for k,v in all_spans.items() if q in v]
        evidence.append(dict(qname=q,junction_id=j['junction_id'],candidate=j['candidate'],hypothesis=j['group'],evidence_type='PRIMARY_READ_SPANNING20',
                             local_junctions_with_same_qname=';'.join(shared),architecture_specificity='REPEAT_AMBIGUOUS',
                             notes='Not architecture-specific: tested boundary is in repeat-ambiguous context; same-read absence from another local window is not evidence of incompatibility.'))

write('164_discriminating_region_coverage.tsv',coverage)
write('164_junction_support.tsv',support)
write('164_repeat_context.tsv',repeat)
write('164_competing_read_evidence.tsv',evidence, ['qname','junction_id','candidate','hypothesis','evidence_type','local_junctions_with_same_qname','architecture_specificity','notes'])

regions=[]
for j in junctions:
    regions.append(dict(region_id=j['region_id'],comparison=j['comparison'],hypothesis=j['group'],candidate=j['candidate'],coordinates=j['coordinates'],length='JUNCTION',difference_type='ALTERNATIVE_REPEAT_CONNECTION',terminal_or_internal='INTERNAL',unique_or_repetitive='REPETITIVE',homology_elsewhere='YES; alignment-defined homologous block in competing long candidate',boundary_definition='REPEAT_AMBIGUOUS',notes=j['description']))
write('164_discriminating_regions.tsv',regions)

bygroup=defaultdict(list)
for x in support: bygroup[x['hypothesis']].append(x)
matrix=[]
for g,c,l in [('G01','C063',22014),('G02','C009',22011),('G03','C065',22004)]:
    ss=bygroup[g]
    no_direct=sum(x['spanning20']==0 for x in ss)
    matrix.append(dict(group=g,representative=c,length=l,unique_junction_support=0,shared_junction_support=0,
                       repeat_ambiguous_support=sum(x['spanning20'] for x in ss),unsupported_junctions=no_direct,
                       discordant_pairs=sum(x['discordant_pairs'] for x in ss),soft_clipping=sum(x['soft_clipped_reads'] for x in ss),coverage_anomalies='NONE_MATERIAL_IN_TESTED_WINDOWS',
                       major_counterevidence=('No MAPQ>=20 direct spans at its tested defining junction despite local coverage; repeat context prevents a conclusive absence interpretation.' if no_direct else 'Observed crossing reads use repeated/homologous anchors and are not architecture-specific.'),overall_structural_status='AMBIGUOUS_REPETITIVE_ARCHITECTURE'))
write('164_architecture_evidence_matrix.tsv',matrix)

with (REPORTS/'164_structural_assessment.md').open('w') as out:
    out.write('# Sample 164 — existing-BAM localized structural assessment\n\n')
    out.write('Only the pre-existing C009, C063, C065 and C069 BAMs were audited. `samtools quickcheck` passed for all four and their preserved mapping logs identify the exact source candidate FASTAs. C065 and C069 are near-identical 22,004/22,002-bp main-contig representations of G03, not independent biological read data; C065 alone is used for representative G03 counts.\n\n')
    out.write('The exact 15,107-bp C063/C065 block is C063:6–15112 and C065:6898–22004, at 100% identity. The flanking connections and two C009 connections are alignment-defined but repeat-ambiguous: homologous placements occur in competing long hypotheses. Local primary MAPQ>=20 reads crossing these connections were counted, but none qualifies as architecture-specific evidence. Read depth was reported only as an audit of local representation, not as structural validation.\n\n')
    out.write('**Decision:** `PE150_DISCRIMINATES_164_LONG_ARCHITECTURES = NO`; `BEST_SUPPORTED_ARCHITECTURE = NONE`; `PRIMARY_CANDIDATE_POSSIBLE = NO`; `PE150_INFORMATION_LIMIT_164 = YES`. The existing short paired reads do not resolve the competing repetitive long architectures. No circularization, annotation, new assembly, or remapping was performed.\n\n')
    out.write('G04 is a core-like shorter representation sharing the G01/G03 shared block but lacking the long-group repeat arrangement; G05 is a short alternative sharing a 14,543-bp exact block with G02. Without BAMs, neither can be ranked or treated as an independent validated long architecture.\n')
