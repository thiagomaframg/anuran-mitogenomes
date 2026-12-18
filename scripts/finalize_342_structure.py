"""Integrate completed sample342 evidence without rerunning analyses."""
import csv, hashlib, json
from pathlib import Path
R=Path(__file__).resolve().parents[1]
def read(name):
    with (R/name).open() as f: return list(csv.DictReader(f,delimiter='\t'))
def write(name,rows):
    with (R/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
inventory=read('reports/342_candidate_inventory.tsv')
for row in inventory:
    p=Path(row['absolute_path']);assert hashlib.sha256(p.read_bytes()).hexdigest()==row['SHA256']
    seq=''.join(x.strip() for x in p.read_text().splitlines() if not x.startswith('>')).upper()
    row['non_ACGT_count']=sum(x not in 'ACGT' for x in seq)
    row['non_IUPAC_count']=sum(x not in 'ACGTRYSWKMBDHVN' for x in seq)
    row['upstream_original_path']='NA'
    row['largest_record_sequence_match']='NA'
    if row['candidate']=='FILTERED_NOVO':
        upstream=Path(str(p).replace('_longest.fasta','.fasta'))
        records=[]
        for line in upstream.read_text().splitlines():
            if line.startswith('>'): records.append('')
            elif records: records[-1]+=line.strip()
        assert max(records,key=len).upper()==seq
        row['upstream_original_path']=str(upstream)
        row['largest_record_sequence_match']='YES; original has 2 records, lengths 13138/2998; not concatenated'
write('reports/342_candidate_inventory.tsv',inventory)
support=read('reports/342_unfiltered_read_support.tsv')
for row in support:
    records=[]
    for line in (R/f"working/342_structural_curation/{row['candidate']}.mapped.sam").open():
        if line.startswith('@'): continue
        flag=int(line.split('\t')[1])
        if not flag&3844: records.append(flag)
    row['mapped_primary_QC_records']=len(records)
    row['properly_paired_primary_QC_records']=sum(bool(x&2) for x in records)
    row['properly_paired_percent_of_mapped_primary_QC']=100*row['properly_paired_primary_QC_records']/len(records)
write('reports/342_unfiltered_read_support.tsv',support)
windows=read('reports/342_unfiltered_window_coverage.tsv')
observations=[]
for candidate in ['C035','C036']:
    ws=[x for x in windows if x['candidate']==candidate]
    low=[f"{x['start']}..{x['end']}" for x in ws if float(x['depth_to_genome_median_ratio'])<.5]
    high=[f"{x['start']}..{x['end']}" for x in ws if float(x['depth_to_genome_median_ratio'])>2]
    observations.append(f"{candidate}: {len(ws)} windows; <0.5× median: {low}; >2× median: {high}; no uncovered windows. Clip/discordance counts are alignment-start records, not independent fragments.")
j=json.loads((R/'working/342_C035_circular_junction/run1/results.json').read_text())['JUNCTION']
text=f'''# Sample342 — Stereocyclops incrassatus: final structural/read-based assessment

## Candidate inventory

Original C035/C036 are singleton 16,818-bp NOVOPlasty unfiltered seed A/C, k21 outputs. Hashes and paths are in `342_candidate_inventory.tsv` and remain unchanged. C035 is entirely ACGT; C036 contains one ambiguous IUPAC symbol. Historical filtered GO is 13,657 bp. The existing corrected NOVO largest-record FASTA is 13,138 bp and matches its original largest record exactly; the original has two records (13,138/2,998 bp), not concatenated. Its literal `*` was preserved.

## Assembly convergence and structural comparison

C035×C036: forward, offset 7,966 (0-based left rotation of C036), aligned 16,818 bp, identity 99.994054%, one mismatch, zero indels/unaligned bases. SAME_INTERNAL_ARCHITECTURE_WITH_MINOR_SEQUENCE_DIFFERENCES. One convergent architecture; no material competitive junctions were invented. Both BAMs represent the same biological library, not independent evidence counts.

## Relationship to historical filtered candidates

GO is fully contained after origin-aware alignment: forward offset 8,261; 13,657 bp at 100% identity, zero indels, C035 coordinates 8,262..16,818 +1..5,100. NOVO likewise: offset 8,780; 13,138 bp at 99.992388%, one literal-star mismatch, zero indels; C035 8,781..16,818 +1..5,100. Both TRUNCATED_COMPATIBLE_STRUCTURE, contained YES. Nominal missing lengths are 3,161/3,680 bp; these are absent spans in partial assemblies, not demonstrated novel insertions or control-region assignments. No alternate internal connections require competitive remapping.

## Read support

Existing exact-reference BAM/BAI passed quickcheck/index/header provenance checks and were reused. Symmetric primary/QC depth (`samtools depth -aa -G 3844 -q 0 -Q 0`, overlapping mates retained): C035 mean197.900107×, median196×, min64/max269; C036 mean198.090677×, median196×, min63/max269. Both breadth1/5/10/20=1.0 and zero uncovered bases. Historical C035 mean198.278511× uses different record inclusion and is retained separately, not substituted silently.

{chr(10).join(observations)}

Mapped-primary proper-pair percentages and all-library historical percentages have explicitly different denominators in the read-support report. Linear-end clipping/discordance is not by itself evidence against a circular connection. Coverage alone neither validates copy number nor proves circularity.

## Independent circularization evidence

Only after internal resolution/representative selection, original sample342 PE150 R0008 reads were mapped to separate ANALYSIS_ONLY last500+first500 and internal-control references with minimap2 2.26-r1175 `-ax sr -t 8`. No original/global BAM or assembly was overwritten. Tested END/START and combined anchors are UNIQUE (20/30/40/60 bp, both strands; bounded near search). Additional full-read indel-aware internal searches reject alternative explanations. Full500-bp flank alternate alignments require >200 edits; no qualifying short exact tandem repeat was found.

Spanning20/30={j['spanning20']}/{j['spanning30']}; junction-specific20/30={j['junction_specific_spanning20']}/{j['junction_specific_spanning30']}. Informative pairs188, FR186, empirical-insert-compatible183, discordant5, singletons2. Insert control p01–p99=136.57–513 bp, median302.5, 10,858 normal pairs. Central clipping0 QNAMEs versus337 near auxiliary outer ends. Auxiliary END/START means228.728/230.080×; center241.460×, minimum219×, complete ≥10× breadth. Internal6000/6001 control PASS (spans106/92). Pair categories can overlap and are not summed as exclusive groups.

CIRCULARIZATION_STATUS = SUPPORTED
CIRCULARIZATION_CONFIDENCE = HIGH

## Primary decision

SAMPLE342_PRIMARY = C035
PRIMARY_BP = 16818
EQUIVALENT_ALTERNATIVE = C036
PRIMARY_CONFIDENCE = HIGH
INTERNAL_ARCHITECTURE = RESOLVED

C035 is preferred for its ambiguity-free sequence, documented provenance and equivalent strong support, not ID, length or historical depth rank. Structural classification: STRONG COMPLETE-LENGTH CANDIDATE — ASSEMBLY CONVERGENCE CONFIRMED; INTERNAL ARCHITECTURE READ-SUPPORTED; CIRCULAR JUNCTION INDEPENDENTLY SUPPORTED.

## Residual uncertainties and next step

One PE150 biological library; bounded repeat screens cannot exclude every highly diverged repeat; minor IUPAC difference in C036; historical NOVO contains one invalid marker preserved. No exact biological copy-number claim. Gene content, PCG boundaries and functional control-region identity remain unassessed for the current unfiltered PRIMARY. Historical annotations do not substitute for that analysis. Sample341 documentary closure preserved all earlier results without new analysis.

SAMPLE342_STRUCTURAL_CURATION = COMPLETE
SAMPLE342_MITOFINDER_ALLOWED = YES
NEXT_REQUIRED_ANALYSIS = MitoFinder gene-content analysis of selected PRIMARY

STOP: no MitoFinder or additional species was initiated.
'''
(R/'reports/342_final_structural_assessment.md').write_text(text)
print('\n'.join(observations))
print('Original hashes verified; reports integrated.')
