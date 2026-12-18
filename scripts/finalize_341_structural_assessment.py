#!/usr/bin/env python3
"""Integrate completed 341 analyses, validate invariants and write final report."""
import csv,json,hashlib
from pathlib import Path
from Bio import SeqIO
ROOT=Path(__file__).resolve().parents[1];WORK=ROOT/'working/341_structural_curation'
def read(p):return list(csv.DictReader(open(ROOT/p),delimiter='\t'))
def write(p,rows):
 with open(ROOT/p,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
inventory=read('reports/341_candidate_inventory.tsv');pairs=read('reports/341_rotation_aware_comparison.tsv');reads=read('reports/341_candidate_read_support.tsv');windows=read('reports/341_candidate_window_coverage.tsv')
decision=json.loads((WORK/'decision.json').read_text());circle=json.loads((ROOT/'working/341_C033_circular_junction/run1/results.json').read_text())
assert len(inventory)==3 and len(pairs)==3 and len(windows)==504
seqs={r['candidate']:str(SeqIO.read(r['absolute_path'],'fasta').seq).upper() for r in inventory}
assert all(hashlib.sha256(Path(r['absolute_path']).read_bytes()).hexdigest()==r['SHA256'] for r in inventory)
assert circle['JUNCTION']['primary']=='C033' and circle['JUNCTION']['circularization_status']=='SUPPORTED'
alphabet={'A':'A','C':'C','G':'G','T':'T','R':'AG','Y':'CT','S':'GC','W':'AT','K':'GT','M':'AC','B':'CGT','D':'AGT','H':'ACT','V':'ACG','N':'ACGT'}
variants=[]
for p in pairs:
 a,b=p['candidate_A'],p['candidate_B'];off=int(p['best_circular_offset']);z=seqs[b][off:]+seqs[b][:off]
 for i,(x,y) in enumerate(zip(seqs[a],z)):
  if x!=y:variants.append(dict(candidate_A=a,candidate_B=b,A_coordinate=i+1,B_original_coordinate=(off+i)%16797+1,A_character=x,B_character=y,IUPAC_compatible='YES' if set(alphabet[x])&set(alphabet[y]) else 'NO',interpretation='Sequence ambiguity/minor variant, not a structural discriminator'))
write('working/341_structural_curation/normalized_minor_variants.tsv',variants)
old={r['candidate_id']:r for r in read('reports/co784_read_validation_summary.tsv')}
for r in reads:
 r['historical_mean_depth']=old[r['candidate']]['mean_depth']
 r['historical_method_note']='Existing historical summary; differs slightly from current primary/QC depth filter; retained, not used to rank architecture'
write('reports/341_candidate_read_support.tsv',reads)
low=[w for w in windows if w['depth_flag']=='LOW'];high=[w for w in windows if w['depth_flag']=='HIGH']
selected=next(r for r in reads if r['candidate']=='C033');j=circle['JUNCTION'];control=circle['INTERNAL_CONTROL']
table='| Pair | Identity | Offset | Aligned bp | Indels | Relation |\n|---|---:|---:|---:|---:|---|\n'+'\n'.join(f"| {p['candidate_A']} × {p['candidate_B']} | {float(p['identity']):.6f}% | {p['best_circular_offset']} | {p['aligned_bp']} | {p['indel_bp']} | {p['relation']} |" for p in pairs)
md=f'''# Sample 341 — Dasypops schirchi structural/read-based assessment

## Candidate inventory
C032 (seed A/k21), C033 (seed B/k21), C034 (seed A/k51), each one original contig of 16,797 bp. Absolute paths, filenames, SHA256 and BAM/BAI provenance are in `341_candidate_inventory.tsv`. Each filename has a NOVOPlasty circularization claim; filename claims are not molecular evidence. All original FASTA/BAM files remain unchanged. C032 contains 2 ambiguous IUPAC symbols, C034 contains 3; C033 is entirely A/C/G/T with zero N. No symbol was sanitized or imputed.

## Rotation-aware comparison and convergence
{table}

Offsets are zero-based left rotations of oriented candidate B to candidate A. All three best orientations are forward, with full 16,797-bp aligned coverage, zero indels and zero unaligned bp. Direct bytes, forward sequences and reverse complements were not exactly identical. Normalized differences are 1–3 characters; all occur at IUPAC-ambiguous positions (detailed `normalized_minor_variants.tsv`). These are not material structural conflicts. `ASSEMBLY_CONVERGENCE = CONFIRMED`; `INDEPENDENT_STRUCTURAL_HYPOTHESES = 1`; `INTERNAL_ARCHITECTURE = RESOLVED` among the three examined representatives. No artificial discriminatory region or competitive QNAME analysis was created. Convergence is across assembler parameterizations, not independent molecular libraries.

## Existing-BAM read support
All three existing BAM/BAI files passed samtools quickcheck/idxstats; reference names, length and original-reference path were checked in headers and preserved mapping logs. No candidate was remapped. Mapped primary reads were queried through existing indexes. Current depth uses identical `samtools depth -aa -G 3844 -q 0 -Q 0`, excluding unmapped/secondary/supplementary/QC-fail/duplicate records and retaining mate overlap. Historical depth values around 355.5× are retained separately because filter definitions differ slightly; global depth is not a candidate-selection criterion.
C033 current mean {selected['mean_depth']}×, median {selected['median_depth']}×, min {selected['min_depth']}×, max {selected['max_depth']}×; breadth1/5/10/20 all 1.0; zero uncovered bp 0. Existing historical mapped/proper-read counts {selected['mapped_reads_existing']}/{selected['properly_paired_existing']}. The three BAMs represent the same original biological library and are not summed as independent evidence.

## Window anomalies
100-bp windows, 168 per candidate, are in `341_candidate_window_coverage.tsv`, with depth, breadth, clipping-containing primary alignment records and discordant primary alignment records indexed by alignment-start window. Those anomaly counters are not clipping-breakpoint locations or exact counts of physical conflicting pairs. One window per representation is below half its genome median: {[(w['candidate'],w['start'],w['end'],w['mean_depth']) for w in low]}. After rotation these identify the same local depression, not an alternative structural junction. No window exceeds twice the median; no zero-coverage window or sequence base. Descriptive half/twice-median flags are anomaly-screening labels, not biological copy-number thresholds. End-associated clipping/discordance is evident in the original linear representations and is interpreted using the independent closure test, rather than as proof of a bad internal assembly.

## Representative selection
`SAMPLE341_PRIMARY = C033`; `PRIMARY_BP = 16797`; `PRIMARY_CONFIDENCE = HIGH`. C033 is selected for absence of ambiguous bases and clear seed B/k21 provenance, not for higher length or historical depth. Equivalent alternatives C032 and C034 are preserved in their original orientation/rotation, with their ambiguity symbols. No claim of gene completeness is made before annotation.

## Independent END→START validation
Only after resolving internal equivalence, original PE150 mates were mapped to a derived 1,000-bp last500+first500 reference, breakpoint 500/501, and separately to an equivalent internal control. Original reads: `/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0007_good_1.fq` and mate `_2.fq`. Mapper minimap2 2.26-r1175 `-ax sr -t 8`; mapped-only sorted BAM/BAI, full mapping stderr, runtime, commands and reference provenance are preserved under `working/341_C033_circular_junction/run1/`. These are authorized auxiliary-reference mappings, not global candidate remapping.
END/START tested anchors UNIQUE; junction context UNIQUE. Exact/bounded Hamming alternatives checked on both strands at 20/30/40/60 bp per side before interpretation. Full spanning-read indel-aware comparisons additionally exclude equally plausible internal original-C033 explanations. Full-flank sequence-only repeat audit found no exact tandem tract under motif 1–30 bp, ≥3 copies and ≥12 bp criterion. Best other gapped 500-bp matches require 229–247 edits; END500 vs START500 requires 271 edits. These bounds are not a proof that no divergent repeat exists.
spanning20/30={j['spanning20']}/{j['spanning30']} unique QNAMEs; junction-specific20/30={j['junction_specific_spanning20']}/{j['junction_specific_spanning30']}. Specific set requires MAPQ≥20, NM/read length≤0.03, clipping≤5 and full-read alternative edit-distance margin ≥3 plus screened unique junction anchors. Supporting pairs {j['supporting_pairs']}, FR pairs {j['proper_orientation_pairs']}, high-MAPQ empirical-insert-compatible FR pairs {j['insert_compatible_pairs']}, discordant pairs {j['discordant_pairs']}, singletons {j['singletons']}. Raw pair counts are not automatically specific; reads/pairs are deduplicated by QNAME and not counted as independent libraries. Empirical normal proper FR insert range 128–532 bp (p01–p99; 19,355 QNAMEs), median 285 bp. Four QNAMEs clip within ±50 bp of the junction, versus {j['outer_reference_clipped_qnames']} near outer auxiliary ends.
Auxiliary END/START mean {j['END_mean_depth']}/{j['START_mean_depth']}×; central 451–550 mean {j['junction_mean_depth']}×, min {j['junction_min_depth']}×, complete breadth≥10×. Positive internal control C033 6,000/6,001 passes with spanning20/30 {control['spanning20']}/{control['spanning30']}, {control['insert_compatible_pairs']} compatible pairs. It validates sensitivity, not specificity of circularization by itself.
`CIRCULARIZATION_STATUS = SUPPORTED`; `CIRCULARIZATION_CONFIDENCE = HIGH`, based on multiple specific spanning fragments, coherent pairs and passed sensitivity control, not NOVOPlasty filenames or mere rotations. Coverage alone is not closure evidence.

## Final decision and residual uncertainties
`SAMPLE341_STRUCTURAL_CURATION = COMPLETE`; `SAMPLE341_MITOFINDER_ALLOWED = YES`.
Structural/read-only classification: STRONG COMPLETE-LENGTH CANDIDATE — INTERNAL ARCHITECTURE RESOLVED; CIRCULAR JUNCTION SUPPORTED.
Gene complement, full CDS boundaries and gene order have not been assessed; MitoFinder was not executed. Minor IUPAC variants in equivalent alternative sequences and bounded repeat-screen limitations remain documented. One shared biological short-read library underlies all mappings. These conclusions concern the three representatives requested, not an exhaustive review of every historical short fragment.
`NEXT_REQUIRED_ANALYSIS = MitoFinder gene-content analysis of selected PRIMARY` (C033).
Stop here; no next species.
'''
(ROOT/'reports/341_final_structural_assessment.md').write_text(md)
cm=ROOT/'reports/341_circularization_assessment.md'
text=cm.read_text()+'\n\nFull-flank tandem/alternative sequence audit is in `flank_repeat_audit.tsv`. No qualifying exact tandem repeat was detected in either 500-bp flank; best alternate full-flank alignments require 229–247 edits. These are bounded screens, not proof of absence of divergent repeats. Primary C033 is justified by absence of ambiguous IUPAC characters, unlike C032/C034. No gene annotation was performed.\n'
cm.write_text(text)
print(json.dumps(dict(decision=decision,circularization=j,internal_control=control),indent=2))
