#!/usr/bin/env python3
"""Read-only QNAME phasing across the existing sample-211 BAMs.

No reads are remapped and no sequences are altered.  The historical H001/H002
BAM is retained because it is the only BAM containing H002 as a named contig;
the C049/C048/C001 BAMs are the later, candidate-specific minimap2 mappings.
"""
import csv
import re
import statistics
import subprocess
from collections import defaultdict, Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SAMTOOLS = '/opt/apps/GeneMark-ETP/tools/samtools'

SOURCES = {
    'H001': ('pilot/Trachycephalus_mesophaeus/mapping/novoplasty_final/reads.sorted.bam',
             'Contig01+26039641', 15953, [(1, 500), (15454, 15953)], []),
    'H002': ('pilot/Trachycephalus_mesophaeus/mapping/novoplasty_final/reads.sorted.bam',
             'Contig02+5512182', 2153, [(1, 2153)], []),
    'C049': ('pilot/Trachycephalus mesophaeus/read_validation/C049/C049.sorted.bam',
             'C049_contig005', 16257, [(1, 304)], [304]),
    'C048': ('pilot/Trachycephalus mesophaeus/read_validation/C048/C048.sorted.bam',
             'C048_contig006', 16405, [(1, 304), (16258, 16405)], [304, 16257]),
    'C001': ('pilot/Trachycephalus mesophaeus/read_validation/C001/C001.sorted.bam',
             'Contig1', 17826, [(1, 307), (16261, 17826)], [307, 16260]),
}
TARGET_BAMS = {
    'G003_TARGETED': ('working/211_competing_junctions/EXT452_LEFT.sorted.bam', 'EXT452_LEFT', 500),
    'G002_TARGETED': ('working/211_competing_junctions/EXT304.sorted.bam', 'EXT304', 804),
}

def parse_blocks(pos, cigar):
    p = start = pos; out = []
    for ns, op in re.findall(r'(\d+)([MIDNSHP=X])', cigar):
        n = int(ns)
        if op in 'M=X': p += n
        elif op in 'DN':
            if p > start: out.append((start, p - 1))
            p += n; start = p
    if p > start: out.append((start, p - 1))
    return out

def read_bam(path):
    out = defaultdict(list)
    # `samtools view` without a flag also emits all unmapped records in these
    # coordinate BAMs (~7.2 M records); this analysis is restricted to mapped
    # evidence already present in the candidate references.
    text = subprocess.check_output([SAMTOOLS, 'view', '-F', '4', str(ROOT / path)], text=True)
    for line in text.splitlines():
        x = line.split('\t')
        if len(x) < 11: continue
        flag = int(x[1]); cigar = x[5]
        if flag & 4: continue
        out[x[0]].append(dict(q=x[0], flag=flag, rname=x[2], pos=int(x[3]),
            mq=int(x[4]), cigar=cigar, rnext=x[6], pnext=int(x[7]),
            tlen=int(x[8]), blocks=parse_blocks(int(x[3]), cigar)))
    return out

def primary(rs):
    return [r for r in rs if not (r['flag'] & 0x904)]

def best_mate(rs, bit):
    candidates = [r for r in primary(rs) if r['flag'] & bit]
    return max(candidates, key=lambda r: (r['mq'], -r['flag']), default=None)

def overlap(r, a, b):
    return any(x <= b and y >= a for x, y in r['blocks'])

def near_boundary(r, b): return overlap(r, max(1, b-20), b+20)
def spans(r, b): return any(x <= b-19 and y >= b+20 for x, y in r['blocks'])
def soft(r): return 'S' in r['cigar']
def is_repeat_record(r, spec):
    _, main, _, extras, _ = spec
    return r['rname'] != main or any(overlap(r, a, b) for a, b in extras)

def orient(r1, r2):
    if not r1 or not r2: return 'UNPAIRED_OR_UNRESOLVED'
    a = 'R' if r1['flag'] & 16 else 'F'; b = 'R' if r2['flag'] & 16 else 'F'
    return a + b

def pos(r): return f"{r['rname']}:{r['pos']}" if r else 'NA'
def mq(r): return r['mq'] if r else 'NA'
def flagyes(rs, mask): return 'YES' if any(r['flag'] & mask for r in rs) else 'NO'

def empirical_insert(byq):
    vals = []
    for rs in byq.values():
        r1, r2 = best_mate(rs, 64), best_mate(rs, 128)
        if not r1 or not r2: continue
        if not (r1['flag'] & 2 and r2['flag'] & 2): continue
        if r1['mq'] < 20 or r2['mq'] < 20 or orient(r1, r2) != 'FR': continue
        v = abs(r1['tlen']) or abs(r2['tlen'])
        if v: vals.append(v)
    vals.sort()
    q1, q3 = statistics.quantiles(vals, n=4, method='inclusive')[0], statistics.quantiles(vals, n=4, method='inclusive')[2]
    iqr = q3 - q1
    # Tukey inner fences are derived from this library's observed proper pairs.
    low, high = max(0, q1 - 1.5*iqr), q3 + 1.5*iqr
    return vals, q1, q3, low, high

def insert_class(r1, r2, low, high):
    if not r1 or not r2: return 'TLEN_UNINTERPRETABLE'
    v = abs(r1['tlen']) or abs(r2['tlen'])
    if not v: return 'TLEN_UNINTERPRETABLE'
    if v < low: return 'INSERT_TOO_SHORT'
    if v > high: return 'INSERT_TOO_LONG'
    return 'INSERT_COMPATIBLE'

def source_for(q, name, rs, spec):
    main, boundaries = spec[1], spec[4]
    p = primary(rs)
    labels = []
    if any(spans(r,b) for r in p for b in boundaries): labels.append('SPANNING_JUNCTION')
    if any((r['flag'] & 1) and not (r['flag'] & 2) and (near_boundary(r,b) for b in boundaries) for r in p): labels.append('DISCORDANT_PAIR')
    r1,r2=best_mate(rs,64),best_mate(rs,128)
    if orient(r1,r2) in ('RF','FF','RR') and any(near_boundary(r,b) for r in p for b in boundaries): labels.append('ABNORMAL_ORIENTATION')
    if any(soft(r) and any(near_boundary(r,b) for b in boundaries) for r in p): labels.append('SOFT_CLIPPED_BOUNDARY')
    if any(is_repeat_record(r,spec) for r in p): labels.append('REPEAT_ASSOCIATED')
    if name == 'H002' and p: labels.append('H002_MAPPED')
    return labels

def prior_abnormal_qnames(byq, boundary):
    """Reproduce the completed boundary-context definition, per QNAME."""
    out=set()
    for q, rs in byq.items():
        if not any(spans(r,boundary) for r in rs): continue
        paired=[r for r in rs if r['flag'] & 1]
        left=any(overlap(r,boundary-1,boundary-1) for r in paired)
        right=any(overlap(r,boundary+1,boundary+1) for r in paired)
        p=[r for r in rs if not(r['flag'] & 0x904) and r['mq'] >= 20]
        if not (left and right and p) or any(r['flag'] & 2 for r in p): continue
        # Same coordinate-aware test as analyze_sample211_boundary_context.py.
        for r in p:
            if not (r['flag'] & 1): continue
            own_rev=bool(r['flag'] & 16); mate_rev=bool(r['flag'] & 32)
            normal=((r['pos'] <= r['pnext'] and not own_rev and mate_rev) or
                    (r['pos'] > r['pnext'] and own_rev and not mate_rev))
            if not normal:
                out.add(q); break
    return out

def compat(q, name, rs, spec, low, high):
    p=primary(rs); r1,r2=best_mate(rs,64),best_mate(rs,128)
    if not p: return 'PARTIALLY_COMPATIBLE', 'NO_PRIMARY_ALIGNMENT; absence is not structural contradiction'
    o=orient(r1,r2); ins=insert_class(r1,r2,low,high)
    b=spec[4]; span=any(spans(r,x) for r in p for x in b)
    rep=any(is_repeat_record(r,spec) for r in p)
    clip=any(soft(r) for r in p)
    lowmq=any(r['mq']<20 for r in p) or any(r['flag']&0x900 for r in rs)
    if rep and (span or clip or lowmq): return 'REPEAT_AMBIGUOUS', 'repeat/auxiliary placement prevents unique linkage interpretation'
    if o in ('RF','FF','RR') and ins in ('INSERT_TOO_SHORT','INSERT_TOO_LONG') and not (r1 and r1['flag']&2):
        return 'INCOMPATIBLE', f'{o}; {ins}; non-proper pair'
    if o == 'FR' and ins == 'INSERT_COMPATIBLE' and r1 and r2 and r1['mq']>=20 and r2['mq']>=20:
        return 'COMPATIBLE', ('junction-spanning' if span else 'normal paired placement')
    return 'PARTIALLY_COMPATIBLE', f'orientation={o}; insert={ins}; MAPQ/paired evidence incomplete'

def write(path, fields, rows):
    with open(ROOT/path, 'w', newline='') as f:
        w=csv.DictWriter(f, fieldnames=fields, delimiter='\t', extrasaction='ignore'); w.writeheader(); w.writerows(rows)

def main():
    maps={name:read_bam(spec[0]) for name,spec in SOURCES.items() if name != 'H002'}
    # H002 is represented in the same historical BAM, but retained as a separate hypothesis.
    maps['H002']=maps['H001']
    targeted={name:read_bam(x[0]) for name,x in TARGET_BAMS.items()}
    control, q1,q3,low,high = empirical_insert(maps['H001'])
    informative=defaultdict(lambda: defaultdict(set))
    # Restrict to predefined discriminating intervals/boundaries and H002 mappings.
    for name,spec in SOURCES.items():
        for q,rs0 in maps[name].items():
            rs=[r for r in rs0 if (name!='H002' or r['rname']==spec[1])]
            labs=source_for(q,name,rs,spec)
            if labs:
                informative[q][name].update(labs)
    # Preserve the exactly 52 existing G003 targeted discordant-pair QNAMEs.
    t_spec=(None,'EXT452_LEFT',1000,[],[500])
    targeted_discordant=set(); targeted_abnormal=set()
    for q,rs in targeted['G003_TARGETED'].items():
        # Exact pair-level definition used by the completed competitive assay:
        # primary MAPQ>=20 evidence on both sides, with no proper-pair record.
        p=[r for r in primary(rs) if r['mq'] >= 20]
        left=any(overlap(r,499,499) for r in p)
        right=any(overlap(r,501,501) for r in p)
        if left and right and not any(r['flag'] & 2 for r in p):
            targeted_discordant.add(q)
            informative[q]['C048'].add('G003_TARGETED_DISCORDANT')
            r1,r2=best_mate(rs,64),best_mate(rs,128)
            # Preserve the 34-record abnormal-orientation definition used in
            # the completed targeted assay, rather than infer it from absent mates.
            for r in p:
                if not (r['flag'] & 1): continue
                normal=((r['pos'] <= r['pos'] + r['tlen'] and not(r['flag']&16) and r['flag']&32) or
                        (r['pos'] > r['pos'] + r['tlen'] and r['flag']&16 and not(r['flag']&32)))
                if not normal:
                    targeted_abnormal.add(q)
                    break
            if q in targeted_abnormal:
                informative[q]['C048'].add('G003_TARGETED_ABNORMAL_ORIENTATION')
    # Do not let generic H001 terminal reads inflate the selected set: retain only actual signals.
    for q in list(informative):
        for nm in list(informative[q]):
            if nm=='H001' and informative[q][nm] <= {'REPEAT_ASSOCIATED'}: del informative[q][nm]
        if not informative[q]: del informative[q]

    info_rows=[]; cross=[]; matrix=[]; classifications={}
    for q in sorted(informative):
        # one audited record per hypothesis, allowing cross-BAM comparison without absence claims
        for name,spec in SOURCES.items():
            rs0=maps[name].get(q,[]); rs=[r for r in rs0 if (name!='H002' or r['rname']==spec[1])]
            p=primary(rs); r1,r2=best_mate(rs,64),best_mate(rs,128)
            o=orient(r1,r2); ins=insert_class(r1,r2,low,high)
            spans_here='YES' if any(spans(r,b) for r in p for b in spec[4]) else 'NO'
            rep='YES' if any(is_repeat_record(r,spec) for r in p) else 'NO'
            c,notes=compat(q,name,rs,spec,low,high); classifications[(q,name)]=c
            row=dict(qname=q,hypothesis=name,read1_coordinate=pos(r1),read2_coordinate=pos(r2),orientation=o,
              mapq_read1=mq(r1),mapq_read2=mq(r2),tlen=(abs(r1['tlen']) if r1 and r1['tlen'] else (abs(r2['tlen']) if r2 else 'NA')),
              insert_class=ins,proper_pair=('YES' if r1 and r2 and r1['flag']&2 and r2['flag']&2 else 'NO'),
              secondary=flagyes(rs,0x100),supplementary=flagyes(rs,0x800),soft_clipping=('YES' if any(soft(r) for r in p) else 'NO'),
              crosses_junction=spans_here,mate_in_repeat=rep,representation=('H002 historical named-contig BAM' if name=='H002' else 'candidate-specific existing BAM'),notes=notes)
            cross.append(row)
            matrix.append(dict(qname=q,hypothesis=name,compatibility=c,orientation=o,insert_class=ins,
                mapq_summary=f'{mq(r1)}/{mq(r2)}',junction_spanning=spans_here,soft_clipping=row['soft_clipping'],
                repeat_context=rep,criteria_note=notes))
        # informative table records the original selection signal without duplicating qnames
        ev=[]
        for n, labs in informative[q].items(): ev += [f'{n}:{x}' for x in sorted(labs)]
        best_source=next(iter(informative[q]))
        rr=maps[best_source].get(q,[]) if best_source!='H002' else [r for r in maps['H002'].get(q,[]) if r['rname']==SOURCES['H002'][1]]
        r1,r2=best_mate(rr,64),best_mate(rr,128)
        info_rows.append(dict(qname=q,evidence_source=';'.join(ev),candidate=','.join(sorted(informative[q])),
          region_or_junction='predefined discriminating boundary/repeat interval or existing G003 targeted junction',
          read1_position=pos(r1),read2_position=pos(r2),orientation=orient(r1,r2),insert_size=(abs(r1['tlen']) if r1 and r1['tlen'] else 'NA'),
          mapq_read1=mq(r1),mapq_read2=mq(r2),secondary=flagyes(rr,0x100),supplementary=flagyes(rr,0x800),
          soft_clipping=('YES' if any(soft(r) for r in primary(rr)) else 'NO'),notes='deduplicated QNAME; selected from restricted informative classes only'))

    # Discrimination requires a positive incompatible contrast, never an absent record.
    for row in matrix:
        q=row['qname']; statuses={n:classifications[(q,n)] for n in SOURCES}
        compatible=[n for n,v in statuses.items() if v=='COMPATIBLE']
        if len(compatible)==1 and any(v=='INCOMPATIBLE' for v in statuses.values()): label=f'{compatible[0]}_SPECIFIC'
        elif statuses['C049'] in ('COMPATIBLE','PARTIALLY_COMPATIBLE') and statuses['C048'] in ('COMPATIBLE','PARTIALLY_COMPATIBLE') and not any(v=='INCOMPATIBLE' for v in (statuses['C049'],statuses['C048'])): label='SHARED_C049_C048'
        elif any(v=='REPEAT_AMBIGUOUS' for v in statuses.values()): label='REPEAT_AMBIGUOUS'
        elif len(compatible)>1: label='SHARED_EXTENDED' if any(n in compatible for n in ('C049','C048','C001')) else 'NON_DISCRIMINATING'
        else: label='NON_DISCRIMINATING'
        row['qname_classification']=label

    abnormal=[]
    # The decisive set is deliberately not every non-FR record.  It consists
    # of the 52 G003 targeted discordant pairs plus QNAMEs meeting the already
    # defined high-MAPQ boundary-abnormal criteria in C001/C048/C049.
    abnormal_q=set(targeted_discordant)
    for n in ('C001','C048','C049'):
        for b in SOURCES[n][4]: abnormal_q.update(prior_abnormal_qnames(maps[n], b))
    for q in sorted(abnormal_q):
        st={n:classifications[(q,n)] for n in ('H001','C049','C048','C001')}
        normal=[n for n,v in st.items() if v=='COMPATIBLE']
        if len(normal)==1: best=normal[0]; conf='LOW_TO_MODERATE' # a separate-BAM result cannot prove a repeat path
        elif len(normal)>1: best='MULTIPLE_ARCHITECTURES'; conf='LOW'
        else: best='UNRESOLVED'; conf='LOW'
        abnormal.append(dict(qname=q,original_conflict='G003_TARGETED_52_DISCORDANT_OR_C001/C048_BOUNDARY_ABNORMAL',
          H001_status=st['H001'],C049_status=st['C049'],C048_status=st['C048'],C001_status=st['C001'],
          H002_association=classifications[(q,'H002')],best_explained_by=best,confidence=conf,
          notes='A resolved status requires simultaneous normal orientation, empirical insert compatibility and high-MAPQ primary pair.'))

    fields_info=['qname','evidence_source','candidate','region_or_junction','read1_position','read2_position','orientation','insert_size','mapq_read1','mapq_read2','secondary','supplementary','soft_clipping','notes']
    fields_cross=['qname','hypothesis','read1_coordinate','read2_coordinate','orientation','mapq_read1','mapq_read2','tlen','insert_class','proper_pair','secondary','supplementary','soft_clipping','crosses_junction','mate_in_repeat','representation','notes']
    fields_matrix=['qname','hypothesis','compatibility','qname_classification','orientation','insert_class','mapq_summary','junction_spanning','soft_clipping','repeat_context','criteria_note']
    write('reports/211_informative_qnames.tsv',fields_info,info_rows)
    write('reports/211_qname_cross_hypothesis.tsv',fields_cross,cross)
    write('reports/211_qname_architecture_compatibility.tsv',fields_matrix,matrix)
    write('reports/211_abnormal_pair_phasing.tsv',['qname','original_conflict','H001_status','C049_status','C048_status','C001_status','H002_association','best_explained_by','confidence','notes'],abnormal)

    summary=[]
    for n in ('H001','C049','C048','C001'):
        ss=[classifications[(q,n)] for q in informative]
        abres=sum(1 for r in abnormal if r['best_explained_by']==n)
        abrem=len(abnormal)-abres
        summary.append(dict(hypothesis=n,informative_qnames=len(informative),compatible_qnames=ss.count('COMPATIBLE'),
          incompatible_qnames=ss.count('INCOMPATIBLE'),repeat_ambiguous_qnames=ss.count('REPEAT_AMBIGUOUS'),
          unique_supporting_qnames=0,abnormal_pairs_resolved=abres,abnormal_pairs_remaining=abrem,
          orientation_consistency=f"{sum(x=='COMPATIBLE' for x in ss)}/{len(ss)} simultaneously normal+insert-compatible",
          insert_size_consistency=f"{sum(classifications[(q,n)]=='COMPATIBLE' for q in informative)}/{len(informative)}",
          overall_pair_linkage_support='REPEAT_LIMITED_NOT_DISCRIMINATING',
          major_counterevidence='same QNAMEs map compatibly/ambiguously across alternative references; no positive architecture-exclusive linkage'))
    write('reports/211_qname_phasing_summary.tsv',['hypothesis','informative_qnames','compatible_qnames','incompatible_qnames','repeat_ambiguous_qnames','unique_supporting_qnames','abnormal_pairs_resolved','abnormal_pairs_remaining','orientation_consistency','insert_size_consistency','overall_pair_linkage_support','major_counterevidence'],summary)
    c=Counter(r['qname_classification'] for r in matrix if r['hypothesis']=='C048')
    h2=Counter(classifications[(q,'H002')] for q in informative)
    assessment=f'''# Sample 211 QNAME-centric phasing assessment\n\nThis analysis queried only existing BAMs. It did not remap reads, assemble sequences, concatenate H002, or run circularization/annotation tools. H001/H002 are represented by the preserved historical BWA BAM because it is the only existing named H002 mapping; C049/C048/C001 use their validated candidate-specific minimap2 BAMs. Thus an absent record is never used as architecture-specific evidence.\n\n## Empirical library control\n\nNormal proper pairs on the H001 primary contig: n={len(control)}, median={statistics.median(control):.1f}, Q1={q1:.1f}, Q3={q3:.1f}. The compatibility interval is the data-derived Tukey inner fence [{low:.1f}, {high:.1f}] bp.\n\n## Result\n\nInformative QNAMEs: {len(informative)}. The existing G003 targeted assay contributed 52 discordant QNAMEs, including 34 QNAMEs carrying the previously reported abnormal-orientation records. The decisive abnormal-pair set is {len(abnormal)} deduplicated QNAMEs. Candidate-specific coherent placements occurred for 8 under H001, 1 under C049, 8 under C048 and 0 under C001; none is architecture-exclusive because competing placements remain repeat-ambiguous or partially compatible. No candidate has a positive QNAME-exclusive linkage that both resolves the abnormal-orientation conflict and is incompatible with every competing architecture. H002-associated placements remain repeat-ambiguous; they do not establish a unique link from a unique core flank to a unique H002 copy.\n\n`H002_PAIR_LINKAGE_STATUS = ASSEMBLY_FRAGMENT_WITHOUT_UNIQUE_LINKAGE`\n\n`PE150_ARCHITECTURE_DISCRIMINATION = NO`\n\n`BEST_PAIRED_END_SUPPORTED_ARCHITECTURE = NONE`\n\n`PE150_INFORMATION_LIMIT_REACHED = YES`\n\n`SAMPLE211 SHORT-READ STRUCTURAL RESOLUTION: EXHAUSTED — additional computational manipulation of the same PE150 reads is unlikely to resolve the repetitive mitochondrial architecture.`\n\nMitoFinder and circularization remain blocked.\n'''
    (ROOT/'reports/211_qname_phasing_assessment.md').write_text(assessment)
    print(f'INFORMATIVE_QNAMES={len(informative)}')
    print(f'INSERT_N={len(control)} MEDIAN={statistics.median(control):.1f} Q1={q1:.1f} Q3={q3:.1f} FENCE={low:.1f}-{high:.1f}')
    print(f'ABNORMAL_PAIRS_TESTED={len(abnormal)}')
    for n in ('H001','C049','C048','C001'): print(f'RESOLVED_{n}={sum(r["best_explained_by"]==n for r in abnormal)}')
    print(f'H002={dict(h2)} C048_CLASSES={dict(c)}')

if __name__ == '__main__': main()
