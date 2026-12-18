#!/usr/bin/env python3
"""Classify existing-BAM discordance/clipping and sequence-repeat context for sample 211."""
import csv, re, statistics, subprocess
from collections import Counter, defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
SAMTOOLS='/opt/apps/GeneMark-ETP/tools/samtools'

def records(path):
    out=[]; name=None; seq=[]
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            if name: out.append((name,''.join(seq)))
            name=line[1:].split()[0]; seq=[]
        else: seq.append(line.strip().upper())
    if name: out.append((name,''.join(seq)))
    return out

def rc(s): return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
def blocks(pos,cigar):
    p=start=pos; ans=[]
    for ns,op in re.findall(r'(\d+)([MIDNSHP=X])',cigar):
        n=int(ns)
        if op in 'M=X': p+=n
        elif op in 'DN':
            if p>start: ans.append((start,p-1))
            p+=n; start=p
    if p>start: ans.append((start,p-1))
    return ans
def overlaps(blocks_, a,b): return any(x<=b and y>=a for x,y in blocks_)
def anchor_spans(r,b): return any(x<=b-19 and y>=b+20 for x,y in r['blocks'])
def sam(bam,contig):
    result=[]
    for line in subprocess.check_output([SAMTOOLS,'view',bam,contig],text=True).splitlines():
        x=line.split('\t')
        if len(x)<11: continue
        result.append(dict(q=x[0],flag=int(x[1]),rname=x[2],pos=int(x[3]),mq=int(x[4]),cigar=x[5],rnext=x[6],pnext=int(x[7]),tlen=int(x[8]),seq=x[9],blocks=blocks(int(x[3]),x[5])))
    return result
def clipped_seq(r):
    m1=re.match(r'^(\d+)S',r['cigar']); m2=re.search(r'(\d+)S$',r['cigar'])
    ans=[]
    if m1: ans.append(('LEFT',r['seq'][:int(m1.group(1))]))
    if m2: ans.append(('RIGHT',r['seq'][-int(m2.group(1)):]))
    return ans
def category(r,b,group_rows):
    if r['mq']<20: return 'LOW_MAPQ_AMBIGUOUS'
    if r['flag'] & 0x900: return 'SECONDARY_OR_SUPPLEMENTARY_DRIVEN'
    if r['rnext'] not in ('=',r['rname']): return 'MATE_MAPS_TO_AUXILIARY_CONTIG'
    # SAM flags: a normal inward FR pair has the left read forward and right read reverse.
    own_rev=bool(r['flag']&16); mate_rev=bool(r['flag']&32)
    normal=(r['pos']<=r['pnext'] and not own_rev and mate_rev) or (r['pos']>r['pnext'] and own_rev and not mate_rev)
    if not normal: return 'ABNORMAL_ORIENTATION'
    if abs(r['tlen'])>600: return 'EXTREME_INSERT_SIZE'
    if abs(r['pnext']-b)<=500: return 'MATE_MAPS_INSIDE_EXPECTED_REGION'
    return 'MATE_MAPS_DISTANT_SAME_CONTIG'
def match_targets(segment,targets):
    if len(segment)<20: return 'SHORT_CLIP'
    hits=[]
    for label,seq in targets:
        if segment in seq or rc(segment) in seq: hits.append(label)
    return ';'.join(hits) if hits else 'NO_EXACT_MATCH_IN_TESTED_CONTEXT'
def win_context(label,seq,intervals,targets):
    extra=''.join(seq[a-1:b] for a,b in intervals)
    ks=[]
    for a,b in intervals:
        ks += [seq[a-1:min(b,a+149)],seq[max(a-1,b-150):b]]
    count_all=[]
    for piece in ks:
        if len(piece)<31: continue
        k=piece[:31]
        copies=sum(s.count(k)+s.count(rc(k)) for _,s in targets)
        count_all.append(copies)
    own_copies=sum(seq.count(extra[:31])+seq.count(rc(extra[:31])) for _ in [0]) if len(extra)>=31 else 0
    h2=next((s for n,s in targets if n=='H002'), '')
    h3=next((s for n,s in targets if n=='H003'), '')
    # Report long exact substrings by a simple descending search, enough for named fragments.
    def longest_other(other):
        if not other:return 0
        for n in range(min(len(extra),len(other)),30,-1):
            for i in range(0,len(extra)-n+1, max(1,n//8)):
                p=extra[i:i+n]
                if p in other or rc(p) in other:return n
        return 0
    return dict(region_label=label,intervals=';'.join(f'{a}-{b}' for a,b in intervals),bp=len(extra),
      boundary_31mer_total_copy_range=(f'{min(count_all)}-{max(count_all)}' if count_all else 'NA'),
      exact_h002_longest_bp=longest_other(h2),exact_h003_longest_bp=longest_other(h3),
      self_31mer_copy_count=own_copies)

def write(path,fields,rows):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(rows)

def main():
    paths={
      'H001':'pilot/Trachycephalus_mesophaeus/novoplastyContigs_1_Tmesophaeus_CO065_R0001.fasta',
      'C001':'pilot/Trachycephalus mesophaeus/novoplasty_unfiltered_optimization/seed_B/k51Circularized_assembly_1_CO784_211_unfiltered_Seed_B_k51.fasta',
      'C049':'pilot/Trachycephalus_mesophaeus/novoplasty_unfiltered_validation/seed_A/k33Contigs_1_CO065_211_unfiltered_seed_A_k33.fasta',
      'C048':'pilot/Trachycephalus_mesophaeus/novoplasty_unfiltered_validation/seed_A/k21Contigs_1_CO065_211_unfiltered_seed_A_k21.fasta'}
    allr={k:records(ROOT/v) for k,v in paths.items()}
    h001=dict(allr['H001'])['Contig01+26039641']; h002=dict(allr['H001'])['Contig02+5512182']; h003=dict(allr['H001'])['Contig03+34058282']
    c001=dict(allr['C001'])['Contig1']; c049=dict(allr['C049'])['Contig04+34929872']; c048=dict(allr['C048'])['Contig05+34929872']
    targets=[('H001',h001),('H002',h002),('H003',h003),('C001',c001),('C049_primary',c049),('C048_primary',c048)]
    contexts=[
      win_context('EXT304_C049',c049,[(1,304)],targets),
      win_context('EXT452_C048',c048,[(1,304),(16258,16405)],targets),
      win_context('C001_5P',c001,[(1,307)],targets),
      win_context('C001_3P',c001,[(16261,17826)],targets)]
    write(ROOT/'reports/211_repeat_context.tsv',list(contexts[0]),contexts)
    tests=[
      ('C001','LEFT','Contig1',307,'pilot/Trachycephalus mesophaeus/read_validation/C001/C001.sorted.bam'),
      ('C001','RIGHT','Contig1',16260,'pilot/Trachycephalus mesophaeus/read_validation/C001/C001.sorted.bam'),
      ('C049','LEFT','C049_contig005',304,'pilot/Trachycephalus mesophaeus/read_validation/C049/C049.sorted.bam'),
      ('C048','LEFT','C048_contig006',304,'pilot/Trachycephalus mesophaeus/read_validation/C048/C048.sorted.bam'),
      ('C048','RIGHT','C048_contig006',16257,'pilot/Trachycephalus mesophaeus/read_validation/C048/C048.sorted.bam')]
    drows=[]; clips=[]
    for cand,side,contig,b,bam in tests:
        rs=sam(str(ROOT/bam),contig); byq=defaultdict(list)
        for r in rs: byq[r['q']].append(r)
        # High-MAPQ non-proper pairs with one alignment spanning the transition are diagnostic.
        selected={}
        for q,rr in byq.items():
            if not any(anchor_spans(r,b) for r in rr): continue
            # Same criterion as the prior boundary assay: a pair has evidence on both
            # sides of the transition but lacks the proper-pair flag.
            paired=[r for r in rr if r['flag']&1]
            left=any(overlaps(r['blocks'],b-1,b-1) for r in paired)
            right=any(overlaps(r['blocks'],b+1,b+1) for r in paired)
            primary=[r for r in rr if not(r['flag']&0x904) and r['mq']>=20]
            if left and right and primary and not any(r['flag']&2 for r in primary):
                selected[q]=max(primary,key=lambda r:r['mq'])
        cats=defaultdict(list)
        for q,r in selected.items(): cats[category(r,b,byq[q])].append(r)
        all_categories=['MATE_MAPS_INSIDE_EXPECTED_REGION','MATE_MAPS_TO_REPEAT_COPY','MATE_MAPS_TO_AUXILIARY_CONTIG','MATE_MAPS_DISTANT_SAME_CONTIG','ABNORMAL_ORIENTATION','EXTREME_INSERT_SIZE','SECONDARY_OR_SUPPLEMENTARY_DRIVEN','LOW_MAPQ_AMBIGUOUS','OTHER']
        for cat in all_categories:
            cr=cats[cat]
            drows.append(dict(candidate_id=cand,boundary=side,boundary_coordinate=b,category=cat,count=len(cr),
              mate_position_range=(f'{min(r["pnext"] for r in cr)}-{max(r["pnext"] for r in cr)}' if cr else 'NA'),
              median_abs_insert=(statistics.median(abs(r['tlen']) for r in cr) if cr else 'NA'),
              notes='distinct QNAMEs; MAPQ>=20 primary non-proper pairs with evidence on both boundary sides'))
        clip_groups=defaultdict(list)
        for r in rs:
            for clip_side,seq in clipped_seq(r):
                near=any(abs(x-b)<=20 for ab in r['blocks'] for x in ab)
                if near:
                    clip_groups[match_targets(seq,targets)].append(r)
        for context, cr in sorted(clip_groups.items()):
            primary=[r for r in cr if not(r['flag']&0x900)]
            pos=Counter(r['pos'] for r in cr)
            clips.append(dict(candidate_id=cand,boundary=side,boundary_coordinate=b,context_match=context,
              clipped_alignments=len(cr),distinct_qnames=len({r['q'] for r in cr}),high_mapq_20=sum(r['mq']>=20 for r in cr),low_mapq_lt20=sum(r['mq']<20 for r in cr),
              primary_alignments=len(primary),clip_position_range=f'{min(r["pos"] for r in cr)}-{max(r["pos"] for r in cr)}',
              most_common_read_start=pos.most_common(1)[0][0],max_clip_bp=max(len(s) for r in cr for _,s in clipped_seq(r))))
    write(ROOT/'reports/211_discordant_pair_analysis.tsv',['candidate_id','boundary','boundary_coordinate','category','count','mate_position_range','median_abs_insert','notes'],drows)
    write(ROOT/'reports/211_soft_clipping_analysis.tsv',['candidate_id','boundary','boundary_coordinate','context_match','clipped_alignments','distinct_qnames','high_mapq_20','low_mapq_lt20','primary_alignments','clip_position_range','most_common_read_start','max_clip_bp'],clips)
if __name__=='__main__':main()
