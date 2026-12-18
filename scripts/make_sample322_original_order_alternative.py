#!/usr/bin/env python3
"""Create a non-authoritative C028 GenBank copy in original sequence order.

This is a coordinate-only transformation of the current annotated record.  It
does not alter the selected current record, FASTA, package, or topology claim.
Every feature is rebuilt by exact sequence extraction validation.
"""
from pathlib import Path
import csv, hashlib, itertools, copy
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, CompoundLocation

ROOT = Path(__file__).resolve().parents[1]
SRC_GB = ROOT / 'artemis_ready/all_species/322_Thoropa_miliaris.gb'
SRC_FA = ROOT / 'pilot/Thoropa miliaris/novoplasty_unfiltered_optimization/seed_A/k33Contigs_1_CO784_322_unfiltered_Seed_A_k33.fasta'
OUT = ROOT / 'artemis_ready/sample322_original_order'
OUT.mkdir(parents=True, exist_ok=True)
OUT_FA = OUT / 'Thoropa_miliaris_sample322_original_order_for_Artemis.fasta'
OUT_GB = OUT / 'Thoropa_miliaris_sample322_original_order_for_Artemis.gb'
REPORT = ROOT / 'reports/322_original_order_alternative_validation.tsv'

def hseq(s):
    return hashlib.sha256(str(s).upper().replace('\n','').encode()).hexdigest()

def map_old(c, n, offset=290):
    # current[1] = old[291]; coordinates are 1-based here
    return ((c - 1 + offset) % n) + 1

def candidate_location(loc, n, offset, old_seq, new_seq):
    # Build contiguous genomic runs from the biological traversal of each
    # current part, then try stored part orders until extraction is exact.
    chunks=[]
    for part in loc.parts:
        strand = loc.strand if loc.strand is not None else part.strand
        if strand == -1:
            cur = list(range(int(part.end), int(part.start), -1))
        else:
            cur = list(range(int(part.start)+1, int(part.end)+1))
        mapped=[map_old(x,n,offset) for x in cur]
        runs=[]; run=[]
        for x in mapped:
            if run and abs(x-run[-1]) != 1:
                runs.append(run); run=[]
            run.append(x)
        if run: runs.append(run)
        chunks.extend(FeatureLocation(min(r)-1,max(r),strand=loc.strand) for r in runs)
    if not chunks:
        return loc
    # If the mapped bases form one contiguous interval in the original order,
    # prefer that simple location (this restores the original C028 tRNA-Pro
    # 224..292 feature rather than retaining a rotation-induced join).
    lo=min(int(x.start) for x in chunks); hi=max(int(x.end) for x in chunks)
    if sum(int(x.end)-int(x.start) for x in chunks)==hi-lo:
        whole=FeatureLocation(lo,hi,strand=loc.strand)
        if str(whole.extract(Seq(new_seq))) == old_seq:
            return whole
    for perm in itertools.permutations(chunks):
        cand = perm[0] if len(perm)==1 else CompoundLocation(list(perm), operator='join')
        if str(cand.extract(Seq(new_seq))) == old_seq:
            return cand
    raise AssertionError('feature extraction could not be preserved: %s' % loc)

def translate_feature(f, seq):
    if f.type != 'CDS': return ''
    s = f.extract(Seq(seq))
    q = f.qualifiers
    start = int(q.get('codon_start',['1'])[0]) - 1
    table = int(q.get('transl_table',['2'])[0])
    return str(s[start:].translate(table=table, cds=False))

def main():
    cur = SeqIO.read(SRC_GB, 'genbank')
    old = SeqIO.read(SRC_FA, 'fasta')
    cur_seq, old_seq = str(cur.seq).upper(), str(old.seq).upper()
    n=len(old_seq)
    assert len(cur_seq)==n==16990
    # Current is old rotated left from old[291], exactly as documented.
    assert cur_seq == old_seq[290:] + old_seq[:290]
    before=[]
    for f in cur.features:
        if f.type == 'source': continue
        before.append((f, str(f.extract(Seq(cur_seq))), translate_feature(f,cur_seq)))
    out=cur[:]
    out.seq=Seq(old_seq)
    new_features=[]
    for f, ex, tr in before:
        nf=copy.deepcopy(f)
        nf.location=candidate_location(f.location,n,290,ex,old_seq)
        assert str(nf.extract(Seq(old_seq)))==ex
        assert translate_feature(nf,old_seq)==tr
        new_features.append(nf)
    # Preserve source metadata but make its location the original full span.
    src=[copy.deepcopy(f) for f in cur.features if f.type=='source']
    if src: src[0].location=FeatureLocation(0,n,strand=1)
    out.features=src+sorted(new_features,key=lambda f:(min(int(p.start) for p in f.location.parts), max(int(p.end) for p in f.location.parts)))
    out.id='C028_original_order_for_Artemis'
    out.name='C028_original_order_for_Artemis'
    out.description='Alternative original-order copy; topology unresolved; not a replacement for current representation.'
    SeqIO.write(old,OUT_FA,'fasta')
    SeqIO.write(out,OUT_GB,'genbank')
    rows=[]
    for f, ex, tr in before:
        nf=next(x for x in new_features if x.type==f.type and x.qualifiers==f.qualifiers and str(x.extract(Seq(old_seq)))==ex)
        crosses = any(int(p.start)==0 or int(p.end)==n for p in nf.location.parts) or len(nf.location.parts)>1
        rows.append({'feature_type':f.type,'gene':';'.join(f.qualifiers.get('gene',[])),'old_current_location':str(f.location),'new_original_location':str(nf.location),'strand':str(f.location.strand),'sequence_preserved':'YES','translation_preserved':'YES' if f.type!='CDS' or translate_feature(nf,old_seq)==tr else 'NO','origin_spanning_or_join':'YES' if crosses else 'NO','pending_note':'original-order tRNA-Pro continuous at 224..292; terminal closure remains untested' if 'Pro' in ';'.join(f.qualifiers.get('gene',[])) else ''})
    with REPORT.open('w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0]),delimiter='\t'); w.writeheader(); w.writerows(rows)
    (OUT/'README_original_order.md').write_text(f'''# Sample 322 — alternative original-order copy\n\nThis directory is non-authoritative and does not replace the current Artemis/package files.\n\n- Source current GenBank: `{SRC_GB.relative_to(ROOT)}`\n- Original sequence source: `{SRC_FA.relative_to(ROOT)}`\n- Current SHA256 (sequence): `{hseq(cur_seq)}`\n- Original-order SHA256 (sequence): `{hseq(old_seq)}`\n- Length: `{n}` bp; exact relation: `current = old[291..16990] + old[1..290]`.\n- Current coordinate `current[16700]|current[16701]` corresponds to the unsupported original terminal adjacency `old[16990]|old[1]`.\n- No terminal join is asserted; topology remains unresolved. In original order tRNA-Pro is restored as the continuous reverse-strand feature `complement(224..292)`; the unsupported terminal sequence adjacency remains explicit for manual review.\n- All non-source feature sequences and CDS translations were validated as identical; details are in `{REPORT.relative_to(ROOT)}`.\n''')
    print('created',OUT_GB,OUT_FA,REPORT)
    print('features',len(new_features),'sequence',hseq(old_seq))

if __name__=='__main__': main()
