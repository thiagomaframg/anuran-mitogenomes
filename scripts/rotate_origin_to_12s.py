#!/usr/bin/env python3
"""Rotate only independently end/start-supported records to 12S.

This script creates backups before writing, preserves the circular sequence and
feature sequences, and never rotates unresolved/fragmented records.
"""
from pathlib import Path
import shutil, hashlib, csv, tarfile, gzip, itertools
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, CompoundLocation

ROOT=Path(__file__).resolve().parents[1]
BACK=ROOT/'reports'/'origin_12S_backup_20261006'
BACK.mkdir(parents=True,exist_ok=True)

ROTATE={
79: {'cut':72,'paths':[
 'final_curated/submission/Sphaenorhynchus_palustris_sample79_mitogenome_final.fasta',
 'final_curated/submission/Sphaenorhynchus_palustris_sample79_mitogenome_final.gb',
 'standardized_origin/sample79_C003_standardized.fasta',
 'final_curated/sample79_C003_standardized_corrected_precuration.gb',
 'artemis_ready/all_species/079_Sphaenorhynchus_palustris.fasta',
 'artemis_ready/all_species/079_Sphaenorhynchus_palustris.gb']},
341: {'cut':71,'paths':[
 'final_curated/submission/Dasypops_schirchi_sample341_mitogenome_final.fasta',
 'final_curated/submission/Dasypops_schirchi_sample341_mitogenome_final.gb',
 'standardized_origin/sample341_C033_standardized.fasta',
 'final_curated/sample341_C033_standardized_corrected_precuration.gb',
 'artemis_ready/all_species/341_Dasypops_schirchi.fasta',
 'artemis_ready/all_species/341_Dasypops_schirchi.gb']},
342: {'cut':74,'paths':[
 'final_curated/submission/Stereocyclops_incrassatus_sample342_mitogenome_final.fasta',
 'final_curated/submission/Stereocyclops_incrassatus_sample342_mitogenome_final.gb',
 'standardized_origin/sample342_C035_standardized.fasta',
 'final_curated/sample342_C035_standardized_corrected_precuration.gb',
 'artemis_ready/all_species/342_Stereocyclops_incrassatus.fasta',
 'artemis_ready/all_species/342_Stereocyclops_incrassatus.gb']},
355: {'cut':72,'paths':[
 'final_curated/submission/Stereocyclops_histrio_sample355_mitogenome_final.fasta',
 'final_curated/submission/Stereocyclops_histrio_sample355_mitogenome_final.gb',
 'standardized_origin/sample355_C041_standardized.fasta',
 'final_curated/sample355_C041_standardized_corrected_precuration.gb',
 'artemis_ready/all_species/355_Stereocyclops_histrio.fasta',
 'artemis_ready/all_species/355_Stereocyclops_histrio.gb']},
}

def sha_seq(seq): return hashlib.sha256(str(seq).upper().replace('\n','').encode()).hexdigest()
def backup(p):
    dest=BACK/p
    dest.parent.mkdir(parents=True,exist_ok=True)
    shutil.copy2(ROOT/p,dest)
def map_pos(p,cut,L): return ((p-cut)%L)+1

def transformed_location(loc,cut,L,old_seq,new_seq):
    """Rebuild a location and choose part order by exact extraction equality."""
    groups=[]
    for part in loc.parts:
        strand=part.strand if part.strand is not None else loc.strand
        old_positions=(range(int(part.start)+1,int(part.end)+1) if strand>=0
                       else range(int(part.end),int(part.start),-1))
        mapped=[map_pos(p,cut,L) for p in old_positions]
        # split mapped positions at the new origin while retaining traversal order
        runs=[]; cur=[mapped[0]] if mapped else []
        for a,b in zip(mapped,mapped[1:]):
            if abs(b-a)==1: cur.append(b)
            else:
                if cur:runs.append(cur)
                cur=[b]
        if cur:runs.append(cur)
        groups.append([FeatureLocation(min(run)-1,max(run),strand=loc.strand) for run in runs])
    flat=[x for g in groups for x in g]
    if not flat:return loc
    # Try biologically equivalent orderings; feature sequence equality is the validator.
    for perm in itertools.permutations(flat):
        candidate=perm[0] if len(perm)==1 else CompoundLocation(list(perm),'join')
        tmp=type('Tmp',(),{'location':candidate,'extract':lambda self,seq: candidate.extract(seq)})()
        if str(tmp.extract(Seq(new_seq)))==old_seq:
            # A former origin-crossing join may become contiguous after rotation;
            # collapse only adjacent same-strand parts when extraction is unchanged.
            if len(perm)>1 and all(perm[i].strand==perm[0].strand for i in range(len(perm))):
                ordered=list(perm); merged=[]
                for part in ordered:
                    if merged and int(merged[-1].end)==int(part.start):
                        merged[-1]=FeatureLocation(int(merged[-1].start),int(part.end),strand=loc.strand)
                    else: merged.append(part)
                candidate2=merged[0] if len(merged)==1 else CompoundLocation(merged,'join')
                if str(candidate2.extract(Seq(new_seq)))==old_seq: candidate=candidate2
                # The permuted parts can be contiguous in coordinate space even
                # when their stored biological order is reverse-strand.
                lo=min(int(x.start) for x in perm); hi=max(int(x.end) for x in perm)
                covered=sum(int(x.end)-int(x.start) for x in perm)
                candidate3=FeatureLocation(lo,hi,strand=loc.strand)
                if covered==hi-lo and str(candidate3.extract(Seq(new_seq)))==old_seq:
                    candidate=candidate3
            return candidate
    raise AssertionError(f'could not preserve feature extraction for {loc}')

def rotate_record(path,cut):
    p=ROOT/path
    rec=SeqIO.read(p,'genbank')
    old=str(rec.seq).upper();L=len(old)
    assert cut>=1 and cut<=L
    new=old[cut-1:]+old[:cut-1]
    old_extract=[]
    for f in rec.features:
        old_extract.append((f, str(f.extract(Seq(old)))))
    rec.seq=Seq(new)
    for f,oldseq in old_extract:
        f.location=transformed_location(f.location,cut,L,oldseq,new)
        assert str(f.extract(rec.seq))==oldseq, f'{path}: feature extraction changed {f}'
    # Keep source first and order remaining features in new coordinate order.
    src=[f for f in rec.features if f.type=='source']
    others=[f for f in rec.features if f.type!='source']
    others.sort(key=lambda f:(min(int(x.start) for x in f.location.parts), max(int(x.end) for x in f.location.parts)))
    rec.features=src+others
    if p.suffix.lower()=='.gb': SeqIO.write(rec,p,'genbank')
    else: SeqIO.write(rec,p,'fasta')
    return sha_seq(old),sha_seq(new),L,new

def rotate_fasta(path,cut):
    p=ROOT/path
    rec=SeqIO.read(p,'fasta'); old=str(rec.seq).upper();L=len(old);new=old[cut-1:]+old[:cut-1]
    rec.seq=Seq(new); SeqIO.write(rec,p,'fasta')
    return sha_seq(old),sha_seq(new),L,new

rows=[]
for sample,d in ROTATE.items():
    paths=d['paths']
    for rel in paths:
        if not (ROOT/rel).exists(): raise FileNotFoundError(rel)
    # Back up each current file before any modification.
    for rel in paths: backup(Path(rel))
    for rel in paths:
        if rel.endswith('.gb'): oldh,newh,L,new=rotate_record(Path(rel),d['cut'])
        else: oldh,newh,L,new=rotate_fasta(Path(rel),d['cut'])
        rows.append({'sample':sample,'file':rel,'cut_original_1based':d['cut'],'length_bp':L,'old_sequence_sha256':oldh,'new_sequence_sha256':newh,'sequence_rotation':'old[%d:] + old[:%d]'%(d['cut'],d['cut']-1),'validation':'PASS'})

# Update central package checksums and archive after validation.
sumfile=ROOT/'artemis_ready/all_species/SHA256SUMS.txt'
backup(sumfile.relative_to(ROOT))
lines=[]
for p in sorted((ROOT/'artemis_ready/all_species').iterdir()):
    if p.suffix in ('.fasta','.gb'):
        h=hashlib.sha256(p.read_bytes()).hexdigest(); lines.append(f'{h}  {p.name}')
sumfile.write_text('\n'.join(lines)+'\n')

archive=ROOT/'artemis_ready/mitogenomas_anfibios_11species_Artemis.tar.gz'
if archive.exists(): backup(archive.relative_to(ROOT))
with tarfile.open(archive,'w:gz') as tf:
    tf.add(ROOT/'artemis_ready/all_species',arcname='all_species')

out=ROOT/'reports/co784_origin_12S_transformation.tsv'
with out.open('w',newline='') as h:
    w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
print('rotated',sorted(ROTATE),'files',len(rows))
