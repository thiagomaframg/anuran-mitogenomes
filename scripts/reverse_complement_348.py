#!/usr/bin/env python3
"""Reverse-complement selected C079 representations for comparison only."""
from pathlib import Path
import shutil, hashlib, csv, tarfile, itertools
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, CompoundLocation

ROOT=Path(__file__).resolve().parents[1]
BACK=ROOT/'reports/origin_348_rc_backup_20261006'
PATHS=[
 'artemis_ready/sample348/Chiasmocleis_veracruz_sample348_core_for_Artemis.fasta',
 'artemis_ready/sample348/Chiasmocleis_veracruz_sample348_core_for_Artemis.gb',
 'artemis_ready/all_species/348_Chiasmocleis_veracruz.fasta',
 'artemis_ready/all_species/348_Chiasmocleis_veracruz.gb',
]

def sha(s):return hashlib.sha256(str(s).upper().replace('\n','').encode()).hexdigest()
def backup(rel):
 d=BACK/Path(rel).name; d.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(ROOT/rel,d)
def map_pos(p,L):return L-p+1

def transform(loc,L,old,new):
    groups=[]
    for part in loc.parts:
        strand=part.strand if part.strand is not None else loc.strand
        # sequence traversal of each part before RC
        ps=(range(int(part.start)+1,int(part.end)+1) if strand>=0 else range(int(part.end),int(part.start),-1))
        mapped=[map_pos(p,L) for p in ps]
        # mapped traversal can be descending; split only at non-adjacent positions
        runs=[]; cur=[mapped[0]] if mapped else []
        for a,b in zip(mapped,mapped[1:]):
            if abs(b-a)==1:cur.append(b)
            else:
                if cur:runs.append(cur)
                cur=[b]
        if cur:runs.append(cur)
        groups.append([FeatureLocation(min(x)-1,max(x),strand=-(loc.strand or 0) if loc.strand else None) for x in runs])
    flat=[x for g in groups for x in g]
    if not flat:return loc
    for perm in itertools.permutations(flat):
        c=perm[0] if len(perm)==1 else CompoundLocation(list(perm),'join')
        if str(c.extract(Seq(new)))==old:
            # collapse contiguous transformed pieces where sequence extraction remains exact
            if len(perm)>1:
                lo=min(int(x.start) for x in perm);hi=max(int(x.end) for x in perm)
                if sum(int(x.end)-int(x.start) for x in perm)==hi-lo:
                    c2=FeatureLocation(lo,hi,strand=-(loc.strand or 0) if loc.strand else None)
                    if str(c2.extract(Seq(new)))==old:c=c2
            return c
    raise AssertionError(f'feature extraction mismatch for {loc}')

def rc_gb(rel):
 p=ROOT/rel; rec=SeqIO.read(p,'genbank'); old=str(rec.seq).upper(); new=str(Seq(old).reverse_complement()); L=len(old)
 checks=[]
 for f in rec.features:
  oldx=str(f.extract(Seq(old))); f.location=transform(f.location,L,oldx,new)
  assert str(f.extract(Seq(new)))==oldx
  checks.append((f.type, (f.qualifiers.get('gene') or f.qualifiers.get('product') or [''])[0]))
 rec.seq=Seq(new)
 src=[f for f in rec.features if f.type=='source']; others=[f for f in rec.features if f.type!='source']
 others.sort(key=lambda f:(min(int(x.start) for x in f.location.parts),max(int(x.end) for x in f.location.parts)))
 rec.features=src+others; SeqIO.write(rec,p,'genbank')
 # rrnS must now be plus strand
 rr=[f for f in rec.features if (f.qualifiers.get('gene') or f.qualifiers.get('product') or [''])[0] in ('rrnS','12S')]
 assert rr and all(f.location.strand==1 for f in rr)
 return sha(old),sha(new),L,len(checks)

def rc_fasta(rel):
 p=ROOT/rel; rec=SeqIO.read(p,'fasta'); old=str(rec.seq).upper();new=str(Seq(old).reverse_complement());rec.seq=Seq(new);SeqIO.write(rec,p,'fasta');return sha(old),sha(new),len(old),1

rows=[]
for rel in PATHS: backup(rel)
for rel in PATHS:
 old,new,L,n=rc_gb(rel) if rel.endswith('.gb') else rc_fasta(rel)
 rows.append({'sample':348,'file':rel,'old_length_bp':L,'new_length_bp':L,'old_sequence_sha256':old,'new_sequence_sha256':new,'transform':'reverse_complement_only','rrnS_positive':'YES' if rel.endswith('.gb') else 'N/A','validation':'PASS'})

# checksums and package are derivatives of the central copies
sumfile=ROOT/'artemis_ready/all_species/SHA256SUMS.txt'; lines=[]
for p in sorted((ROOT/'artemis_ready/all_species').iterdir()):
 if p.suffix in ('.fasta','.gb'): lines.append(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}')
sumfile.write_text('\n'.join(lines)+'\n')
archive=ROOT/'artemis_ready/mitogenomas_anfibios_11species_Artemis.tar.gz'
with tarfile.open(archive,'w:gz') as tf:tf.add(ROOT/'artemis_ready/all_species',arcname='all_species')
with (ROOT/'reports/348_rc_transformation.tsv').open('w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
print('reverse-complemented sample348 C079 representations')
