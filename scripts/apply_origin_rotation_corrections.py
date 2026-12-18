#!/usr/bin/env python3
"""Apply only the documented one-base origin rotation to 341/342/355.

The selected records for these three independently supported circular
representations have no feature at base 1 and tRNA-Phe starts at base 2.
Records are backed up before writing.  S. palustris is deliberately excluded:
its tRNA-Pro is a complete reverse-strand feature crossing the current origin,
so forcing tRNA-Phe to base 1 would obscure a real overlap rather than correct
an error.  Partial/unresolved records are also excluded.
"""
from pathlib import Path
import copy, csv, hashlib, shutil
from Bio import SeqIO
from Bio.SeqFeature import SimpleLocation, CompoundLocation

ROOT=Path(__file__).resolve().parents[1]
BACK=ROOT/'reports/origin_audit_backup_20261006/rotation_inputs'
BACK.mkdir(parents=True,exist_ok=True)
TARGETS={
341:{'gb':['final_curated/submission/Dasypops_schirchi_sample341_mitogenome_final.gb','artemis_ready/all_species/341_Dasypops_schirchi.gb'], 'fa':['final_curated/submission/Dasypops_schirchi_sample341_mitogenome_final.fasta','artemis_ready/all_species/341_Dasypops_schirchi.fasta','standardized_origin/sample341_C033_standardized.fasta']},
342:{'gb':['final_curated/submission/Stereocyclops_incrassatus_sample342_mitogenome_final.gb','artemis_ready/all_species/342_Stereocyclops_incrassatus.gb'], 'fa':['final_curated/submission/Stereocyclops_incrassatus_sample342_mitogenome_final.fasta','artemis_ready/all_species/342_Stereocyclops_incrassatus.fasta','standardized_origin/sample342_C035_standardized.fasta']},
355:{'gb':['final_curated/submission/Stereocyclops_histrio_sample355_mitogenome_final.gb','artemis_ready/all_species/355_Stereocyclops_histrio.gb'], 'fa':['final_curated/submission/Stereocyclops_histrio_sample355_mitogenome_final.fasta','artemis_ready/all_species/355_Stereocyclops_histrio.fasta','standardized_origin/sample355_C041_standardized.fasta']},
}

def seq_hash(seq): return hashlib.sha256(str(seq).upper().encode()).hexdigest()
def nm(f): return (f.qualifiers.get('gene',[])+f.qualifiers.get('product',[])+[''])[0]
def fkey(f): return (f.type,nm(f),str(f.location),f.location.strand)
def shift_part(p,n,shift):
    a,b=int(p.start),int(p.end); na=(a-shift)%n; nb=(b-shift)%n
    if b-a==0:return []
    if na<nb and not (a<=shift<b): return [SimpleLocation(na,nb,strand=p.strand)]
    # split only if an interval crosses the new zero; not expected for current targets
    return [SimpleLocation(0,nb,strand=p.strand),SimpleLocation(na,n,strand=p.strand)] if na>=nb else [SimpleLocation(na,nb,strand=p.strand)]
def shift_location(loc,n,shift=1):
    out=[]
    for p in loc.parts: out.extend(shift_part(p,n,shift))
    if len(out)==1:return out[0]
    return CompoundLocation(out,operator='join')
def load_fa(path): return SeqIO.read(path,'fasta')

def main():
    rows=[]
    for sid,paths in TARGETS.items():
        gbpaths=[ROOT/x for x in paths['gb']]; fapaths=[ROOT/x for x in paths['fa']]
        # backup all sources exactly once
        for p in gbpaths+fapaths:
            dest=BACK/p.relative_to(ROOT); dest.parent.mkdir(parents=True,exist_ok=True)
            if not dest.exists(): shutil.copy2(p,dest)
        # use first GenBank as annotation authority and validate preconditions
        before=SeqIO.read(gbpaths[0],'genbank'); n=len(before.seq)
        feats=[f for f in before.features if f.type!='source']
        tr=[f for f in feats if 'phe' in ' '.join(f.qualifiers.get('gene',[])+f.qualifiers.get('product',[])).lower() and f.type.lower()=='trna']
        if not tr or min(int(p.start)+1 for f in tr for p in f.location.parts)!=2 or any(int(p.start)==0 for f in feats for p in f.location.parts):
            raise SystemExit(f'precondition failed for {sid}: expected tRNA-Phe at 2 and no base-1 feature')
        oldseq=before.seq; newseq=oldseq[1:]+oldseq[:1]
        # transform each GenBank independently from its own original coordinates
        for p in gbpaths:
            rec=SeqIO.read(p,'genbank'); rec.seq=newseq
            for f in rec.features: 
                if f.type!='source': f.location=shift_location(f.location,len(oldseq),1)
            SeqIO.write(rec,p,'genbank')
        for p in fapaths:
            rec=load_fa(p); rec.seq=newseq; SeqIO.write(rec,p,'fasta')
        # validation against original authoritative record and each updated artifact
        old_features={fkey(f):f.extract(oldseq) for f in feats}
        for p in gbpaths:
            rec=SeqIO.read(p,'genbank'); new_features=[f for f in rec.features if f.type!='source']
            newvals={ (f.type,nm(f),f.location.strand):f.extract(rec.seq) for f in new_features }
            same_feature_sequences=sum(1 for f in feats if newvals.get((f.type,nm(f),f.location.strand))==f.extract(oldseq))
            trnew=[f for f in new_features if 'phe' in ' '.join(f.qualifiers.get('gene',[])+f.qualifiers.get('product',[])).lower() and f.type.lower()=='trna']
            trstart=min(int(p.start)+1 for f in trnew for p in f.location.parts)
            rows.append([sid,str(p),len(oldseq),seq_hash(oldseq),seq_hash(rec.seq),'YES' if str(rec.seq)==str(newseq) else 'NO',len(feats),len(new_features),same_feature_sequences,trstart,'YES' if len(rec.seq)==len(oldseq) else 'NO'])
        for p in fapaths:
            rec=load_fa(p); rows.append([sid,str(p),len(oldseq),seq_hash(oldseq),seq_hash(rec.seq),'YES' if str(rec.seq)==str(newseq) else 'NO','FASTA','FASTA','NA','NA','YES' if len(rec.seq)==len(oldseq) else 'NO'])
    with (ROOT/'reports/co784_origin_rotation_validation.tsv').open('w',newline='') as fh:
        w=csv.writer(fh,delimiter='\t'); w.writerow(['sample','updated_file','bp_before','sha_before','sha_after','exact_one_base_rotation','feature_count_before','feature_count_after','feature_sequences_preserved','trnF_start_after','length_preserved']); w.writerows(rows)
    print('rotated samples:',','.join(map(str,TARGETS)))

if __name__=='__main__':main()
