"""Confere cada posição dos CDS revisados no BAM gerado pelo MitoCurator (MQ>=20)."""
import glob, pysam
from collections import Counter
from Bio import SeqIO
SPEC=[("269","ND1",2736,3696),("269","COX2",7007,7702),("341","ATP8",7686,7850),("342","ND1",2654,3614),("342","COX2",6928,7623),("355","ND1",2662,3622),("355","ND6",13390,13881)]
print("sample\tgene\tinterval\tmin_depth\tmedian_depth\tmajority_differs\tmin_ref_fraction\tmax_insertion_fraction")
for n,g,a,b in SPEC:
    seq=str(SeqIO.read(glob.glob(f"final_curated/submission/*sample{n}_*.gb")[0],"genbank").seq).upper()
    d=f"mitocurator_runs/{n}_suggest_2e58a00/out/06_local_consensus/{g}"
    region=str(SeqIO.read(d+"/region.fa","fasta").seq).upper()
    off=seq.find(region); assert off>=0
    bam=pysam.AlignmentFile(d+"/mapped.filtered.bam"); ctg=bam.references[0]
    cols={}
    for col in bam.pileup(ctg,a-1-off,b-off,truncate=True,min_base_quality=0,max_depth=100000,stepper="nofilter"):
        c=Counter(); ins=0
        for p in col.pileups:
            c["-" if p.is_del else p.alignment.query_sequence[p.query_position]]+=1
            ins+=p.indel>0
        cols[col.reference_pos+off+1]=(c,ins)
    dep=[]; diff=[]; fr=[]; ifr=[]
    for pos in range(a,b+1):
        c,ins=cols.get(pos,(Counter(),0)); t=sum(c.values()); dep.append(t)
        if t==0: diff.append(pos); fr.append(0); continue
        if c.most_common(1)[0][0]!=seq[pos-1]: diff.append(pos)
        fr.append(c[seq[pos-1]]/t); ifr.append(ins/t)
    print(n,g,f"{a}..{b}",min(dep),sorted(dep)[len(dep)//2],len(diff) if len(diff)>5 else (diff or 0),f"{min(fr):.3f}",f"{max(ifr):.3f}",sep="\t")
