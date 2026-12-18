"""Confere cada posição dos CDS revisados no BAM gerado pelo MitoCurator (MQ>=20)."""
import glob, pysam
from collections import Counter
from Bio import SeqIO
SPEC=[("348","ND1",3203,4163),("348","ND2",4374,5411),("348","COX2",7469,8164),("348","ATP8",8225,8389),("348","ND5",12133,13935),("284","ND1",3248,4211),("284","COX2",7513,8197)]
print("sample\tgene\tinterval\tmin_depth\tmedian_depth\tmajority_differs\tmin_ref_fraction\tmax_insertion_fraction")
for n,g,a,b in SPEC:
    seq=str(SeqIO.read(glob.glob(f"artemis_ready/mitogenomas_12amostras_curadoria_Artemis_20261007/{n}_*.gb")[0],"genbank").seq).upper()
    bg=g
    d=f"mitocurator_runs/{n}_suggest_2e58a00/out/06_local_consensus/{bg}" if (n,g)!=("348","COX2") else "mitocurator_runs/348_suggest_2e58a00/manual_COX2"
    region=str(SeqIO.read(d+"/region.fa","fasta").seq).upper()
    off=seq.find(region); assert off>=0
    bam=pysam.AlignmentFile(d+"/mapped.filtered.bam"); ctg=bam.references[0]
    cols={}
    covered=(off+1, off+len(region))
    if not (covered[0]<=a and b<=covered[1]): print(n,g,'AVISO: BAM cobre só',covered)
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
