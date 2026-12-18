import pysam, collections, statistics
from Bio import SeqIO
# (amostra, gene, início, fim) = intervalo v2 completo
SPEC=[("079","ND1",2660,3635),("079","COX3",8552,9335),("079","ND3",9405,9744),("079","ND4",10112,11476),
("164","ND1",3754,4714),("164","ATP6",8931,9612),("164","COX3",9613,10396),("164","ND3",10464,10803),("164","ND4",11154,12513),("164","ND5",12683,14485),
("230","ND1",3341,4316),("230","ND2",4526,5560),("230","COX3",9217,10000),("230","ND3",10070,10410),("230","ND4",10777,12141)]
def column(bam,name,pos):
    c=collections.Counter(); ins=0
    for col in bam.pileup(name,pos-1,pos,truncate=True,min_base_quality=0,max_depth=100000,stepper="nofilter"):
        for p in col.pileups:
            if p.is_refskip: continue
            if p.is_del: c["-"]+=1
            else:
                c[p.alignment.query_sequence[p.query_position]]+=1
            if p.indel>0: ins+=1
    return c,ins
print("sample\tgene\tstart\tend\tmin_depth\tmedian_depth\tmajority_differs\tmin_ref_frac\tpos_min\tmax_ins_frac")
for n,g,a,b in SPEC:
    d=f"mitocurator_runs/{n}_suggest_2e58a00/manual_full"
    r=SeqIO.read(d+"/genome.fa","fasta"); s=str(r.seq).upper(); bam=pysam.AlignmentFile(d+"/mapped.bam")
    dp=[];diff=[];mf=(1,None);mi=0
    for pos in range(a,b+1):
        c,ins=column(bam,r.id,pos); t=sum(c.values()); dp.append(t)
        if not t: diff.append((pos,s[pos-1],"sem reads")); continue
        f=c[s[pos-1]]/t
        if c.most_common(1)[0][0]!=s[pos-1]: diff.append((pos,s[pos-1],dict(c)))
        if f<mf[0]: mf=(f,pos)
        mi=max(mi,ins/t)
    print(n,g,a,b,min(dp),int(statistics.median(dp)),diff[:6] if diff else 0,round(mf[0],3),mf[1],round(mi,3),sep="\t")
# ND5 da 164: a deleção de 114 nt proposta pelo candidato tem apoio?
bam=pysam.AlignmentFile("mitocurator_runs/164_suggest_2e58a00/manual_full/mapped.bam"); name=bam.references[0]
span=collections.Counter()
for rd in bam.fetch(name,14000,14310):
    pos=rd.reference_start
    for op,L in rd.cigartuples:
        if op==2 and L>=50: span[("del",pos+1,L)]+=1
        if op in(0,2,3,7,8): pos+=L
for x in (14095,14209):
    through=sum(1 for rd in bam.fetch(name,x-1,x) if rd.reference_start<=x-16 and rd.reference_end>=x+15)
    clip=sum(1 for rd in bam.fetch(name,x-5,x+5) if rd.cigartuples and ((rd.cigartuples[0][0]==4 and abs(rd.reference_start+1-x)<=5) or (rd.cigartuples[-1][0]==4 and abs(rd.reference_end-x)<=5)))
    print(f"164 ND5 pos {x}: reads atravessando (±15 nt) {through}; com clipping a ±5 nt {clip}")
print("164 ND5 deleções >=50 nt nos CIGAR:",dict(span))
s=str(SeqIO.read("mitocurator_runs/164_suggest_2e58a00/manual_full/genome.fa","fasta").seq).upper()
print("bordas:",s[14094-12:14094],"|",s[14094:14094+114][:30],"...",s[14094+114-30:14094+114],"|",s[14208:14220])
