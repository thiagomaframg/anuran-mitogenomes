#!/usr/bin/env python3
"""Targeted, competitive junction assay for sample 211; leaves global BAMs unchanged."""
import csv, os, re, statistics, subprocess
from collections import Counter, defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
MINIMAP='/opt/apps/minimap2/minimap2'; SAMTOOLS='/opt/apps/GeneMark-ETP/tools/samtools'
R1='/data/reads/mitogenomas/anuros/2696-2bacteria/Data/Unknown_CO065-001R0001_good_1.fq.gz'
R2='/data/reads/mitogenomas/anuros/2696-2bacteria/Data/Unknown_CO065-001R0001_good_2.fq.gz'
OUT=ROOT/'working/211_competing_junctions'; OUT.mkdir(parents=True,exist_ok=True)
def rec(path,name):
    n=None;s=[]
    for x in Path(path).read_text().splitlines():
        if x.startswith('>'):
            if n==name:return ''.join(s)
            n=x[1:].split()[0];s=[]
        elif n==name:s.append(x.strip())
    if n==name:return ''.join(s)
    raise ValueError(name)
def wrap(seq,start,end): # 1-based inclusive, permits wrap
    return ''.join(seq[(i-1)%len(seq)] for i in range(start,end+1))
def blocks(pos,cigar):
    p=st=pos;ans=[]
    for ns,o in re.findall(r'(\d+)([MIDNSHP=X])',cigar):
        n=int(ns)
        if o in 'M=X':p+=n
        elif o in 'DN':
            if p>st:ans.append((st,p-1))
            p+=n;st=p
    if p>st:ans.append((st,p-1))
    return ans
def assay(name,seq,centers,notes):
    fa=OUT/f'{name}.fasta';fa.write_text(f'>{name}\n{seq}\n')
    bam=OUT/f'{name}.sorted.bam'; log=OUT/f'{name}.log'
    cmd=f'{MINIMAP} -ax sr -t 8 {fa} {R1} {R2}'
    valid=bam.exists() and Path(str(bam)+'.bai').exists() and subprocess.run([SAMTOOLS,'quickcheck',str(bam)]).returncode==0
    if not valid:
        with open(log,'w') as lf:
            lf.write('COMMAND '+cmd+'\n')
            p1=subprocess.Popen([MINIMAP,'-ax','sr','-t','8',str(fa),R1,R2],stdout=subprocess.PIPE,stderr=lf)
            p2=subprocess.Popen([SAMTOOLS,'view','-u','-F','4','-'],stdin=p1.stdout,stdout=subprocess.PIPE,stderr=lf)
            p3=subprocess.Popen([SAMTOOLS,'sort','-@','4','-o',str(bam),'-'],stdin=p2.stdout,stderr=lf)
            p1.stdout.close();p2.stdout.close();p3.wait();p1.wait();p2.wait()
            subprocess.run([SAMTOOLS,'index',str(bam)],stderr=lf)
            subprocess.run([SAMTOOLS,'quickcheck',str(bam)],stderr=lf)
    alns=[]; result=[]
    for line in subprocess.check_output([SAMTOOLS,'view',str(bam)],text=True).splitlines():
        x=line.split('\t');flag=int(x[1]);pos=int(x[3]);mq=int(x[4])
        alns.append(dict(q=x[0],flag=flag,pos=pos,mq=mq,cigar=x[5],tlen=int(x[8]),blocks=blocks(pos,x[5])))
    for jid,c in centers:
        primary=[r for r in alns if not(r['flag']&0x900) and r['mq']>=20]
        s20={r['q'] for r in primary if any(a<=c-19 and b>=c+20 for a,b in r['blocks'])}
        s30={r['q'] for r in primary if any(a<=c-29 and b>=c+30 for a,b in r['blocks'])}
        byq=defaultdict(list)
        for r in primary:byq[r['q']].append(r)
        proper=disc=abn=0
        for q,rs in byq.items():
            left=any(any(a<=c-1<=b for a,b in r['blocks']) for r in rs);right=any(any(a<=c+1<=b for a,b in r['blocks']) for r in rs)
            if not(left and right):continue
            if any(r['flag']&2 for r in rs):proper+=1
            else:
                disc+=1
                # classify orientation for at least one paired record
                for r in rs:
                    if not(r['flag']&1):continue
                    normal=(r['pos']<=r['pos']+r['tlen'] and not(r['flag']&16) and r['flag']&32) or (r['pos']>r['pos']+r['tlen'] and r['flag']&16 and not(r['flag']&32))
                    if not normal:abn+=1;break
        clips=sum(1 for r in primary if ('S' in r['cigar']) and any(min(abs(a-c),abs(b-c))<=20 for a,b in r['blocks']))
        dep=subprocess.check_output([SAMTOOLS,'depth','-aa','-Q','20','-q','20','-r',f'{name}:{c-100}-{c+99}',str(bam)],text=True)
        ds=[int(x.split('\t')[2]) for x in dep.splitlines()];
        # A central 60-mer is unique only within the four hypothesis references.
        motif=seq[c-30:c+30]
        result.append(dict(junction_id=jid,hypothesis=name,junction_coordinates=f'{c}|{c+1}',spanning20=len(s20),spanning30=len(s30),unique_spanning=0,supporting_pairs=proper,discordant_pairs=disc,abnormal_orientation=abn,soft_clipping=clips,mean_depth=f'{sum(ds)/len(ds):.3f}',mapq_summary='primary MAPQ>=20 counted; aligner mapQ retained in BAM',repeat_context='central60 uniqueness assessed after all references are built',notes=notes,motif=motif))
    return result
def main():
    hist='pilot/Trachycephalus_mesophaeus/novoplastyContigs_1_Tmesophaeus_CO065_R0001.fasta'
    c49p='pilot/Trachycephalus_mesophaeus/novoplasty_unfiltered_validation/seed_A/k33Contigs_1_CO065_211_unfiltered_seed_A_k33.fasta'
    c48p='pilot/Trachycephalus_mesophaeus/novoplasty_unfiltered_validation/seed_A/k21Contigs_1_CO065_211_unfiltered_seed_A_k21.fasta'
    h=rec(hist,'Contig01+26039641'); e304=rec(c49p,'Contig04+34929872');e452=rec(c48p,'Contig05+34929872')
    allrows=[]
    allrows+=assay('CORE',h[-500:]+h[:500],[('CORE_END_START',500)],'H001 END|START is the junction that extensions replace.')
    # A circular 1000-bp view contains both G002 transitions: core-tail|extension and extension|core-head.
    allrows+=assay('EXT304',e304[-500:]+e304[:500],[('EXT304_CORE_TO_EXTRA',500),('EXT304_EXTRA_TO_CORE',804)],'C049 representative; G002 same primary sequence.')
    allrows+=assay('EXT452_LEFT',wrap(e452,16257-500,16257+500),[('EXT452_CORE_TO_EXTRA',500)],'C048 representative, source boundary 16257|16258.')
    allrows+=assay('EXT452_RIGHT',wrap(e452,304-500,304+500),[('EXT452_EXTRA_TO_CORE',500)],'C048 representative, source boundary 304|305.')
    refs=[r['motif'] for r in allrows]
    for r in allrows:
        r['repeat_context']=f"central60 copies among competitive junctions: {sum(m==r['motif'] or m==r['motif'][::-1] for m in refs)}"
        r.pop('motif')
        r['support_specificity']='NO_DISCRIMINATING_SUPPORT' if r['spanning20']==0 else 'REPEAT_AMBIGUOUS_SUPPORT'
        r['junction_status']='SUPPORTED_BUT_REPEAT_AMBIGUOUS' if r['spanning20']>=5 else ('PARTIALLY_SUPPORTED' if r['spanning20'] else 'NOT_SUPPORTED')
    fields=['hypothesis','junction_id','junction_coordinates','spanning20','spanning30','unique_spanning','supporting_pairs','discordant_pairs','abnormal_orientation','soft_clipping','mean_depth','mapq_summary','repeat_context','support_specificity','junction_status','notes']
    with open(ROOT/'reports/211_competing_junction_evidence.tsv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(allrows)
if __name__=='__main__':main()
