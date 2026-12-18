"""Sample348 preserved-contig comparisons and existing BAM coverage; no assembly."""
import csv,json,hashlib,re,itertools,subprocess,statistics
from collections import Counter,defaultdict
from pathlib import Path
import edlib
from Bio import SeqIO
from Bio.Seq import Seq
R=Path(__file__).resolve().parents[1];W=R/'working/348_structural_curation';W.mkdir(exist_ok=True,parents=True)
SAM='/opt/apps/GeneMark-ETP/tools/samtools'
def rows(p):
    with (R/p).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rr):
    with (R/p).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]),delimiter='\t');w.writeheader();w.writerows(rr)
def run(cmd):return subprocess.run(cmd,check=True,capture_output=True,text=True).stdout
manifest=[x for x in rows('reports/co784_candidate_bam_manifest.tsv') if x['sample']=='348'];info={};inventory=[]
for x in manifest:
    cid=x['candidate_id'];p=R/x['candidate_fasta_original'];rec=list(SeqIO.parse(p,'fasta'));bam=R/f'pilot/Chiasmocleis veracruz/read_validation/{cid}/{cid}.sorted.bam';bai=Path(str(bam)+'.bai')
    qc=subprocess.run([SAM,'quickcheck',str(bam)],capture_output=True,text=True)
    idx=run([SAM,'idxstats',str(bam)]);(W/f'{cid}.idxstats.tsv').write_text(idx)
    reference=R/x['mapping_reference_fasta'];mapped=list(SeqIO.parse(reference,'fasta'))
    assert [str(z.seq) for z in rec]==[str(z.seq) for z in mapped], 'Reference sequence mismatch'
    assert qc.returncode==0 and bai.exists()
    ix=[line.split('\t') for line in idx.splitlines() if not line.startswith('*')]
    assert [(z[0],int(z[1])) for z in ix]==[(z.id,len(z)) for z in mapped]
    ss=[str(z.seq).upper() for z in rec];info[cid]=dict(sequences=ss,records=rec,bam=str(bam),mapping_records=mapped)
    match=re.search(r'Seed_([ABC])_k(\d+)',p.name)
    inventory.append(dict(candidate_id=cid,absolute_path=str(p),bp_total=sum(map(len,ss)),number_of_contigs=len(ss),individual_contig_lengths=';'.join(map(lambda s:str(len(s)),ss)),seed=match[1] if match else 'NA',kmer=match[2] if match else 'NA',original_filename=p.name,NOVOPlasty_circularization_claim='YES' if 'Circularized' in p.name else 'NO',SHA256=hashlib.sha256(p.read_bytes()).hexdigest(),non_ACGT_count=sum(c not in 'ACGT' for s in ss for c in s),existing_BAM=str(bam),existing_BAI=str(bai),mapping_status='COMPLETE_VALIDATED',mapping_reference_sequence_match='EXACT_SEQUENCE; headers may be normalized',biological_circularization_status='NOT_TESTED'))
write('reports/348_candidate_inventory.tsv',inventory);print('INVENTORY',[(x['candidate_id'],x['individual_contig_lengths']) for x in inventory],flush=True)
# Circular offset voting, then complete NW alignment, both strands. Derived strings only.
def normalized(a,b):
    best=None
    for orient,bb in [('FORWARD',b),('REVERSE_COMPLEMENT',str(Seq(b).reverse_complement()))]:
        lookup=defaultdict(list)
        for j in range(len(bb)-30):lookup[bb[j:j+31]].append(j)
        votes=Counter()
        for i in range(0,len(a)-30,67):
            for j in lookup.get(a[i:i+31],[])[:20]:votes[(j-i)%len(bb)]+=1
        offsets=[0]+[v for v,_ in votes.most_common(4)]
        for off in set(offsets):
            ss=bb[off:]+bb[:off];al=edlib.align(a,ss,mode='NW',task='path')
            if best is None or al['editDistance']<best['editDistance']:best=dict(al,orientation=orient,offset=off,normalized=ss)
    cigar=best['cigar'];parts=[(int(n),op) for n,op in re.findall(r'(\d+)([=XID])',cigar)];same=sum(n for n,op in parts if op=='=');mismatch=sum(n for n,op in parts if op=='X');indel=sum(n for n,op in parts if op in 'ID');largest=max([n for n,op in parts if op in 'ID'] or [0])
    best.update(aligned_bp=same+mismatch,identity=100*same/(same+mismatch) if same+mismatch else 0,mismatches=mismatch,indel_bp=indel,largest_indel=largest)
    return best
long=[c for c in info if len(info[c]['sequences'])==1];pairs=[]
for a,b in itertools.combinations(long,2):
    z=normalized(info[a]['sequences'][0],info[b]['sequences'][0]);(W/f'{a}_{b}.alignment.json').write_text(json.dumps({k:v for k,v in z.items() if k!='normalized'},indent=2))
    pairs.append(dict(candidate_A=a,candidate_B=b,orientation=z['orientation'],circular_offset=z['offset'],aligned_bp=z['aligned_bp'],identity=z['identity'],mismatches=z['mismatches'],indel_bp=z['indel_bp'],largest_indel=z['largest_indel'],relation='SAME_ARCHITECTURE_MINOR_VARIANTS' if z['largest_indel']<50 and z['identity']>=99 else 'MATERIAL_OR_REPEAT_MEDIATED_DIFFERENCE'))
write('working/348_structural_curation/long_rotation_comparisons.tsv',pairs);print('LONG PAIRS',pairs,flush=True)
# Each multicontig sequence is individually searched against each long candidate doubled.
homology=[]
from Bio.Seq import Seq
for c in info:
    if c in long:continue
    for i,s in enumerate(info[c]['sequences']):
        for target in long:
            t=info[target]['sequences'][0];alts=[]
            for orientation,query in [('FORWARD',s),('REVERSE_COMPLEMENT',str(Seq(s).reverse_complement()))]:
                al=edlib.align(query,t+t,mode='HW',task='path');alts.append((al['editDistance'],orientation,al))
            _,orient,al=min(alts,key=lambda x:x[0]);loc=al['locations'][0]
            homology.append(dict(candidate=c,contig_index=i+1,contig_bp=len(s),target=target,orientation=orient,target_start_1based=loc[0]%len(t)+1,target_end_1based=loc[1]%len(t)+1,origin_wrap='YES' if loc[0]//len(t)!=loc[1]//len(t) else 'NO',edit_distance=al['editDistance'],identity_approx=100*(1-al['editDistance']/len(s)),cigar=al['cigar'],relation='SUBSET_NEAR_IDENTICAL' if al['editDistance']/len(s)<.01 else 'COMPLEX_OR_DIVERGENT'))
write('working/348_structural_curation/multicontig_to_long.tsv',homology);print('MULTICONTIG COMPARISONS COMPLETE',flush=True)
support=[];windows=[]
for cid,v in info.items():
    dp=W/f'{cid}.depth.tsv'
    if not dp.exists():dp.write_text(run([SAM,'depth','-aa','-G','3844','-q','0','-Q','0',v['bam']]))
    depth=defaultdict(list)
    for line in dp.read_text().splitlines():ref,pos,d=line.split('\t');depth[ref].append(int(d))
    sp=W/f'{cid}.mapped.sam'
    if not sp.exists():sp.write_text(run([SAM,'view','-F','3844',v['bam']]))
    clip=Counter();discord=Counter();proper=set();disc=set();clipped=set();inserts=[]
    for line in sp.read_text().splitlines():
        f=line.split('\t');flag=int(f[1]);key=(f[2],(int(f[3])-1)//100)
        if 'S' in f[5] or 'H' in f[5]:clip[key]+=1;clipped.add(f[0])
        if flag&1 and not flag&2:discord[key]+=1;disc.add(f[0])
        if flag&2:proper.add(f[0])
        if flag&64 and flag&2 and int(f[4])>=20 and abs(int(f[8]))>0:inserts.append(abs(int(f[8])))
    if inserts:(W/f'{cid}.insert_control.json').write_text(json.dumps(dict(n=len(inserts),median=statistics.median(inserts),p01=sorted(inserts)[int(.01*(len(inserts)-1))],p99=sorted(inserts)[int(.99*(len(inserts)-1))])))
    total=[]
    for ref,ds in depth.items():
        total+=ds
        for st in range(0,len(ds),100):
            a=ds[st:st+100];windows.append(dict(candidate=cid,reference=ref,start=st+1,end=st+len(a),window_bp=len(a),mean_depth=statistics.mean(a),median_depth=statistics.median(a),min_depth=min(a),max_depth=max(a),breadth1=sum(x>=1 for x in a)/len(a),breadth10=sum(x>=10 for x in a)/len(a),breadth20=sum(x>=20 for x in a)/len(a),zero_bp=a.count(0),clipped_alignment_starts=clip[(ref,st//100)],discordant_alignment_starts=discord[(ref,st//100)]))
    support.append(dict(candidate=cid,mean_depth=statistics.mean(total),median_depth=statistics.median(total),min_depth=min(total),max_depth=max(total),breadth1=sum(x>=1 for x in total)/len(total),breadth5=sum(x>=5 for x in total)/len(total),breadth10=sum(x>=10 for x in total)/len(total),breadth20=sum(x>=20 for x in total)/len(total),zero_coverage_bp=total.count(0),properly_paired_QNAMEs=len(proper),discordant_QNAMEs=len(disc),soft_or_hard_clipped_QNAMEs=len(clipped),depth_method='samtools depth -aa -G3844 -q0 -Q0; overlaps retained; aggregate individual contig coordinates, not concatenated molecule'))
    print('COVERAGE',cid,support[-1],flush=True)
write('reports/348_structural_hypothesis_read_support.tsv',support);write('reports/348_candidate_window_coverage.tsv',windows)
(W/'inventory_info.json').write_text(json.dumps(inventory,indent=2))
