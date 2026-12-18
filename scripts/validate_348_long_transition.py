"""Existing-BAM-only read linkage at shared-main/aligned-extra transitions."""
import csv,json,re,statistics,subprocess
from pathlib import Path
from collections import Counter
from Bio import SeqIO
from Bio.Seq import Seq
R=Path(__file__).resolve().parents[1];W=R/'working/348_structural_curation';SAM='/opt/apps/GeneMark-ETP/tools/samtools'
def read(p):
    with (R/p).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rr):
    with (R/p).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]),delimiter='\t');w.writeheader();w.writerows(rr)
inv={r['candidate_id']:r for r in read('reports/348_candidate_inventory.tsv')};hm=read('working/348_structural_curation/multicontig_to_long.tsv');support=[];regions=[]
for cid in ['C037','C038','C039','C040']:
    row=next(x for x in hm if x['candidate']=='C080' and x['contig_index']=='1' and x['target']==cid);b=int(row['target_end_1based']);rec=SeqIO.read(inv[cid]['absolute_path'],'fasta');s=str(rec.seq).upper();ref=rec.id
    cmd=[SAM,'view','-F','3844',inv[cid]['existing_BAM'],f'{ref}:{b-600}-{min(len(s),b+600)}'];raw=subprocess.run(cmd,check=True,capture_output=True,text=True).stdout;(W/f'{cid}.transition.sam').write_text(raw)
    p20=set();p30=set();high20=set();high30=set();pairs=set();proper=set();fr=set();compatible=set();disc=set();clip=set();records=[]
    for line in raw.splitlines():
        f=line.split('\t');flag=int(f[1]);pos=int(f[3]);mq=int(f[4]);ops=[(int(n),op) for n,op in re.findall(r'(\d+)([MIDNSHP=X])',f[5])];end=pos+sum(n for n,op in ops if op in 'MDN=X')-1
        spans={20:False,30:False};p=pos
        for n,op in ops:
            if op in 'M=X':
                for anchor in spans:
                    if p<=b-anchor+1 and p+n-1>=b+anchor:spans[anchor]=True
            if op in 'MDN=X':p+=n
        if spans[20]:p20.add(f[0]);high20.update([f[0]] if mq>=20 else [])
        if spans[30]:p30.add(f[0]);high30.update([f[0]] if mq>=20 else [])
        mate=int(f[7]);bridge=flag&1 and not flag&8 and f[6]=='=' and min(pos,mate)<=b-19 and max(end,mate+149)>=b+20 and max(pos,mate)<=b+600
        if bridge:
            pairs.add(f[0]);proper.update([f[0]] if flag&2 else []);disc.update([f[0]] if not flag&2 else [])
            ownrev=bool(flag&16);materev=bool(flag&32);inward=(not ownrev and materev and pos<=mate) or (ownrev and not materev and pos>=mate)
            if inward:fr.add(f[0])
            controlfile=W/f'{cid}.insert_control.json'
            if controlfile.exists():
                control=json.loads(controlfile.read_text())
                if inward and mq>=20 and control['p01']<=abs(int(f[8]))<=control['p99']:compatible.add(f[0])
        if any(op in 'SH' for n,op in ops) and (abs(pos-b)<=100 or abs(end-b)<=100):clip.add(f[0])
    # Replace inferred mate-end pair counts with pairs whose two actual local
    # primary records and coordinates are available. No assumed 150-bp mate end.
    from collections import defaultdict
    paired=defaultdict(dict)
    for line in raw.splitlines():
        f=line.split('\t');flag=int(f[1]);pos=int(f[3]);ops=[(int(n),op) for n,op in re.findall(r'(\d+)([MIDNSHP=X])',f[5])];end=pos+sum(n for n,op in ops if op in 'MDN=X')-1
        if flag&1 and not flag&8:paired[f[0]][1 if flag&64 else 2]=(pos,end,flag,int(f[4]),int(f[8]))
    pairs=set();proper=set();fr=set();compatible=set();disc=set()
    controlfile=W/f'{cid}.insert_control.json';control=json.loads(controlfile.read_text()) if controlfile.exists() else None
    for q,rr in paired.items():
        if len(rr)!=2:continue
        left,right=sorted(rr.values(),key=lambda r:r[0])
        if not (left[0]<=b-19 and right[1]>=b+20):continue
        pairs.add(q)
        if left[2]&2 and right[2]&2:proper.add(q)
        else:disc.add(q)
        inward=not left[2]&16 and bool(right[2]&16)
        if inward:fr.add(q)
        if control and inward and min(left[3],right[3])>=20 and control['p01']<=abs(left[4])<=control['p99']:compatible.add(q)
    copies=[]
    for anchor in [20,30,60]:
        for name,k in [('LEFT',s[b-anchor:b]),('RIGHT',s[b:b+anchor]),('COMBINED',s[b-anchor:b+anchor])]:
            count=sum(s[i:i+len(k)]==k or s[i:i+len(k)]==str(Seq(k).reverse_complement()) for i in range(len(s)-len(k)+1));copies.append((anchor,name,count))
    # Define context from own-copy occurrences, not recurrence in independently assembled same structure.
    context='UNIQUE' if all(n==1 for a,side,n in copies) else 'AMBIGUOUS_REPEAT_CONTEXT'
    specific20=len(high20) if context=='UNIQUE' else 0;specific30=len(high30) if context=='UNIQUE' else 0
    depthfile=W/f'{cid}.depth.tsv';dep=[]
    if depthfile.exists():dep=[int(x.split('\t')[2]) for x in depthfile.read_text().splitlines()]
    extra=dep[b:] if dep else []
    support.append(dict(candidate=cid,region_id=cid+'_SHARED_MAIN_TO_LONG_TAIL',boundary=b,spanning20=len(p20),spanning30=len(p30),structure_specific_spanning20=specific20,structure_specific_spanning30=specific30,MAPQ20_spanning20=len(high20),proper_pairs=len(proper),supporting_pairs=len(pairs),proper_orientation_pairs=len(fr),insert_compatible_pairs=len(compatible),discordant_pairs=len(disc),soft_clipped_QNAMEs=len(clip),repeat_context=context,anchor_exact_copies=json.dumps(copies),extra_bp=len(s)-b,extra_mean_depth=statistics.mean(extra) if extra else 'NOT_YET_AVAILABLE',extra_zero_bp=extra.count(0) if extra else 'NOT_YET_AVAILABLE',interpretation='Shared main-contig alignment endpoint, not an invented unique 6kb insertion boundary; spans require continuous aligned blocks; missing short-contig sequence is not competitive incompatibility'))
    regions.append(dict(region_id=cid+'_SHARED_MAIN_TO_LONG_TAIL',candidate=cid,shared_alignment_coordinates=row['target_start_1based']+'..'+str(b),additional_coordinates=str(b+1)+'..'+str(len(s)),boundary_definition='ALIGNMENT_ENDPOINT; not automatically biological unique junction',comparison='long candidate vs C080 principal contig',difference_type='LONG_TAIL_NOT_PRESENT_IN_SHORT_MAIN_REPRESENTATION',repeat_context=context,notes='Auxiliary contigs remain separate; no competing short connection is implied'))
write('reports/348_discriminating_read_support.tsv',support);write('reports/348_discriminating_structural_regions.tsv',regions)
print(json.dumps(support,indent=2))
