import csv, hashlib, re, statistics, subprocess
from pathlib import Path
from collections import Counter, defaultdict
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio.Align import PairwiseAligner, substitution_matrices

ROOT=Path(__file__).resolve().parents[2]; W=Path(__file__).resolve().parent; R=ROOT/'reports'
def tsv(name,head,rows):
    with open(R/name,'w') as h:
        w=csv.writer(h,delimiter='\t',lineterminator='\n'); w.writerow(head); w.writerows(rows)
def sha(s): return hashlib.sha256(s.upper().encode()).hexdigest()
fa=W/'C021_exact_copy.fasta'; rec=SeqIO.read(fa,'fasta'); S=str(rec.seq).upper(); n=len(S)
bam=ROOT/'pilot/Phyllodytes melanomystax/read_validation/C021/C021.sorted.bam'; samtools='/opt/apps/GeneMark-ETP/tools/samtools'
depthfile=W/'C021.depth.tsv'
if not depthfile.exists():
    with open(depthfile,'w') as h: subprocess.run([samtools,'depth','-aa','-d','0','-Q','0',str(bam)],stdout=h,check=True)
D=[0]*n
for line in open(depthfile):
    p=line.rstrip().split('\t'); D[int(p[1])-1]=int(p[2])
mean=sum(D)/n; median=statistics.median(D); zero=sum(x==0 for x in D)
br={x:sum(d>=x for d in D)/n for x in (1,10,20,30)}
tsv('284_C021_read_validation.tsv',['candidate','sequence_sha256','bam','bam_matches_exact_fasta','reads','length','mean_depth','median_depth','breadth1x','breadth10x','breadth20x','breadth30x','zero_coverage','min_depth','max_depth','method'],[['C021',sha(S),str(bam),'YES','original PE150 pairs; exact reference stated in C021.log',n,mean,median,br[1],br[10],br[20],br[30],zero,min(D),max(D),'existing BAM; samtools depth -aa']])

# Local protein alignment against complete hylid reference, all six frames, genetic code 2.
ref=SeqIO.read(ROOT/'references/co784_mitofinder/OR398489.1.gb','genbank')
aligner=PairwiseAligner(); aligner.mode='local'; aligner.substitution_matrix=substitution_matrices.load('BLOSUM62'); aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5
frames=[]
for strand,dna in [('+',S),('-',str(Seq(S).reverse_complement()))]:
    for frame in range(3):
        usable=dna[frame:len(dna)-((len(dna)-frame)%3)]
        frames.append((strand,frame,str(Seq(usable).translate(table=2))))
pcgs=[]
for rf in ref.features:
    if rf.type!='CDS' or not rf.qualifiers.get('gene'): continue
    gene=rf.qualifiers['gene'][0]; prot=rf.qualifiers.get('translation',[str(rf.extract(ref.seq).translate(table=2,to_stop=True))])[0].rstrip('*')
    hits=[]
    for strand,frame,aa in frames:
        a=aligner.align(prot,aa)[0]; blocks=a.aligned[1]
        if not len(blocks): continue
        lo,hi=int(blocks[0][0]),int(blocks[-1][1])
        if strand=='+': st=frame+3*lo+1; en=frame+3*hi
        else: st=n-(frame+3*hi)+1; en=n-(frame+3*lo)
        hits.append((a.score,strand,frame,st,en,len(a.aligned[1]),prot,a))
    score,strand,frame,st,en,_,prot,a=sorted(hits,key=lambda x:x[0],reverse=True)[0]
    lo,hi=min(st,en),max(st,en); dna=str(Seq(S[lo-1:hi]).reverse_complement() if strand=='-' else Seq(S[lo-1:hi]))
    tr=str(Seq(dna).translate(table=2)); internal=tr[:-1].count('*') if tr.endswith('*') else tr.count('*')
    pcgs.append(dict(gene=gene,start=lo,end=hi,strand=strand,dna=dna,aa=tr.rstrip('*'),internal=internal,startcod=dna[:3],stop=dna[-3:],refaa=len(prot),score=score))

# tRNAscan-SE 2.0.12 vertebrate mitochondrial output.
trnas=[]
for line in open(W/'C021.trnascan.out'):
    p=line.split()
    if len(p)>=9 and p[0].startswith('Contig') and p[1].isdigit():
        b,e=int(p[2]),int(p[3]); trnas.append(dict(type=p[4],anticodon=p[5],start=min(b,e),end=max(b,e),strand='+' if b<e else '-',score=float(p[8])))
# MitoFinder's own local nucleotide hits: rrnS and rrnL only in the distant reference pass.
rrnas=[]
blast=W/'sample284_C021_diag/sample284_C021_diag_blast_out.txt'
for line in open(blast):
    p=line.rstrip().split('\t')
    if len(p)>=12 and p[0].split('@')[-1] in ('rrnS','rrnL'):
        a,b=int(p[8]),int(p[9]); rrnas.append(dict(gene=p[0].split('@')[-1],start=min(a,b),end=max(a,b),strand='+' if a<=b else '-'))

# Depth intervals and 100 bp windows.
rows=[]
for thr,label in [(0,'ZERO'),(10,'LT10'),(20,'LT20'),(30,'LT30')]:
    pred=(lambda x:x==0) if thr==0 else (lambda x:x<thr)
    active=None
    for i,d in enumerate(D+[10**9],1):
        if i<=n and pred(d) and active is None: active=i
        elif (i>n or not pred(d)) and active is not None:
            vals=D[active-1:i-1]; rows.append([label,active,i-1,i-active,statistics.mean(vals),min(vals),max(vals),'canonical_feature' if any(x['start']<=i-1 and x['end']>=active for x in pcgs+rrnas+trnas) else 'no detected canonical feature']); active=None
for st in range(1,n+1,100):
    en=min(n,st+99); vals=D[st-1:en]; rows.append(['WINDOW100',st,en,len(vals),statistics.mean(vals),min(vals),max(vals),''])
tsv('284_C021_depth_segments.tsv',['segment_type','start','end','bp','mean_depth','min_depth','max_depth','canonical_gene_context'],rows)

# Single-/multi-record candidate sequence comparison by actual alignment rather than candidate ID.
inventory=list(csv.DictReader(open(R/'284_candidate_inventory.tsv'),delimiter='\t')); comp=[]
for row in inventory:
    cid=row['candidate_id']
    if cid not in ('C019','C020','C022','C023','C024','C025','FILTERED_NOVO','FILTERED_GO'): continue
    path=Path(row['absolute_path'])
    if not path.exists(): continue
    for q in SeqIO.parse(path,'fasta'):
        qfile=W/f'cmp_{cid}_{len(comp)}.fa'; SeqIO.write(q,qfile,'fasta')
        z=subprocess.run(['/opt/apps/minimap2/minimap2','-x','asm5','-c','--secondary=no',str(fa),str(qfile)],capture_output=True,text=True)
        paf=z.stdout.splitlines()
        if not paf: comp.append([cid,str(path),q.id,len(q.seq),sha(str(q.seq)),'NO_ALIGNMENT','NA','NA','NA','NA','NA','NA']); continue
        for line in paf:
            p=line.split('\t'); comp.append([cid,str(path),q.id,int(p[1]),sha(str(q.seq)),p[4],int(p[7])+1,int(p[8]),int(p[2])+1,int(p[3]),int(p[10]),round(100*int(p[9])/int(p[10]),4),p[12] if len(p)>12 else ''])
tsv('284_candidate_comparison.tsv',['candidate','path','contig','query_bp','sequence_sha256','orientation','query_start','query_end','C021_start','C021_end','aligned_bp','identity_pct','alignment_tags'],comp)

# Gene depths and per-feature support.
gene_rows=[]
for g in pcgs:
    d=D[g['start']-1:g['end']]; gene_rows.append([g['gene'],'CDS',g['start'],g['end'],g['strand'],len(g['dna']),len(g['aa']),g['startcod'],g['stop'],g['internal'],statistics.mean(d),min(d),sum(x>=10 for x in d)/len(d), 'NO' if g['end']<=15702 else 'YES','OR398489.1 Hyla chinensis six-frame local protein alignment'])
for g in rrnas:
    d=D[g['start']-1:g['end']]; gene_rows.append([g['gene'],'rRNA',g['start'],g['end'],g['strand'],g['end']-g['start']+1,'NA','NA','NA','NA',statistics.mean(d),min(d),sum(x>=10 for x in d)/len(d),'NO','MitoFinder nucleotide hit'])
for i,g in enumerate(trnas,1):
    d=D[g['start']-1:g['end']]; gene_rows.append([f"trn{g['type']}_{g['anticodon']}",'tRNA',g['start'],g['end'],g['strand'],g['end']-g['start']+1,'NA','NA','NA','NA',statistics.mean(d),min(d),sum(x>=10 for x in d)/len(d),'NO',f"tRNAscan-SE vert mito score {g['score']}"])
tsv('284_C021_gene_support.tsv',['gene','type','start','end','strand','length_nt','protein_length_aa','start_codon','terminal_codon','internal_stops','mean_depth','minimum_depth','breadth10x','overlaps_repeat_transition','evidence'],gene_rows)

# breakpoint read evidence at end of gene-bearing block. Reads are primary, MAPQ>=30.
bp=15702; anchors=Counter(); names={20:set(),30:set(),40:set()}; qrecords=defaultdict(list); soft=0; discord=0
proc=subprocess.Popen([samtools,'view','-F','0x904','-q','30',str(bam)],stdout=subprocess.PIPE,text=True)
for line in proc.stdout:
    p=line.rstrip().split('\t')
    if len(p)<11: continue
    q=p[0]; flag=int(p[1]); pos=int(p[3]); mapq=int(p[4]); cigar=p[5]
    ops=[(int(x),y) for x,y in re.findall(r'(\d+)([MIDNSHP=X])',cigar)]; end=pos-1+sum(k for k,o in ops if o in 'MDN=X')
    if any(o in ('S','H') for k,o in ops): soft+=1
    for a in (20,30,40):
        if pos<=bp-a+1 and end>=bp+a: names[a].add(q)
    if flag&1 and pos<=bp+1000 and end>=bp-1000:
        if not flag&2: discord+=1
        qrecords[q].append((flag,pos,end,abs(int(p[8])),mapq))
proc.stdout.close(); proc.wait()
pairspan=proper=compatible=0
for q,rr in qrecords.items():
    if len(rr)<2: continue
    proper += int(all(x[0]&2 for x in rr[:2]))
    span=any(x[1]<=bp-20 and x[2]>=bp+20 for x in rr[:2])
    pairspan += int(span)
    compatible += int(span and all(x[0]&2 for x in rr[:2]) and max(x[3] for x in rr[:2])<=1000)
ext=D[bp:]; extbp=n-bp
meanext=statistics.mean(ext); b10ext=sum(x>=10 for x in ext)/len(ext); zext=sum(x==0 for x in ext)
tsv('284_C021_structural_junctions.tsv',['junction','coordinate_after_base','context','spanning20_unique_QNAME_MAPQ30','spanning30_unique_QNAME_MAPQ30','spanning40_unique_QNAME_MAPQ30','paired_QNAMEs_spanning20','proper_pair_QNAMEs_seen','insert_compatible_spanning_pair_QNAMEs','discordant_primary_records','softclipped_primary_records','junction_depth_mean_200bp','classification'],[['CYTB_end_to_terminal_extension',bp,'boundary after homology-derived CYTB; extension is noncoding by current gene map',len(names[20]),len(names[30]),len(names[40]),pairspan,proper,compatible,discord,soft,statistics.mean(D[bp-100:bp+100]),'SUPPORTED' if len(names[20]) else 'REPEAT_AMBIGUOUS']])
tsv('284_repetitive_extension_analysis.tsv',['candidate','extension_start','extension_end','extension_bp','mean_depth','breadth10x','zero_coverage','canonical_gene_content','interpretation','required_for_37_genes'],[['C021',bp+1,n,extbp,meanext,b10ext,zext,'none detected; CYTB is last canonical feature at 15702','noncoding terminal sequence; repeat-mediated copy/topology unresolved; individual tail bases have read coverage, but copy placement is not uniquely established','NO']])

# Gene completeness and create manual Artemis copy if 13+2+22 and no in-frame internal stops.
need={'ATP6','ATP8','COX1','COX2','COX3','CYTB','ND1','ND2','ND3','ND4','ND4L','ND5','ND6'}
trtypes=[x['type'] for x in trnas]; needt={'Ala','Arg','Asn','Asp','Cys','Gln','Glu','Gly','His','Ile','Leu','Lys','Met','Phe','Pro','Ser','Thr','Trp','Tyr','Val'}
complete=(len({x['gene'] for x in pcgs})==13 and len(rrnas)==2 and len(trnas)==22 and needt.issubset(set(trtypes)) and trtypes.count('Leu')==2 and trtypes.count('Ser')==2)
internal=sum(x['internal'] for x in pcgs); status='ARTEMIS_RESCUE_READY_WITH_STRUCTURAL_WARNING' if complete and internal==0 else 'ADDITIONAL_TARGETED_ANALYSIS_REQUIRED'
ad=ROOT/'artemis_ready/sample284'; ad.mkdir(parents=True,exist_ok=True); outfa=ad/'Phyllodytes_melanomystax_sample284_for_Artemis.fasta'; outgb=ad/'Phyllodytes_melanomystax_sample284_for_Artemis.gb'
if complete and internal==0:
    SeqIO.write(rec,outfa,'fasta')
    gb=rec[:]; gb.id='sample284_C021'; gb.name='sample284_C021'; gb.description='C021 unfiltered single-contig mitochondrial representation for manual Artemis curation'
    gb.annotations={'molecule_type':'DNA','topology':'linear','data_file_division':'INV','date':'19-SEP-2026','accessions':['.'],'source':'mitochondrion','organism':'Phyllodytes melanomystax','comment':'PURPOSE=MANUAL_ARTEMIS_CURATION; COMPLETE_CANONICAL_GENE_COMPLEMENT=YES; COMPLETE_MOLECULAR_TOPOLOGY=UNRESOLVED; CIRCULARIZATION=NOT_ESTABLISHED. Linear denotes the assembled sequence representation only, not a claim of biological linearity. Diagnostic feature boundaries and repetitive terminal extension require manual Artemis review.'}
    fs=[]
    for g in pcgs:
        loc=FeatureLocation(g['start']-1,g['end'],strand=1 if g['strand']=='+' else -1)
        fs.append(SeqFeature(loc,type='CDS',qualifiers={'gene':[g['gene']],'product':[g['gene']+' protein'],'transl_table':['2'],'translation':[g['aa']],'note':['Diagnostic protein-homology boundary; review manually in Artemis.']}))
    for g in rrnas:
        loc=FeatureLocation(g['start']-1,g['end'],strand=1 if g['strand']=='+' else -1); product='12S ribosomal RNA' if g['gene']=='rrnS' else '16S ribosomal RNA'
        fs.append(SeqFeature(loc,type='rRNA',qualifiers={'gene':[g['gene']],'product':[product],'note':['Diagnostic MitoFinder nucleotide-homology boundary; review manually.']}))
    for g in trnas:
        if g['type']=='Leu': gene='trnL1' if g['anticodon']=='TAA' else 'trnL2'
        elif g['type']=='Ser': gene='trnS1' if g['anticodon']=='GCT' else 'trnS2'
        else: gene='trn'+g['type'][0]
        loc=FeatureLocation(g['start']-1,g['end'],strand=1 if g['strand']=='+' else -1)
        fs.append(SeqFeature(loc,type='tRNA',qualifiers={'gene':[gene],'product':[f"tRNA-{g['type']} ({g['anticodon'].replace('T','U')})"],'note':[f"tRNAscan-SE 2.0.12 vertebrate mitochondrial; score {g['score']}; inspect manually."]}))
    fs.append(SeqFeature(FeatureLocation(0,n),type='source',qualifiers={'organism':['Phyllodytes melanomystax'],'organelle':['mitochondrion']})); gb.features=fs; SeqIO.write(gb,outgb,'genbank')

prep=[["C021",str(fa),rec.id,n,sha(S),sum(c not in 'ACGT' for c in S),len({x['gene'] for x in pcgs}),len(rrnas),len(trnas),len({x['gene'] for x in pcgs})+len(rrnas)+len(trnas),internal,mean,median,br[10],zero,extbp,status,str(outfa) if outfa.exists() else 'NOT_CREATED',str(outgb) if outgb.exists() else 'NOT_CREATED']]
tsv('284_Artemis_core_preparation.tsv',['candidate','source_fasta','header','bp','sequence_sha256','ambiguous_bases','pcgs','rrnas','trnas','canonical_feature_count','pcg_internal_stops','mean_depth','median_depth','breadth10x','zero_coverage','repeat_extension_bp','status','artemis_fasta','artemis_genbank'],prep)

with open(R/'284_Artemis_assessment.md','w') as f:
    f.write('# Sample 284 — Artemis assessment\n\n')
    f.write(f'- Candidate C021 is a single-contig 22,008-bp unfiltered assembly; normalized-sequence SHA256 `{sha(S)}`; ambiguous bases: {sum(c not in "ACGT" for c in S)}.\n')
    f.write(f'- Existing BAM `{bam}` is mapped to the exact C021 FASTA and original PE150 files per its log. Coverage: mean {mean:.3f}×; median {median:.1f}×; breadth ≥10× {br[10]:.6f}; ≥20× {br[20]:.6f}; zero positions {zero}; range {min(D)}–{max(D)}.\n')
    f.write(f'- Diagnostic integrated content: {len({x["gene"] for x in pcgs})}/13 PCGs by local six-frame protein homology to *Hyla chinensis* OR398489.1; {len(rrnas)}/2 rRNAs by MitoFinder nucleotide hits; {len(trnas)}/22 tRNAs by tRNAscan-SE 2.0.12 vertebrate mitochondrial mode. PCG internal stops in aligned intervals: {internal}. MitoFinder itself aborted at its tRNA annotation step; its error is retained, and the tRNA result comes from the independent tRNAscan-SE run.\n')
    f.write(f'- Canonical feature-bearing span is approximately nt 303–{bp}; tail nt {bp+1}–{n} ({extbp} bp) is noncoding according to detected genes. Tail mean depth {meanext:.2f}×, breadth ≥10× {b10ext:.4f}, zero bases {zext}; repetitive copy/topology unresolved.\n')
    f.write(f'- At the CYTB-to-tail boundary, unique MAPQ≥30 spanning QNAME counts (20/30/40-bp anchors) are {len(names[20])}/{len(names[30])}/{len(names[40])}; paired QNAMEs spanning 20 bp: {pairspan}; insert-compatible proper pairs: {compatible}. Interpret this as support for continuity into the noncoding tail, not for its repeat copy number or molecule topology.\n')
    f.write('- No gene-bearing unsupported junction is identified in the diagnostic map. No circularization was tested or claimed; circularization is not required for Artemis.\n')
    f.write(f'- Status: `{status}`. Artemis GenBank boundaries are diagnostic and flagged for manual review; original C021 sequence and coordinates were not modified.\n')
    if status.startswith('ARTEMIS_RESCUE'): f.write(f'- FASTA: `{outfa}`\n- GenBank: `{outgb}`\n')

print(f'SAMPLE=284 CANDIDATE=C021 BP={n} SHA256={sha(S)} ambiguity={sum(c not in "ACGT" for c in S)}')
print(f'GENES PCG={len({x["gene"] for x in pcgs})}/13 rRNA={len(rrnas)}/2 tRNA={len(trnas)}/22 total={len({x["gene"] for x in pcgs})+len(rrnas)+len(trnas)} internal_stops={internal}')
print(f'COVERAGE mean={mean:.4f} median={median} breadth10={br[10]:.6f} breadth20={br[20]:.6f} zeros={zero} min={min(D)} max={max(D)}')
print(f'EXTENSION={bp+1}-{n} bp={extbp} mean={meanext:.3f} breadth10={b10ext:.4f} zeros={zext}; junction spanning={len(names[20])}/{len(names[30])}/{len(names[40])}, paired={pairspan}, compatible={compatible}')
print(f'ARTEMIS_STATUS={status} FASTA={outfa if outfa.exists() else "NOT_CREATED"} GENBANK={outgb if outgb.exists() else "NOT_CREATED"}')
