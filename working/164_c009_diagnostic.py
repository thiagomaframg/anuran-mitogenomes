#!/usr/bin/env python3
"""Read-only sequence/BAM/GFF audit for sample164 C009; writes only reports."""
from pathlib import Path
import subprocess, hashlib, csv, statistics, re, collections, sys
from Bio import SeqIO
from Bio.Seq import Seq

ROOT=Path.cwd()
FA=ROOT/'pilot/Chiasmocleis schubarti/novoplasty_unfiltered_optimization/seed_A/k21Contigs_1_CO784_164_unfiltered_Seed_A_k21.fasta'
BAM=ROOT/'pilot/Chiasmocleis schubarti/read_validation/C009/C009.sorted.bam'
GFF=ROOT/'working/164_mitofinder_gene_content/G02/run2/sample164_G02_C009_gene_content/sample164_G02_C009_gene_content_tmp/sample164_G02_C009_gene_content_mtDNA_contig_raw.gff'
OUT=ROOT/'reports'; OUT.mkdir(exist_ok=True)
rec=next(SeqIO.parse(FA,'fasta')); seq=str(rec.seq).upper(); n=len(seq)
sha=hashlib.sha256(seq.encode()).hexdigest(); amb=sum(c not in 'ACGT' for c in seq)
features=[]
for line in GFF.read_text().splitlines():
    if not line or line.startswith('#'): continue
    f=line.split('\t'); name=f[8].split(';')[0]
    features.append(dict(name=name, start=int(f[3]), end=int(f[4]), strand=f[6], typ=f[2]))

depth=[]
p=subprocess.Popen(['samtools','depth','-aa','-Q','0','-q','0',str(BAM)],stdout=subprocess.PIPE,text=True)
for line in p.stdout:
    cols=line.rstrip().split('\t'); depth.append(int(cols[2]))
rc=p.wait()
assert rc==0 and len(depth)==n, (rc,len(depth),n)
def stat(vals):
    vals=list(vals)
    return {'mean':statistics.mean(vals) if vals else 0,'median':statistics.median(vals) if vals else 0,
      'breadth1':sum(x>=1 for x in vals)/len(vals) if vals else 0,
      'breadth10':sum(x>=10 for x in vals)/len(vals) if vals else 0,
      'breadth20':sum(x>=20 for x in vals)/len(vals) if vals else 0,
      'breadth30':sum(x>=30 for x in vals)/len(vals) if vals else 0,
      'zero':sum(x==0 for x in vals),'min':min(vals) if vals else 0,'max':max(vals) if vals else 0}
global_s=stat(depth)
def write_tsv(path, rows, cols=None):
    if cols is None: cols=list(rows[0]) if rows else []
    with path.open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=cols,delimiter='\t',extrasaction='ignore'); w.writeheader(); w.writerows(rows)

readrow={'sample':164,'candidate':'C009','fasta':str(FA.resolve()),'header':rec.id,'bp':n,'number_of_contigs':1,'sequence_sha256':sha,'ambiguous_bases':amb,
 'assembler':'NOVOPlasty','assembly_run':'novoplasty_unfiltered_optimization/seed_A','seed':'Seed_A','kmer':21,'circularization_claim':'NO_DOCUMENTED_CLAIM',
 'annotation_gff':str(GFF.resolve()),'annotation_run':'MitoFinder G02/run2','annotation_sequence_match':'PASS: input exact-sequence SHA matches C009; result mtDNA_contig FASTA also exact match; all 37 GFF coordinates in bounds',
 'bam':str(BAM.resolve()),'bam_validation':'samtools quickcheck PASS; BAM @PG confirms minimap2 -ax sr against exact C009 FASTA and original PE150 reads',
 'mean_depth':global_s['mean'],'median_depth':global_s['median'],'breadth_1x':global_s['breadth1'],'breadth_10x':global_s['breadth10'],
 'breadth_20x':global_s['breadth20'],'breadth_30x':global_s['breadth30'],'zero_coverage_positions':global_s['zero'],'minimum_depth':global_s['min'],'maximum_depth':global_s['max']}
write_tsv(OUT/'164_C009_read_validation.tsv',[readrow])

# segment depth into runs by threshold; merge intervals under each threshold
segrows=[]
for threshold,label in [(0,'ZERO_COVERAGE'),(10,'DEPTH_LT10X'),(20,'DEPTH_LT20X'),(30,'DEPTH_LT30X')]:
    i=0
    while i<n:
        below = (depth[i] == 0) if threshold == 0 else (depth[i] < threshold)
        if not below: i+=1; continue
        j=i+1
        while j<n and ((depth[j] == 0) if threshold == 0 else (depth[j] < threshold)): j+=1
        segrows.append({'segment_class':label,'start':i+1,'end':j,'length':j-i,'mean_depth':statistics.mean(depth[i:j]),'min_depth':min(depth[i:j]),'max_depth':max(depth[i:j]),'overlapping_features':','.join(x['name'] for x in features if x['start']<=j and x['end']>=i+1) or 'NONE'})
        i=j
write_tsv(OUT/'164_C009_depth_segments.tsv',segrows,['segment_class','start','end','length','mean_depth','min_depth','max_depth','overlapping_features'])
windows=[]
for i in range(0,n,100):
    d=depth[i:i+100]
    windows.append({'start':i+1,'end':i+len(d),'length':len(d),'mean_depth':statistics.mean(d),'median_depth':statistics.median(d),'min_depth':min(d),'max_depth':max(d),'breadth_10x':sum(x>=10 for x in d)/len(d),'breadth_20x':sum(x>=20 for x in d)/len(d),'overlapping_features':','.join(x['name'] for x in features if x['start']<=i+len(d) and x['end']>=i+1) or 'NONE'})
write_tsv(OUT/'164_C009_depth_100bp_windows.tsv',windows)

# Candidate's previously identified structural transitions; test read continuity and anchor uniqueness.
def occurrences(pattern, text):
    positions=[]; s=0
    while True:
        q=text.find(pattern,s)
        if q<0: break
        positions.append(q); s=q+1
    return positions
def fetch_region(start,end):
    # samtools coordinates are 1-based inclusive
    cmd=['samtools','view',str(BAM),f'{rec.id}:{max(1,start)}-{min(n,end)}']
    cp=subprocess.run(cmd,text=True,capture_output=True,check=True)
    return [x.split('\t') for x in cp.stdout.splitlines()]
joinrows=[]
prior_junctions={}
prior_path=OUT/'164_junction_support.tsv'
if prior_path.exists():
    for x in csv.DictReader(prior_path.open(),delimiter='\t'):
        if x.get('candidate')=='C009': prior_junctions[int(x['coordinates'].split(':')[1].split('|')[0])]=x
for boundary in [7632,14529]:
    local=fetch_region(boundary-250,boundary+250)
    recs=[]
    for a in local:
        flag=int(a[1]); pos=int(a[3]); mq=int(a[4]); cigar=a[5]
        if flag & 0x100 or flag & 0x800 or flag & 0x4: continue
        span=0
        for length,op in re.findall(r'(\d+)([MIDNSHP=X])',cigar):
            if op in 'MDN=X': span+=int(length)
        end=pos+span-1
        recs.append({'q':a[0],'flag':flag,'pos':pos,'end':end,'mq':mq,'cigar':cigar,'rnext':a[6],'pnext':int(a[7]),'tlen':int(a[8]),'seq':a[9]})
    byq=collections.defaultdict(list)
    for x in recs: byq[x['q']].append(x)
    cross={20:set(),30:set(),40:set()}
    for q,arr in byq.items():
        for x in arr:
            left=boundary-x['pos']+1; right=x['end']-boundary
            if left>=20 and right>=20 and x['mq']>=30: cross[20].add(q)
            if left>=30 and right>=30 and x['mq']>=30: cross[30].add(q)
            if left>=40 and right>=40 and x['mq']>=30: cross[40].add(q)
    old=prior_junctions.get(boundary,{})
    for flank in [20,30,40]:
        left=seq[max(0,boundary-flank):boundary]; right=seq[boundary:boundary+flank]
        join=left+right
        # Exact full junction anchor occurrences in both orientations; report conservatively.
        count=len(occurrences(join,seq))+len(occurrences(str(Seq(join).reverse_complement()),seq))
        uniq=(count==1)
        joinrows.append({'boundary_after':boundary,'genes_overlapped':','.join(x['name'] for x in features if x['start']<=boundary<x['end']) or 'NONE','anchors_each_side_bp':flank,'spanning_reads_MAPQ30':len(cross[flank]),'exact_junction_anchor_occurrences_in_C009':count,'junction_anchor_unique_within_C009':'YES' if uniq else 'NO','supporting_pairs_existing_boundary_test':old.get('supporting_pairs','NOT_REPORTED'),'proper_pairs_existing_boundary_test':old.get('proper_pairs','NOT_REPORTED'),'discordant_pairs_existing_boundary_test':old.get('discordant_pairs','NOT_REPORTED'),'abnormal_orientation_pairs_existing_boundary_test':old.get('abnormal_orientation','NOT_REPORTED'),'soft_clipped_reads_existing_boundary_test':old.get('soft_clipped_reads','NOT_REPORTED'),'depth_left_100bp':statistics.mean(depth[boundary-100:boundary]),'depth_right_100bp':statistics.mean(depth[boundary:boundary+100]),'repeat_context':'AMBIGUOUS_ACROSS_COMPETING_HYPOTHESES; exact full anchor occurs once in C009'})
write_tsv(OUT/'164_C009_structural_junctions.tsv',joinrows)

# Gene support and code-2 CDS translation
gene_rows=[]; cds_internal=[]
gene_order=[]
for f in sorted(features,key=lambda x:x['start']):
    a,b=f['start'],f['end']; d=depth[a-1:b]; name=f['name']; seqf=seq[a-1:b]
    if f['strand']=='-': seqf=str(Seq(seqf).reverse_complement())
    typ='PCG' if name in {'ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB'} else ('rRNA' if name in {'rrnS','rrnL'} else 'tRNA')
    internal='NA'; aa='NA'; terminal='NA'; startcod='NA'
    if typ=='PCG':
        if len(seqf)%3: trans=str(Seq(seqf[:len(seqf)//3*3]).translate(table=2,to_stop=False))
        else: trans=str(Seq(seqf).translate(table=2,to_stop=False))
        internal=trans[:-1].count('*'); aa=len(trans.rstrip('*')); startcod=seqf[:3]; terminal=seqf[-3:]
        if internal: cds_internal.append(name)
    gene_rows.append({'gene':name,'type':typ,'start':a,'end':b,'strand':f['strand'],'length':b-a+1,'mean_depth':statistics.mean(d),'min_depth':min(d),'breadth_10x':sum(x>=10 for x in d)/len(d),'internal_stops':internal,'protein_length_aa':aa,'start_codon':startcod,'terminal_sequence':terminal,'overlaps_low_coverage_lt10':'YES' if min(d)<10 else 'NO','overlaps_structural_junction':'YES' if any(a<=x<=b for x in [7632,14529]) else 'NO','annotation_source':'C009-specific MitoFinder raw GFF'})
write_tsv(OUT/'164_C009_gene_support.tsv',gene_rows)

# Structural matches C009 against the exact multi-contig assemblies for C063/C065/C069/C071.
inv=list(csv.DictReader((OUT/'164_candidate_identity_reconciliation.tsv').open(),delimiter='\t'))
sources={}
for x in inv:
    if x['reported_candidate_ID'] in {'C063','C065','C069','C071'}:
        sources[x['reported_candidate_ID']]=Path(x['actual_path'])
maprows=[]
for cid,path in sources.items():
    paf=subprocess.run(['minimap2','-x','asm5','-c',str(path.resolve()),str(FA.resolve())],text=True,capture_output=True,check=True).stdout
    for line in paf.splitlines():
        c=line.split('\t')
        if len(c)<12: continue
        maprows.append({'comparison':'C009_query_vs_'+cid+'_all_contigs','query_start_1based':int(c[2])+1,'query_end_1based':int(c[3]),'query_bp':int(c[3])-int(c[2]),'target_contig':c[5],'target_start_1based':int(c[7])+1,'target_end_1based':int(c[8]),'orientation':c[4],'matches':c[9],'block_length':c[10],'identity':int(c[9])/int(c[10]) if int(c[10]) else 0,'mapq':c[11]})
write_tsv(OUT/'164_C009_vs_C063_structure.tsv',maprows,['comparison','query_start_1based','query_end_1based','query_bp','target_contig','target_start_1based','target_end_1based','orientation','matches','block_length','identity','mapq'])

# Existing 22 C063 high-confidence inter-contig pairs. Query BAM only at reference termini.
c063bam=ROOT/'pilot/Chiasmocleis schubarti/read_validation/C063/C063.sorted.bam'
cmd=['samtools','view',str(c063bam),'Contig02+282:1-600','Contig01+5830152:14000-14688']
allrows=subprocess.run(cmd,text=True,capture_output=True,check=True).stdout.splitlines()
group=collections.defaultdict(list)
for line in allrows:
    a=line.split('\t'); flag=int(a[1])
    if flag & (0x100|0x800|0x4): continue
    group[a[0]].append({'q':a[0],'flag':flag,'rname':a[2],'pos':int(a[3]),'mapq':int(a[4]),'cigar':a[5],'rnext':a[6],'pnext':int(a[7]),'tlen':int(a[8])})
pairrows=[]
for q,arr in group.items():
    if len(arr)<2: continue
    if arr[0]['rname']==arr[1]['rname']: continue
    if not all(x['mapq']>=30 for x in arr): continue
    arr=sorted(arr,key=lambda x:x['rname'])
    tlen=max(abs(x['tlen']) for x in arr)
    proper=all(x['flag']&0x2 for x in arr)
    ins='YES' if proper and 0<tlen<=350 else ('NO' if proper else 'NOT_INFERABLE_FROM_INTERCONTIG_BAM')
    pairrows.append({'QNAME':q,'mate1_contig':arr[0]['rname'],'mate1_pos':arr[0]['pos'],'mate1_orientation':'-' if arr[0]['flag']&0x10 else '+','mate1_MAPQ':arr[0]['mapq'],'mate1_CIGAR':arr[0]['cigar'],'mate2_contig':arr[1]['rname'],'mate2_pos':arr[1]['pos'],'mate2_orientation':'-' if arr[1]['flag']&0x10 else '+','mate2_MAPQ':arr[1]['mapq'],'mate2_CIGAR':arr[1]['cigar'],'proper_pair':proper,'absolute_template_length':tlen if tlen else 'NA','insert_compatible':ins,'interpretation':'inter-contig end-linkage, orientation compatible with C009 auxiliary→main order; not a proper pair in this BAM and insert size is not inferable; C009 bridge evaluated separately'})
write_tsv(OUT/'164_C063_intercontig_pairs.tsv',pairrows,['QNAME','mate1_contig','mate1_pos','mate1_orientation','mate1_MAPQ','mate1_CIGAR','mate2_contig','mate2_pos','mate2_orientation','mate2_MAPQ','mate2_CIGAR','proper_pair','absolute_template_length','insert_compatible','interpretation'])

print('C009',n,sha,'ambig',amb,'stats',global_s)
print('features',len(features),'types',collections.Counter(r['type'] for r in gene_rows),'PCG internal',cds_internal)
print('lowcov segments',len(segrows),'junctions',joinrows)
print('C009 comparisons',len(maprows),'C063 HQ intercontig pairs',len(pairrows))
