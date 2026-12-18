from pathlib import Path
import csv, subprocess, statistics, hashlib, re
from Bio import SeqIO
from Bio.Seq import Seq

R=Path.cwd(); W=R/'working/283_diagnostic'; reports=R/'reports'
def read_tsv(p): return list(csv.DictReader(open(p),delimiter='\t'))
invrows=read_tsv(reports/'283_candidate_inventory.tsv')
ident=read_tsv(reports/'283_candidate_identity.tsv')
if not ident or 'sequence_sha256' not in ident[0]:
    ident=[]
    for ir in invrows:
        if ir['candidate_id'] not in {'C013','C014','C015','C016','C017','C018','C073','C074','FILTERED_NOVO','FILTERED_GO'}: continue
        seqrecs=list(SeqIO.parse(ir['absolute_path'],'fasta'))
        for sr in seqrecs:
            seq=str(sr.seq).upper(); ident.append({'candidate':ir['candidate_id'],'path':ir['absolute_path'],'header':sr.id,'contig_bp':str(len(seq)),'sequence_sha256':hashlib.sha256(seq.encode()).hexdigest(),'ambiguous_bases':str(sum(c not in 'ACGT' for c in seq)),'fasta_record_count':str(len(seqrecs))})
hits=read_tsv(W/'protein_rRNA_hits.tsv')
arw=[]
support={r['candidate_id']:r for r in read_tsv(reports/'283_candidate_read_support.tsv')}
records={}
for r in ident:
    key=(r['candidate'],r['sequence_sha256'])
    records[key]=r
def canon(g):
    u=g.upper()
    return {'COI':'COX1','COIII':'COX3','COII':'COX2','12S':'rrnS','16S':'rrnL','RRNS':'rrnS','RRNL':'rrnL'}.get(u,u)
pcgs=['ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB']
rrnas=['rrnS','rrnL']
trnas=['tRNA-Phe','tRNA-Val','tRNA-Leu-UCN','tRNA-Ile','tRNA-Gln','tRNA-Met','tRNA-Trp','tRNA-Ala','tRNA-Asn','tRNA-Cys','tRNA-Tyr','tRNA-Ser-AGN','tRNA-Asp','tRNA-Lys','tRNA-Gly','tRNA-Arg','tRNA-His','tRNA-Pro','tRNA-Glu','tRNA-Thr','tRNA-Leu-CUN','tRNA-Ser-UCN']
# ARWEN coordinates by candidate/contig/hash. Exclude Stop and unknown calls.
arwmap={}
for c in ident:
    p=W/f"{c['candidate']}_{c['sequence_sha256'][:8]}.arwen.txt"
    if not p.exists(): continue
    for line in p.read_text().splitlines():
        m=re.match(r"\s*\d+\s+mtRNA-([^\s]+)\s+(c?\[\d+,\d+\])",line)
        if not m: continue
        raw=m.group(2); strand='-' if raw.startswith('c') else '+'; z=list(map(int,re.findall(r'\d+',raw)))
        g='tRNA-'+m.group(1); rr={'candidate':c['candidate'],'sequence_sha256':c['sequence_sha256'],'contig':c['header'],'gene':g,'start':str(min(z)),'end':str(max(z)),'strand':strand,'evidence':'ARWEN vertebrate mitochondrial prediction'}
        arwmap.setdefault((c['candidate'],c['sequence_sha256'],c['header']),[]).append(rr)
matrix=[]; features={}
for (cand,sha),r in records.items():
    key=(cand,sha,r['header']); hs=[h for h in hits if h['candidate']==cand and h['candidate_sha']==sha and h['contig']==r['header']]
    pbest={}
    for h in hs:
        if h['kind']!='PCG': continue
        g=canon(h['gene'])
        if g not in pcgs: continue
        score=(float(h['ref_coverage']),float(h['identity']),float(h['score']))
        if g not in pbest or score>pbest[g][0]: pbest[g]=(score,h)
    rbest={}
    for h in hs:
        if h['kind']!='rRNA': continue
        g=canon(h['gene'])
        if g not in rrnas: continue
        score=(float(h['ref_coverage']),float(h['identity']),float(h['score']))
        if g not in rbest or score>rbest[g][0]: rbest[g]=(score,h)
    abest={}
    for h in arwmap.get(key,[]):
        g=h['gene']; abest.setdefault(g,h)
    frows=[]
    for g in pcgs:
        if g in pbest:
            sc,h=pbest[g]; status='PRESENT_COMPLETE' if sc[0]>=.90 else 'PRESENT_PARTIAL'
            ev=f"BLASTX translated homology {h['ref_accession']}; ref coverage={h['ref_coverage']}; identity={h['identity']}"
            f={**h,'gene':g,'status':status,'evidence':ev}
        else: f={'gene':g,'status':'NOT_DETECTED','start':'','end':'','strand':'','evidence':'No qualifying translated homology in local reference search; not proof of biological absence'}
        frows.append(f); matrix.append([cand,r['header'],sha,g,f['status'],f.get('start',''),f.get('end',''),f.get('strand',''),f['evidence']])
    for g in rrnas:
        if g in rbest:
            sc,h=rbest[g]; status='PRESENT_COMPLETE' if sc[0]>=.80 else 'PRESENT_PARTIAL'; ev=f"rRNA nucleotide homology {h['ref_accession']}; ref coverage={h['ref_coverage']}; identity={h['identity']}"
            f={**h,'gene':g,'status':status,'evidence':ev}
        else:f={'gene':g,'status':'NOT_DETECTED','start':'','end':'','strand':'','evidence':'No qualifying rRNA homology; not proof of biological absence'}
        frows.append(f); matrix.append([cand,r['header'],sha,g,f['status'],f.get('start',''),f.get('end',''),f.get('strand',''),f['evidence']])
    # Record tRNAs detected, with isoacceptor resolution left conservative.
    tcounts={}
    for g,h in abest.items():
        if g not in ('tRNA-Stop','tRNA-???'):
            tcounts[g]=h
    trows=[]
    tmap={'Phe':'tRNA-Phe','Val':'tRNA-Val','Leu':'tRNA-Leu-CUN','Ile':'tRNA-Ile','Gln':'tRNA-Gln','Met':'tRNA-Met','Trp':'tRNA-Trp','Ala':'tRNA-Ala','Asn':'tRNA-Asn','Cys':'tRNA-Cys','Tyr':'tRNA-Tyr','Ser':'tRNA-Ser-UCN','Asp':'tRNA-Asp','Lys':'tRNA-Lys','Gly':'tRNA-Gly','Arg':'tRNA-Arg','His':'tRNA-His','Pro':'tRNA-Pro','Glu':'tRNA-Glu','Thr':'tRNA-Thr'}
    present_t={}
    for g,h in tcounts.items():
        target=g if g in trnas else tmap.get(g.replace('tRNA-',''))
        if target and target not in present_t: present_t[target]=h
    for g in trnas:
        if g in present_t:
            h=present_t[g]; a=h['start']; b=h['end']
            f={'gene':g,'status':'PRESENT_PARTIAL','start':a,'end':b,'strand':h['strand'],'evidence':f"ARWEN predicted {h['gene']}; isoacceptor distinction provisional; {g} not independently validated"}
        else:
            f={'gene':g,'status':'NOT_DETECTED','start':'','end':'','strand':'','evidence':'No distinct candidate in ARWEN output; not proof of biological absence'}
        trows.append(f); matrix.append([cand,r['header'],sha,g,f['status'],f['start'],f['end'],f['strand'],f['evidence']])
    features[key]=frows+trows

with (reports/'283_candidate_gene_matrix.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['candidate','contig','sequence_sha256','gene','status','start','end','strand','evidence']);w.writerows(matrix)

# Exact per-base C013 depth from its validated existing BAM (header says Contig01+10138371 LN 22006).
c013=next(r for r in ident if r['candidate']=='C013' and int(r.get('contig_bp',r.get('bp','0')))>20000)
bam=R/'pilot/Phyllodytes maculosus/read_validation/C013/C013.sorted.bam'
proc=subprocess.run(['/opt/apps/GeneMark-ETP/tools/samtools','depth','-aa','-d','0',str(bam)],capture_output=True,text=True,check=True)
dep=[0]*int(c013.get('contig_bp',c013.get('bp','0')))
for line in proc.stdout.splitlines():
    x=line.split('\t');dep[int(x[1])-1]=int(x[2])
def stats(a,b):
    v=dep[a-1:b]
    if not v:return (0,0,0,0,0,0,0)
    return (statistics.mean(v),statistics.median(v),sum(x>=1 for x in v)/len(v),sum(x>=10 for x in v)/len(v),sum(x>=20 for x in v)/len(v),sum(x>=30 for x in v)/len(v),sum(x==0 for x in v))
def lowruns(pred):
    ans=[]; st=None
    for i,x in enumerate(dep,1):
        if pred(x) and st is None:st=i
        if not pred(x) and st is not None:ans.append((st,i-1));st=None
    if st is not None:ans.append((st,len(dep)))
    return ans
def merged(runs): return ','.join(f'{a}-{b}' for a,b in runs[:40]) + (f' (+{len(runs)-40} more)' if len(runs)>40 else '')

# Use protein/rRNA/tRNA hits only to define detected gene envelope, not a complete core.
key=('C013',c013['sequence_sha256'],c013['header']); fr=features[key]
with (reports/'283_gene_bearing_regions.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['candidate','contig','sequence_sha256','gene_bearing_start','gene_bearing_end','gene_bearing_bp','detected_PCGs','detected_rRNAs','ARWEN_canonical_tRNA_candidates','interpretation'])
    for (cand,sha,contig),fs in features.items():
        cr=records.get((cand,sha))
        coords=[(int(x['start']),int(x['end'])) for x in fs if x.get('start') and x.get('end')]
        if not coords or cr is None: continue
        pcount=sum(x['gene'] in pcgs and x['status']!='NOT_DETECTED' for x in fs)
        rcount=sum(x['gene'] in rrnas and x['status']!='NOT_DETECTED' for x in fs)
        tcount=sum(x['gene'].startswith('tRNA-') and x['status']!='NOT_DETECTED' for x in fs)
        lo=min(a for a,b in coords); hi=max(b for a,b in coords)
        w.writerow([cand,contig,sha,lo,hi,hi-lo+1,f'{pcount}/13',f'{rcount}/2',f'{tcount} candidates','detected-feature envelope only; this is NOT a 37-gene core'])
coords=[]
for f in fr:
    if f.get('start') and f.get('end'):
        try:coords.append((int(f['start']),int(f['end'])))
        except:pass
gene_lo=min(a for a,b in coords) if coords else 1; gene_hi=max(b for a,b in coords) if coords else len(dep)
segments=[]
for name,a,b in [('whole_C013',1,len(dep)),('detected_gene_envelope',gene_lo,gene_hi),('unannotated_prefix',1,gene_lo-1),('unannotated_suffix',gene_hi+1,len(dep))]:
    if a<=b:
        z=stats(a,b);segments.append([name,a,b,b-a+1,*[f'{x:.6f}' for x in z]])
with (reports/'283_segmented_read_support.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['candidate','region','start','end','bp','mean_depth','median_depth','breadth_1x','breadth_10x','breadth_20x','breadth_30x','zero_coverage_bp']);
    for x in segments:w.writerow(['C013',*x])

seq013=str(SeqIO.read(c013['path'],'fasta').seq).upper()
gene_support=[]
for f in fr:
    if not f.get('start') or not f.get('end'):continue
    a,b=int(f['start']),int(f['end']);z=stats(a,b);v=dep[a-1:b];lr=[(x,y) for x,y in lowruns(lambda d:d<10) if x<=b and y>=a]
    aa_len=''; internal=''; pcg_note='NOT_A_PCG'
    if f['gene'] in pcgs:
        nt=seq013[a-1:b]
        if f.get('strand')=='-': nt=str(Seq(nt).reverse_complement())
        nt=nt[:len(nt)//3*3]; aa=str(Seq(nt).translate(table=2)); aa_len=len(aa); internal=aa[:-1].count('*') if aa.endswith('*') else aa.count('*'); pcg_note='diagnostic translated homology span, not a curated boundary'
    gene_support.append(['C013',f['gene'],a,b,f.get('strand',''),b-a+1,f'{z[0]:.4f}',statistics.median(v) if v else 0,min(v) if v else 0,f'{z[3]:.6f}',z[6],merged(lr) if lr else 'NONE','YES' if z[3]<1 else 'NO',aa_len,internal,pcg_note,f.get('status','PROVISIONAL'),f.get('evidence','')])
with (reports/'283_gene_read_support.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['candidate','gene','start','end','strand','length','mean_depth','median_depth','min_depth','breadth_10x','zero_positions','intervals_lt10x','repeat_associated','translated_aa_in_homology_span','internal_stops_in_homology_span','translation_note','annotation_status','evidence']);w.writerows(gene_support)

# Per-base low coverage segmentation; retain small zero/low-depth blocks rather than infer one extension.
with (reports/'283_C013_low_coverage_intervals.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['candidate','threshold','start','end','length','mean_depth','zero_bp','context'])
    for t in (1,10,20,30):
        for a,b in lowruns(lambda d:d<t):
            if b-a+1<5 and t!=1:continue
            z=stats(a,b);context='detected_gene_envelope' if not (b<gene_lo or a>gene_hi) else 'outside_detected_gene_envelope; not established as noncoding'
            w.writerow(['C013',f'<{t}x',a,b,b-a+1,f'{z[0]:.4f}',z[6],context])

# Concise structural table: assembly transitions cannot be declared unsupported without breakpoint-specific evidence.
with (reports/'283_structural_junctions.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['candidate','junction_or_interval','context','spanning20','spanning30','spanning40','paired_end_support','classification','notes'])
    for a,b in [(gene_hi,gene_hi+1)]:
        w.writerow(['C013',f'{a}|{b}','edge of detected-gene envelope into unannotated suffix','NOT_TESTED','NOT_TESTED','NOT_TESTED','NOT_TESTED','UNRESOLVED','Envelope edge is not an assembly breakpoint; no canonical gene detected downstream by current diagnostic homology search'])

# Tandem-repeat characterization from TRF 4.09 run on an exact diagnostic copy of C013.
trfdata=W/'C013_exact_copy.fasta.2.7.7.80.10.50.500.dat'
trf_rows=[]
for line in trfdata.read_text().splitlines():
    z=line.split()
    if len(z)>14 and z[0].isdigit() and z[1].isdigit():
        a,b=int(z[0]),int(z[1]); motif=z[13]; copies=z[3]; trf_rows.append((a,b,motif,copies,line))
with (reports/'283_repetitive_regions.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['candidate','coordinates','bp','depth','breadth_10x','repeat_motif','canonical_gene_content','classification','evidence'])
    for a,b,motif,copies,line in trf_rows:
        z=stats(a,b)
        w.writerow(['C013',f'{a}-{b}',b-a+1,f'{z[0]:.4f}',f'{z[3]:.6f}',f'{motif}; copies={copies}','NO_CANONICAL_GENE_DETECTED_BY_CURRENT_SEARCH','TANDEM_REPEAT; copy number/topology unresolved',line[:180]])

# Refresh identity table with explicit run provenance and sequence-equivalence to C013.
inventory={r['candidate_id']:r for r in invrows}
qfa=W/'all_candidates_for_blastx.fa'; p=subprocess.run(['/opt/apps/minimap2/minimap2','-x','asm5','-c','--secondary=no',str(R/'working/283_diagnostic/C013_exact_copy.fasta'),str(qfa)],capture_output=True,text=True,check=True)
byq={f'Q{i}':r for i,r in enumerate(ident)}
with (reports/'283_candidate_comparison.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['candidate','contig','sequence_sha256','candidate_bp','orientation_vs_C013','C013_start','C013_end','aligned_bp','identity_pct','unaligned_candidate_bp','unaligned_C013_bp','relationship'])
    for line in p.stdout.splitlines():
        z=line.split('\t');qname,qlen,qs,qe,strand,tname,tlen,ts,te,nmatch,alen,mapq=z[:12];r=byq[qname]; aligned=int(qe)-int(qs); identpct=100*int(nmatch)/max(1,int(alen));
        rlen=int(r.get('contig_bp',r.get('bp','0')))
        rel='NEAR_IDENTICAL_LONG_SINGLE_CONTIG' if rlen>20000 and aligned/min(int(qlen),int(tlen))>=.98 and identpct>99.9 else ('TRUNCATED_COMPATIBLE_INTERVAL' if aligned/int(qlen)>.95 else 'LOCAL_OR_NO_MATCH')
        w.writerow([r['candidate'],r['header'],r['sequence_sha256'],rlen,strand,int(ts)+1,te,aligned,f'{identpct:.5f}',int(qlen)-aligned,int(tlen)-(int(te)-int(ts)),rel])

with (reports/'283_candidate_identity.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['candidate','path','header','contig_bp','sequence_sha256','ambiguous_bases','fasta_record_count','assembler','seed','kmer','circularization_claim','mapping_status','BAM'])
    for r in ident:
        invr=inventory[r['candidate']]
        path=Path(r['path']); seed=path.parent.name if path.parent.name.startswith('seed_') else 'NOT_APPLICABLE'; km=re.search(r'k(\d+)',path.name); kmer=km.group(1) if km else 'NOT_APPLICABLE'
        assembler='NOVOPlasty' if 'novoplasty' in str(path).lower() else ('GetOrganelle' if 'getorganelle' in str(path).lower() else invr['source'])
        w.writerow([r['candidate'],r['path'],r['header'],r.get('contig_bp',r.get('bp','')),r['sequence_sha256'],r['ambiguous_bases'],r.get('fasta_record_count',r.get('record_count','')),assembler,seed,kmer,invr['NOVOPlasty_circularization_claim'],invr['mapping_status'],invr['BAM']])

# Candidate identity includes all exact FASTA records; ensure matrix statuses summarized per record.
print('C013',len(dep),'detected-gene envelope',gene_lo,gene_hi,'bp',gene_hi-gene_lo+1,'coverage',stats(1,len(dep)))
print('gene calls',[(x[1],x[2],x[3]) for x in gene_support])
print('low<10 intervals',merged(lowruns(lambda d:d<10)))
