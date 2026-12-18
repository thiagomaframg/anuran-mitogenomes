from pathlib import Path
import csv, hashlib, re, subprocess
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner, substitution_matrices

ROOT=Path.cwd()
inv=ROOT/'reports/283_candidate_inventory.tsv'
outdir=ROOT/'working/283_diagnostic'
outdir.mkdir(exist_ok=True, parents=True)
rows=list(csv.DictReader(inv.open(),delimiter='\t'))
want={'C013','C014','C015','C016','C017','C018','C073','C074','FILTERED_NOVO','FILTERED_GO'}
records=[]
for row in rows:
    if row['candidate_id'] not in want: continue
    for i,r in enumerate(SeqIO.parse(row['absolute_path'],'fasta'),1):
        seq=str(r.seq).upper()
        records.append(dict(candidate=row['candidate_id'],path=row['absolute_path'],header=r.id,desc=r.description,seq=seq,
            sha=hashlib.sha256(seq.encode()).hexdigest(),bp=len(seq),amb=sum(c not in 'ACGT' for c in seq),nrec=sum(1 for _ in SeqIO.parse(row['absolute_path'],'fasta'))))

# Reference canonical PCG/rRNA sequences from local complete mitogenomes.
refs=[]
for gb in [ROOT/'references/co784_mitofinder/MG020774.1.gb',ROOT/'references/co784_mitofinder/OR398489.1.gb',ROOT/'references/co784_mitofinder/NC_045110.1.gb',ROOT/'references/co784_mitofinder/OR416187.1.gb']:
    if not gb.exists(): continue
    rec=SeqIO.read(gb,'genbank')
    for f in rec.features:
        if f.type not in ('CDS','rRNA'): continue
        gene=f.qualifiers.get('gene',[''])[0]
        product=f.qualifiers.get('product',[''])[0]
        if f.type=='CDS' and 'translation' in f.qualifiers:
            prot=f.qualifiers['translation'][0].replace('*','')
            if gene: refs.append(dict(species=rec.annotations.get('organism',gb.stem),accession=rec.id,gene=gene,kind='CDS',seq=prot,path=str(gb)))
        elif f.type=='rRNA':
            g=gene or ('rrnS' if '12S' in product or 'small' in product.lower() else 'rrnL')
            refs.append(dict(species=rec.annotations.get('organism',gb.stem),accession=rec.id,gene=g,kind='rRNA',seq=str(f.extract(rec.seq)).upper(),path=str(gb)))

matrix=substitution_matrices.load('BLOSUM62')
pa=PairwiseAligner(); pa.mode='local'; pa.substitution_matrix=matrix; pa.open_gap_score=-10; pa.extend_gap_score=-0.5
na=PairwiseAligner(); na.mode='local'; na.match_score=2; na.mismatch_score=-3; na.open_gap_score=-5; na.extend_gap_score=-1
hits=[]
def canonical(g):
    x=g.upper().replace('COI','COX1').replace('COI','COX1').replace('COII','COX2').replace('COIII','COX3')
    x=x.replace('12S','rrnS').replace('16S','rrnL')
    return x
seqmap={f"Q{i}":c for i,c in enumerate(records)}
refmap={}
for i,r in enumerate([x for x in refs if x['kind']=='CDS']): refmap[f"S{i}"]=r
qfa=outdir/'all_candidates_for_blastx.fa'; sfa=outdir/'reference_pcg_proteins.fa'
SeqIO.write([SeqIO.SeqRecord(Seq(c['seq']),id=f"Q{i}",description='') for i,c in enumerate(records)],qfa,'fasta')
SeqIO.write([SeqIO.SeqRecord(Seq(r['seq']),id=f"S{i}",description='') for i,r in enumerate(refmap.values())],sfa,'fasta')
blast=subprocess.run(['blastx','-query',str(qfa),'-subject',str(sfa),'-query_gencode','2','-evalue','1e-8','-max_hsps','20','-outfmt','6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qframe'],capture_output=True,text=True,check=True)
seen=set()
for line in blast.stdout.splitlines():
    qid,sid,pid,alen,qs,qe,ss,se,ev,score,qframe=line.split('\t'); q=seqmap[qid]; r=refmap[sid]
    cov=(int(se)-int(ss)+1)/max(1,len(r['seq']))
    if cov<0.22 or float(pid)<20: continue
    strand='+' if int(qframe)>0 else '-'; start,end=sorted([int(qs),int(qe)])
    key=(qid,r['gene'],start,end,strand)
    if key in seen: continue
    seen.add(key)
    hits.append(dict(candidate=q['candidate'],contig=q['header'],candidate_sha=q['sha'],gene=r['gene'],ref_species=r['species'],ref_accession=r['accession'],start=start,end=end,strand=strand,frame=qframe,aa='',identity=f"{float(pid)/100:.4f}",ref_coverage=f"{cov:.4f}",score=score,kind='PCG'))
for c in records:
    for r in [x for x in refs if x['kind']=='rRNA']:
        aln=na.align(r['seq'],c['seq'])[0]
        if aln.score<80: continue
        blocks=aln.aligned; rlen=sum(b[1]-b[0] for b in blocks[0]); ident=0; n=0
        for (a,b),(x,y) in zip(blocks[0],blocks[1]):
            k=min(b-a,y-x); ident+=sum(r['seq'][a+j]==c['seq'][x+j] for j in range(k)); n+=k
        hits.append(dict(candidate=c['candidate'],contig=c['header'],candidate_sha=c['sha'],gene=r['gene'],ref_species=r['species'],ref_accession=r['accession'],start=blocks[1][0][0]+1,end=blocks[1][-1][1],strand='+',frame='',aa='',identity=f"{ident/max(1,n):.4f}",ref_coverage=f"{rlen/max(1,len(r['seq'])):.4f}",score=f"{aln.score:.1f}",kind='rRNA'))

with (ROOT/'reports/283_candidate_identity.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['candidate','path','header','bp','sequence_sha256','ambiguous_bases','record_count','assembler_seed_kmer','circularization_claim'])
    for c in records:
        row=next(x for x in rows if x['candidate_id']==c['candidate'])
        w.writerow([c['candidate'],c['path'],c['header'],c['bp'],c['sha'],c['amb'],c['nrec'],f"{row['source']}|{row['seed']}|{row['kmer']}",row['NOVOPlasty_circularization_claim']])

with (outdir/'protein_rRNA_hits.tsv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(hits[0]) if hits else ['candidate'],delimiter='\t'); w.writeheader(); w.writerows(hits)

# Run ARWEN on all candidate contigs separately and parse locations and isotypes.
arwen=[]
for c in records:
    fa=outdir/f"{c['candidate']}_{c['sha'][:8]}.fa"
    fa.write_text(f">{c['candidate']}|{c['header']}\n{c['seq']}\n")
    p=subprocess.run(['/home/thiagomafra/bin/arwen','-gcvert','-w','-j','-seq',str(fa)],capture_output=True,text=True)
    (outdir/f"{c['candidate']}_{c['sha'][:8]}.arwen.txt").write_text(p.stdout+'\n'+p.stderr)
    for line in p.stdout.splitlines():
        m=re.match(r"\s*\d+\s+mtRNA-([^\s]+)\s+(c?\[\d+,\d+\])",line)
        if m:
            loc=m.group(2); strand='-' if loc.startswith('c') else '+'; a,b=map(int,re.findall(r'\d+',loc))
            arwen.append(dict(candidate=c['candidate'],contig=c['header'],candidate_sha=c['sha'],gene=m.group(1),start=min(a,b),end=max(a,b),strand=strand,raw_location=loc))
with (ROOT/'reports/283_candidate_gene_matrix.tsv').open('w') as f:
    genes=[f for f in ['ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB','rrnS','rrnL']]
    canonical=genes+['tRNA-'+x for x in ['Phe','Val','Leu','Ile','Gln','Met','Trp','Ala','Asn','Cys','Tyr','Ser','Asp','Lys','Gly','Arg','His','Pro','Glu','Thr']]+['tRNA-Ser2','tRNA-Leu2']
    w=csv.writer(f,delimiter='\t'); w.writerow(['candidate','contig','sequence_sha256','gene','status','coordinates','strand','evidence'])
    for c in records:
        ch=[h for h in hits if h['candidate']==c['candidate'] and h['contig']==c['header']]
        ah=[h for h in arwen if h['candidate']==c['candidate'] and h['contig']==c['header']]
        # Output observed calls; no absence is inferred from failed detector.
        for h in ch:
            w.writerow([c['candidate'],c['header'],c['sha'],h['gene'],'PRESENT_PARTIAL_OR_COMPLETE',f"{h['start']}..{h['end']}",h['strand'],f"translated homology {h['ref_species']} {h['identity']} identity/{h['ref_coverage']} ref coverage"])
        for h in ah:
            w.writerow([c['candidate'],c['header'],c['sha'],'tRNA-'+h['gene'],'PRESENT_PROVISIONAL',f"{h['start']}..{h['end']}",h['strand'],'ARWEN vertebrate mitochondrial'])

with (ROOT/'reports/283_gene_bearing_regions.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['candidate','contig','sequence_sha256','gene_bearing_start','gene_bearing_end','gene_bearing_bp','evidence_note'])
    for c in records:
        hh=[h for h in hits if h['candidate']==c['candidate'] and h['contig']==c['header']]+[h for h in arwen if h['candidate']==c['candidate'] and h['contig']==c['header']]
        if hh:
            st=min(int(h['start']) for h in hh); en=max(int(h['end']) for h in hh)
            w.writerow([c['candidate'],c['header'],c['sha'],st,en,en-st+1,'minimum span of detected protein/rRNA homology and ARWEN tRNAs; not a selected/truncated core'])

print(f"records={len(records)} refs={len(refs)} hits={len(hits)} ARWEN_calls={len(arwen)}")
for c in records:
    hs=[h for h in hits if h['candidate']==c['candidate'] and h['contig']==c['header']]
    ars=[h for h in arwen if h['candidate']==c['candidate'] and h['contig']==c['header']]
    print(c['candidate'],c['header'],c['bp'],c['sha'][:12],len(hs),len(ars),sorted(set(h['gene'] for h in hs)))
