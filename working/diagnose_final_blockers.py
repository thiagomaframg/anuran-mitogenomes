#!/usr/bin/env python3
"""Read-only diagnostic reconciliation for cross-audit findings."""
from pathlib import Path
import csv, hashlib, re
from collections import Counter, defaultdict
from Bio import SeqIO
from Bio.Seq import Seq
try:
    import pysam
except Exception:
    pysam = None

ROOT=Path.cwd(); REP=ROOT/'reports'; SUB=ROOT/'final_curated/submission'
def sha(b): return hashlib.sha256(b).hexdigest()
def normseq(s): return re.sub(r'\s+','',s).upper()
def seqfile(path, fmt): return normseq(str(SeqIO.read(path,fmt).seq))
def write(path, rows, fields=None):
    fields=fields or list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=fields,delimiter='\t',extrasaction='ignore'); w.writeheader(); w.writerows(rows)
def q(f,k,default=''):
    v=f.qualifiers.get(k,[default]); return v[0] if v else default
def term(s):
    if len(s)>=3 and s[-3:] in {'TAA','TAG','AGA','AGG'}: return 'COMPLETE_STOP'
    if len(s)%3==1 and s.endswith('T'): return 'VALID_INCOMPLETE_STOP_T'
    if len(s)%3==2 and s.endswith('TA'): return 'VALID_INCOMPLETE_STOP_TA'
    return 'TERMINAL_STOP_NOT_RESOLVED'
def pileup_qnames(bam_path, contig, pos0):
    if pysam is None or not Path(bam_path).exists(): return {'status':'NOT_TESTED_NO_PYSAM_OR_BAM'}
    bam=pysam.AlignmentFile(str(bam_path),'rb'); byq={}
    for col in bam.pileup(contig,pos0,pos0+1,truncate=True,stepper='all',min_base_quality=0):
        if col.reference_pos!=pos0: continue
        for pr in col.pileups:
            a=pr.alignment
            if pr.is_del or pr.is_refskip or a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_qcfail or a.is_duplicate: continue
            qpos=pr.query_position
            if qpos is None or a.mapping_quality<30 or a.query_qualities[qpos]<30: continue
            item={'base':a.query_sequence[qpos].upper(),'mapq':a.mapping_quality,'bq':a.query_qualities[qpos], 'reverse':a.is_reverse,'r1':a.is_read1,'r2':a.is_read2,'read_end_fraction':min(qpos,len(a.query_sequence)-1-qpos)/max(1,len(a.query_sequence)-1)}
            old=byq.get(a.query_name)
            if old is None or item['bq']>old['bq']: byq[a.query_name]=item
            elif item['base']!=old['base']: old['mate_conflict']=True
    bam.close()
    counts=Counter(x['base'] for x in byq.values()); strands=Counter(('reverse' if x['reverse'] else 'forward') for x in byq.values()); reads=Counter('R1' if x['r1'] else 'R2' if x['r2'] else 'other' for x in byq.values())
    return {'status':'TESTED','total_qnames':len(byq),'hq_qnames':len(byq),'A':counts['A'],'C':counts['C'],'G':counts['G'],'T':counts['T'],'other':sum(v for b,v in counts.items() if b not in 'ACGT'),'forward':strands['forward'],'reverse':strands['reverse'],'R1':reads['R1'],'R2':reads['R2'],'mate_conflicts':sum(bool(x.get('mate_conflict')) for x in byq.values()),'mean_read_end_fraction':round(sum(x['read_end_fraction'] for x in byq.values())/max(1,len(byq)),4)}

# A: sample 269 normalized sequence hashes and exact sequence comparisons.
paths={
 'PRIMARY_C010':ROOT/'pilot/Chiasmocleis gnoma/novoplasty_unfiltered_optimization/seed_A/k21Contigs_1_CO784_269_unfiltered_Seed_A_k21.fasta',
 'STANDARDIZED_C010':ROOT/'standardized_origin/sample269_C010_standardized.fasta',
 'PRECURATION_GENBANK':ROOT/'final_curated/sample269_C010_standardized_corrected_precuration.gb',
 'FINAL_FASTA':SUB/'Chiasmocleis_gnoma_sample269_mitogenome_final.fasta',
 'FINAL_GENBANK':SUB/'Chiasmocleis_gnoma_sample269_mitogenome_final.gb'}
hash_rows=[]; seqs={}
for name,p in paths.items():
    if not p.exists(): hash_rows.append({'artifact':name,'path':str(p),'exists':'NO'}); continue
    fmt='genbank' if p.suffix=='.gb' else 'fasta'; s=seqfile(p,fmt); seqs[name]=s
    rawsha=sha(p.read_bytes()); normsha=sha(s.encode())
    hash_rows.append({'artifact':name,'path':str(p),'exists':'YES','length':len(s),'file_sha256':rawsha,'normalized_sequence_sha256':normsha})
base=seqs.get('STANDARDIZED_C010','')
seqcmp=[]
for name,s in seqs.items():
    diffs=[(i+1,a,b) for i,(a,b) in enumerate(zip(base,s)) if a!=b]
    seqcmp.append({'artifact':'STANDARDIZED_C010 vs '+name,'length_a':len(base),'length_b':len(s),'substitutions_aligned_length':sum(a!=b for a,b in zip(base,s)),'insertions':max(0,len(s)-len(base)),'deletions':max(0,len(base)-len(s)),'first_difference':diffs[0] if diffs else 'NONE','identical':len(base)==len(s) and not diffs})
write(REP/'269_SHA256_provenance_reaudit.tsv',hash_rows)

# B: exact coordinate projection for original sample322 tRNA-Pro.
rawgb=ROOT/'working/322_mitofinder_C028/run2/postprocessing_recovery2/sample322_C028_gene_content_mtDNA_contig.gb'
curgb=SUB/'Thoropa_miliaris_sample322_mitogenome_final.gb'; final322=seqfile(curgb,'genbank'); orig=SeqIO.read(rawgb,'genbank')
pf=next(f for f in orig.features if f.type=='tRNA' and 'Pro' in (q(f,'gene')+q(f,'product')))
os=int(pf.location.start)+1; oe=int(pf.location.end); strand=pf.location.strand; L=len(final322); oldnt1=291
mapping=[((p-oldnt1)%L)+1 for p in range(os,oe+1)]
segments=[]; st=pr=mapping[0]
for p in mapping[1:]:
    if abs(p-pr)!=1: segments.append((st,pr)); st=p
    pr=p
segments.append((st,pr))
# order pieces in biological traversal; mapped positions above follow ascending genomic coords, reverse for minus.
bio_positions=list(reversed(mapping)) if strand==-1 else mapping
bio_segments=[]; st=pr=bio_positions[0]
for p in bio_positions[1:]:
    if abs(p-pr)!=1: bio_segments.append((st,pr)); st=p
    pr=p
bio_segments.append((st,pr))
origseq=str(pf.extract(orig.seq)).upper()
def extract_segments(seq,seg,strand):
    bits=[]
    for a,b in seg:
        x=seq[a-1:b]
        if strand==-1: x=str(Seq(x).reverse_complement())
        bits.append(x)
    return ''.join(bits)
expectedseq=extract_segments(final322,bio_segments,strand)
curr=next(f for f in SeqIO.read(curgb,'genbank').features if f.type=='tRNA' and 'Pro' in (q(f,'gene')+q(f,'product')))
currseq=str(curr.extract(SeqIO.read(curgb,'genbank').seq)).upper()
trnp_row={'sample':322,'original_start':os,'original_end':oe,'original_strand':'-' if strand==-1 else '+','original_length':len(origseq),'original_anticodon':q(pf,'anticodon','NOT_RECORDED'),'original_sequence':origseq,'standardized_expected_location':';'.join(f'{a}..{b}' for a,b in bio_segments),'expected_strand':'-' if strand==-1 else '+','expected_length':len(expectedseq),'expected_sequence':expectedseq,'expected_matches_original':expectedseq==origseq,'current_final_location':str(curr.location),'current_final_strand':'-' if curr.location.strand==-1 else '+','current_length':len(currseq),'current_sequence':currseq,'current_matches_original':currseq==origseq,'current_matches_expected':currseq==expectedseq,'classification':'TRNAP_COORDINATE_TRANSFORMATION_ERROR_CONFIRMED' if expectedseq==origseq and currseq!=origseq else 'CURRENT_TRNAP_CORRECT' if currseq==origseq else 'TRNAP_STATUS_UNRESOLVED'}
write(REP/'322_trnP_coordinate_reaudit.tsv',[trnp_row])

# C/D: IUPAC and BAM pileups at 79 sites and 269 CYTB R.
fa79=seqfile(SUB/'Sphaenorhynchus_palustris_sample79_mitogenome_final.fasta','fasta'); gb79=SeqIO.read(SUB/'Sphaenorhynchus_palustris_sample79_mitogenome_final.gb','genbank')
bam79=ROOT/'pilot/Sphaenorhynchus palustris/read_validation/C003/C003.sorted.bam'
origin79=759; L79=len(fa79); ambiguity_rows=[]
for pos,sym in [(6201,'Y'),(7231,'R'),(16477,'N'),(16478,'N')]:
    hits=[]
    for f in gb79.features:
        if any(int(p.start)<=pos-1<int(p.end) for p in f.location.parts): hits.append(f)
    f=next((f for f in hits if f.type in {'CDS','rRNA','tRNA'}),None)
    feature=(f.type+':'+(q(f,'gene') or q(f,'product'))) if f else 'noncoding'
    cod='NA'; aas='NA'; cnum='NA'
    if f and f.type=='CDS':
        ex=str(f.extract(gb79.seq)).upper(); idx=pos-1-int(f.location.start) if f.location.strand==1 else int(f.location.end)-1-(pos-1); ci=(idx//3)*3; cod=ex[ci:ci+3]; cnum=f'{idx//3+1}/{idx%3+1}'; vals={'Y':['C','T'],'R':['A','G'],'N':['A','C','G','T']}[sym]; possibilities=[]
        for b in vals:
            cc=list(cod); cc[idx%3]=b
            possibilities.append(str(Seq(''.join(cc)).translate(table=2)))
        aas='/'.join(sorted(set(possibilities)))
    # map standardized coord to original C003 coordinate
    origpos=((pos-1+origin79-1)%L79)+1
    evidence=pileup_qnames(bam79,'C003',origpos-1)
    classes={'6201':'POSSIBLY_RESOLVABLE','7231':'POSSIBLY_RESOLVABLE','16477':'INSUFFICIENT_EVIDENCE','16478':'INSUFFICIENT_EVIDENCE'}
    if evidence.get('status')=='TESTED' and evidence.get('hq_qnames',0)>=20:
        bases=[evidence.get(x,0) for x in 'ACGT']; nonzero=[b for b in bases if b]
        frac=max(nonzero,default=0)/max(1,evidence['hq_qnames'])
        if frac>=.95 and evidence.get('forward',0)>0 and evidence.get('reverse',0)>0 and evidence.get('R1',0)>0 and evidence.get('R2',0)>0: classes[str(pos)]='HIGH_CONFIDENCE_RESOLVABLE'
        elif sum(v>0 for v in bases)>1: classes[str(pos)]='GENUINE_AMBIGUITY'
    ambiguity_rows.append({'sample':79,'standardized_position':pos,'original_C003_coordinate':origpos,'symbol':sym,'feature':feature,'codon':cod,'codon_position':cnum,'possible_amino_acids':aas,'pileup_status':evidence.get('status'),'total_qnames':evidence.get('total_qnames'),'hq_qnames':evidence.get('hq_qnames'),'A':evidence.get('A'),'C':evidence.get('C'),'G':evidence.get('G'),'T':evidence.get('T'),'forward':evidence.get('forward'),'reverse':evidence.get('reverse'),'R1':evidence.get('R1'),'R2':evidence.get('R2'),'major_allele_fraction':round(max([evidence.get(x,0) for x in 'ACGT'],default=0)/max(1,evidence.get('hq_qnames',0)),4) if evidence.get('status')=='TESTED' else 'NA','classification':classes[str(pos)]})
write(REP/'79_IUPAC_read_support.tsv',ambiguity_rows)
fa269=seqfile(SUB/'Chiasmocleis_gnoma_sample269_mitogenome_final.fasta','fasta'); gb269=SeqIO.read(SUB/'Chiasmocleis_gnoma_sample269_mitogenome_final.gb','genbank'); bam269=ROOT/'pilot/Chiasmocleis gnoma/read_validation/C010/C010.sorted.bam'
# standardized nt15069 maps to primary C010 nt7635 (documented offset 9474)
e269=pileup_qnames(bam269,'C010',7635-1)
cytb=next(f for f in gb269.features if f.type=='CDS' and q(f,'gene')=='CYTB'); nts=str(cytb.extract(gb269.seq)).upper(); p=15069-1; rel=p-int(cytb.location.start) if cytb.location.strand==1 else int(cytb.location.end)-1-p; codidx=(rel//3)*3; codon=nts[codidx:codidx+3]; poss=[]
for b in 'AG':
    cc=list(codon); cc[rel%3]=b; poss.append(f'{b}:{str(Seq("".join(cc)).translate(table=2))}')
r269={'sample':269,'standardized_position':15069,'primary_C010_coordinate':7635,'reference_IUPAC':'R','feature':'CDS:CYTB','codon':codon,'codon_number':codidx//3+1,'allele_codon_amino_acids':';'.join(poss),'total_qnames':e269.get('total_qnames'),'hq_qnames':e269.get('hq_qnames'),'A':e269.get('A'),'G':e269.get('G'),'C':e269.get('C'),'T':e269.get('T'),'other':e269.get('other'),'forward':e269.get('forward'),'reverse':e269.get('reverse'),'R1':e269.get('R1'),'R2':e269.get('R2'),'A_fraction':round(e269.get('A',0)/max(1,e269.get('hq_qnames',0)),4),'mate_conflicts':e269.get('mate_conflicts'),'classification':'HIGH_CONFIDENCE_RESOLVABLE' if e269.get('hq_qnames',0)>=20 and e269.get('A',0)/max(1,e269.get('hq_qnames',0))>=.95 and e269.get('forward',0)>0 and e269.get('reverse',0)>0 and e269.get('R1',0)>0 and e269.get('R2',0)>0 and e269.get('G',0)==0 else 'NOT_HIGH_CONFIDENCE'}
write(REP/'269_R15069_read_support.tsv',[r269])

# E: terminal status only from final submitted GenBanks.
termrows=[]
samplefiles={79:'Sphaenorhynchus_palustris_sample79_mitogenome_final.gb',269:'Chiasmocleis_gnoma_sample269_mitogenome_final.gb',322:'Thoropa_miliaris_sample322_mitogenome_final.gb',341:'Dasypops_schirchi_sample341_mitogenome_final.gb',342:'Stereocyclops_incrassatus_sample342_mitogenome_final.gb',355:'Stereocyclops_histrio_sample355_mitogenome_final.gb'}
for n,name in samplefiles.items():
    rec=SeqIO.read(SUB/name,'genbank')
    for f in rec.features:
        if f.type!='CDS': continue
        nts=str(f.extract(rec.seq)).upper(); prot=str(Seq(nts).translate(table=2,to_stop=False)); status=term(nts); stop_count=prot[:-1].count('*') if prot.endswith('*') else prot.count('*')
        termrows.append({'sample':n,'gene':q(f,'gene') or q(f,'product'),'coordinates':str(f.location),'strand':'-' if f.location.strand==-1 else '+','nt_length':len(nts),'frame_nt_remainder':len(nts)%3,'start_codon':nts[:3],'terminal_nucleotides':nts[-3:],'terminal_status':status,'internal_stops':stop_count,'protein_length_excluding_stop':len(prot)-int(prot.endswith('*'))})
write(REP/'co784_final_terminal_stop_reaudit.tsv',termrows)

# Combined findings.
summary=[
 {'issue':'269_SHA256','result':'PASS_IDENTICAL_SEQUENCE' if all(x['identical'] for x in seqcmp if x['artifact'].endswith(('FINAL_FASTA','FINAL_GENBANK'))) else 'REQUIRES_REVIEW','evidence':'; '.join(f"{r['artifact']} normalized_sha256={r.get('normalized_sequence_sha256','MISSING')}" for r in hash_rows),'proposal':'EXPECTED_HASH_RECORD_ERROR if normalized sequence hashes match; preserve files'},
 {'issue':'322_tRNA-Pro','result':trnp_row['classification'],'evidence':f"original {os}-{oe}({strand}), {len(origseq)} nt; expected {trnp_row['standardized_expected_location']}({trnp_row['expected_strand']}) sequence match={trnp_row['expected_matches_original']}; final {trnp_row['current_final_location']} sequence match={trnp_row['current_matches_original']}",'proposal':'coordinates only; no nucleotide change; not applied'},
 {'issue':'79_IUPAC','result':'DIAGNOSTIC_COMPLETE','evidence':'; '.join(f"{x['standardized_position']}:{x['symbol']} {x['feature']} HQ={x['hq_qnames']} counts={x['A']}/{x['C']}/{x['G']}/{x['T']} {x['classification']}" for x in ambiguity_rows),'proposal':'none applied'},
 {'issue':'269_R15069','result':r269['classification'],'evidence':f"CYTB codon {codon}; HQ QNAMEs={r269['hq_qnames']}; A={r269['A']} G={r269['G']}; forward/reverse={r269['forward']}/{r269['reverse']}; R1/R2={r269['R1']}/{r269['R2']}",'proposal':'R>A only if separately approved; not applied'},
 {'issue':'terminal_status','result':'DIAGNOSTIC_COMPLETE','evidence':f"78 final PCGs; unresolved={sum(x['terminal_status']=='TERMINAL_STOP_NOT_RESOLVED' for x in termrows)}; internal stops={sum(x['internal_stops'] for x in termrows)}",'proposal':'documentation reconciliation only; no boundary changes'}]
write(REP/'co784_final_blocker_resolution_diagnostic.tsv',summary)
md=['# Diagnóstico dos bloqueios da auditoria transversal','', 'Somente leitura dos registros finais, originais e BAMs já existentes. Nenhuma sequência, feature ou boundary foi alterado.','', '## Hashes normalizados da 269','', '|Artefato|bp|SHA256 sequência normalizada|SHA256 arquivo|','|---|---:|---|---|']
for r in hash_rows: md.append(f"|{r['artifact']}|{r.get('length','NA')}|{r.get('normalized_sequence_sha256','MISSING')}|{r.get('file_sha256','MISSING')}|")
md+=['',f"Comparações base a base contra standardized: {seqcmp}.",'', '## tRNA-Pro da 322','',f"Origem {os}..{oe}, strand {'-' if strand==-1 else '+'}, comprimento {len(origseq)} nt, anticodon {q(pf,'anticodon','NOT_RECORDED')}. Local esperado standardized: `{trnp_row['standardized_expected_location']}` strand `{trnp_row['expected_strand']}`; sequência esperada igual à original: `{trnp_row['expected_matches_original']}`. Atual: `{trnp_row['current_final_location']}`; sequência atual igual à original: `{trnp_row['current_matches_original']}`. Conclusão: `{trnp_row['classification']}`.", '', '## IUPAC da 79','', '|Posição|Símbolo|Contexto|Codon|AA possível|HQ QNAME|A/C/G/T|Orientação +/−|R1/R2|Classificação|','|---:|---|---|---|---|---:|---|---|---|---|']
for x in ambiguity_rows: md.append(f"|{x['standardized_position']}|{x['symbol']}|{x['feature']}|{x['codon']} ({x['codon_position']})|{x['possible_amino_acids']}|{x['hq_qnames']}|{x['A']}/{x['C']}/{x['G']}/{x['T']}|{x['forward']}/{x['reverse']}|{x['R1']}/{x['R2']}|{x['classification']}|")
md+=['','## R15069 da 269','',f"CYTB codon `{codon}` (aa {codidx//3+1}); alleles: {'; '.join(poss)}. Pileup existing BAM: {r269}.",'','## Terminais dos PCGs finais','','|Sample|Complete|Incomplete T|Incomplete TA|Not resolved|Internal stops|','|---:|---:|---:|---:|---:|---:|']
for n in samplefiles:
 rr=[x for x in termrows if x['sample']==n]; c=Counter(x['terminal_status'] for x in rr); md.append(f"|{n}|{c['COMPLETE_STOP']}|{c['VALID_INCOMPLETE_STOP_T']}|{c['VALID_INCOMPLETE_STOP_TA']}|{c['TERMINAL_STOP_NOT_RESOLVED']}|{sum(x['internal_stops'] for x in rr)}|")
md+=['','## Decisão diagnóstica','','Nenhum arquivo final foi modificado. O hash histórico da 269 deve ser classificado como erro de registro se os hashes normalizados forem iguais. A tRNA-Pro da 322 requer proposta de correção apenas de coordenadas, caso a sequência calculada confirme a feature original. IUPAC com suporte convincente e R15069 foram apenas diagnosticados; não foram substituídos. Os terminais foram derivados exclusivamente das features finais atuais.']
(REP/'co784_final_blocker_resolution_assessment.md').write_text('\n'.join(md)+'\n')
print({'269_sequence_hashes':hash_rows,'269_sequence_comparisons':seqcmp,'322_tRNA_Pro':trnp_row,'79_IUPAC':ambiguity_rows,'269_R15069':r269,'terminal_counts':{n:dict(Counter(x['terminal_status'] for x in termrows if x['sample']==n)) for n in samplefiles},'reports':['269_SHA256_provenance_reaudit.tsv','322_trnP_coordinate_reaudit.tsv','79_IUPAC_read_support.tsv','269_R15069_read_support.tsv','co784_final_terminal_stop_reaudit.tsv','co784_final_blocker_resolution_diagnostic.tsv','co784_final_blocker_resolution_assessment.md']})
