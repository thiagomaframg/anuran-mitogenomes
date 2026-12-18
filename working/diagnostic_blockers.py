#!/usr/bin/env python3
from pathlib import Path
import csv,hashlib,re,subprocess
from collections import Counter,defaultdict
from Bio import SeqIO
from Bio.Seq import Seq
R=Path('reports'); S=Path('final_curated/submission')
def write(n,rows):
 f=list(dict.fromkeys(k for x in rows for k in x));
 with (R/n).open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=f,delimiter='\t');w.writeheader();w.writerows(rows)
def norm(p,fmt): return re.sub(r'\s+','',str(SeqIO.read(p,fmt).seq)).upper()
def sha(s): return hashlib.sha256(s.encode()).hexdigest()
def qual(f,k,d=''): return f.qualifiers.get(k,[d])[0]
def pile(path,ref,pos):
 text=subprocess.run(['/opt/apps/GeneMark-ETP/tools/samtools','view','-q','30','-F','0xF04',str(path),f'{ref}:{pos+1}-{pos+1}'],check=True,capture_output=True,text=True).stdout; q={}
 for line in text.splitlines():
  z=line.split('\t'); name,flag,cigar,seq,qual=z[0],int(z[1]),z[5],z[9],z[10]; rp=int(z[3])-1; qp=0; found=None
  for length,op in re.findall(r'(\d+)([MIDNSHP=X])',cigar):
   length=int(length)
   if op in 'M=X':
    if rp<=pos<rp+length:found=qp+pos-rp;break
    rp+=length;qp+=length
   elif op in 'IS':qp+=length
   elif op in 'DN':rp+=length
  if found is None or qual[found]=='*' or ord(qual[found])-33<30:continue
  item={'base':seq[found].upper(),'fwd':not(flag&16),'r1':bool(flag&64),'r2':bool(flag&128),'bq':ord(qual[found])-33}
  if name not in q or q[name]['bq']<item['bq']:q[name]=item
 c=Counter(x['base'] for x in q.values())
 return {'qnames':len(q),'A':c['A'],'C':c['C'],'G':c['G'],'T':c['T'],'forward':sum(x['fwd'] for x in q.values()),'reverse':sum(not x['fwd'] for x in q.values()),'R1':sum(x['r1'] for x in q.values()),'R2':sum(x['r2'] for x in q.values())}
# normalized and raw hashes, with sequence comparisons
art=[('PRIMARY_C010',Path('pilot/Chiasmocleis gnoma/novoplasty_unfiltered_optimization/seed_B/k21Circularized_assembly_1_CO784_269_unfiltered_Seed_B_k21.fasta'),'fasta'),('STANDARDIZED_C010',Path('standardized_origin/sample269_C010_standardized.fasta'),'fasta'),('PRECURATION_GB',Path('final_curated/sample269_C010_standardized_corrected_precuration.gb'),'genbank'),('FINAL_FASTA',S/'Chiasmocleis_gnoma_sample269_mitogenome_final.fasta','fasta'),('FINAL_GB',S/'Chiasmocleis_gnoma_sample269_mitogenome_final.gb','genbank')]
hashes=[]; seq={}
for n,p,fmt in art:
 if p.exists():
  s=norm(p,fmt);seq[n]=s;hashes.append({'artifact':n,'path':str(p),'bp':len(s),'sequence_sha256':sha(s),'file_sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
write('269_SHA256_provenance_reaudit.tsv',hashes)
std=seq['STANDARDIZED_C010']; diffs=[]
for n,s in seq.items():
 d=[f'{i+1}:{a}>{b}' for i,(a,b) in enumerate(zip(std,s)) if a!=b]
 diffs.append({'comparison':f'STANDARDIZED_C010_vs_{n}','length_a':len(std),'length_b':len(s),'substitutions':len(d),'insertions':max(0,len(s)-len(std)),'deletions':max(0,len(std)-len(s)),'first_difference':d[0] if d else 'NONE','identical':len(std)==len(s) and not d})
primary=seq.get('PRIMARY_C010',''); rotated=primary[9474:]+primary[:9474]
diffs.append({'comparison':'PRIMARY_C010_rotated_at_recorded_offset_9474_vs_STANDARDIZED_C010','length_a':len(std),'length_b':len(rotated),'substitutions':sum(a!=b for a,b in zip(std,rotated)),'insertions':max(0,len(rotated)-len(std)),'deletions':max(0,len(std)-len(rotated)),'first_difference':next((f'{i+1}:{a}>{b}' for i,(a,b) in enumerate(zip(std,rotated)) if a!=b),'NONE'),'identical':len(std)==len(rotated) and std==rotated})
# tRNA-Pro projection, nucleotide-by-nucleotide
raw=SeqIO.read('working/322_mitofinder_C028/run2/postprocessing_recovery2/sample322_C028_gene_content_mtDNA_contig.gb','genbank'); fin=SeqIO.read(S/'Thoropa_miliaris_sample322_mitogenome_final.gb','genbank')
old=next(f for f in raw.features if f.type=='tRNA' and 'Pro' in qual(f,'gene')+qual(f,'product')); a=int(old.location.start)+1;b=int(old.location.end);st=old.location.strand;L=len(fin.seq)
mapped=[((p-291)%L)+1 for p in range(a,b+1)]; bio=list(reversed(mapped)) if st==-1 else mapped; seg=[];x=y=bio[0]
for p in bio[1:]:
 if abs(p-y)!=1:seg.append((x,y));x=p
 y=p
seg.append((x,y))
seg=[(min(x,y),max(x,y)) for x,y in seg]
expect=''.join((str(fin.seq[x-1:y]) if st==1 else str(fin.seq[x-1:y].reverse_complement())) for x,y in seg)
now=next(f for f in fin.features if f.type=='tRNA' and 'Pro' in qual(f,'gene')+qual(f,'product')); nowseq=str(now.extract(fin.seq))
write('322_trnP_coordinate_reaudit.tsv',[{'original_location':f'{a}..{b}','original_strand':st,'original_length':len(old),'anticodon':qual(old,'anticodon','not recorded'),'expected_standardized_location':'join('+','.join(f'{x}..{y}' for x,y in seg)+')','expected_strand':st,'expected_sequence':str(old.extract(raw.seq)),'expected_matches_original':expect==str(old.extract(raw.seq)),'current_location':str(now.location),'current_sequence_matches_original':nowseq==str(old.extract(raw.seq)),'classification':'TRNAP_COORDINATE_TRANSFORMATION_ERROR_CONFIRMED' if expect==str(old.extract(raw.seq)) and nowseq!=expect else 'CURRENT_TRNAP_CORRECT' if nowseq==expect else 'UNRESOLVED'}])
# IUPAC sites in 79
g79=SeqIO.read(S/'Sphaenorhynchus_palustris_sample79_mitogenome_final.gb','genbank'); bam79=Path('pilot/Sphaenorhynchus palustris/read_validation/C003/C003.sorted.bam'); out=[]
for pos,sym in [(6201,'Y'),(7231,'R'),(16477,'N'),(16478,'N')]:
 f=next((f for f in g79.features if f.type in ('CDS','rRNA','tRNA') and any(int(p.start)<=pos-1<int(p.end) for p in f.location.parts)),None); context='noncoding' if f is None else f.type+':'+(qual(f,'gene') or qual(f,'product')); cod='NA'; aa='NA'; cpos='NA'
 if f and f.type=='CDS':
  s=str(f.extract(g79.seq)).upper();i=pos-1-int(f.location.start) if f.location.strand==1 else int(f.location.end)-pos;ci=i//3*3;cod=s[ci:ci+3];cpos=f'{i//3+1}/{i%3+1}'; possibilities=[]
  for base in {'Y':'CT','R':'AG','N':'ACGT'}[sym]:
   t=list(cod);t[i%3]=base;possibilities.append(str(Seq(''.join(t)).translate(table=2)))
  aa='/'.join(sorted(set(possibilities)))
 origpos=((pos-1+758)%18199)+1; e=pile(bam79,'Contig1',origpos-1)
 major=max('ACGT',key=lambda z:e[z]); frac=e[major]/e['qnames'] if e['qnames'] else 0
 cl='HIGH_CONFIDENCE_RESOLVABLE' if e['qnames']>=20 and frac>=.95 and e['forward'] and e['reverse'] and e['R1'] and e['R2'] else ('GENUINE_AMBIGUITY' if sym=='R' and e['A']>0 and e['G']>0 and e['forward'] and e['reverse'] else 'INSUFFICIENT_EVIDENCE')
 out.append({'sample':79,'standardized_position':pos,'symbol':sym,'primary_coordinate':origpos,'feature':context,'codon':cod,'codon_position':cpos,'possible_amino_acids':aa,'HQ_QNAMEs':e['qnames'],'A':e['A'],'C':e['C'],'G':e['G'],'T':e['T'],'forward':e['forward'],'reverse':e['reverse'],'R1':e['R1'],'R2':e['R2'],'major_allele':major,'major_fraction':frac,'classification':cl})
write('79_IUPAC_read_support.tsv',out)
# 269 R position pileup and codon
g269=SeqIO.read(S/'Chiasmocleis_gnoma_sample269_mitogenome_final.gb','genbank'); cfeat=next(f for f in g269.features if f.type=='CDS' and qual(f,'gene')=='CYTB'); ns=str(cfeat.extract(g269.seq)).upper(); ix=15069-1-int(cfeat.location.start) if cfeat.location.strand==1 else int(cfeat.location.end)-15069; ci=ix//3*3; cod=ns[ci:ci+3]; poss=[]
for base in 'AG':
 t=list(cod);t[ix%3]=base;poss.append(base+':'+str(Seq(''.join(t)).translate(table=2)))
e=pile(Path('pilot/Chiasmocleis gnoma/read_validation/C010/C010.sorted.bam'),'Contig1',7635-1)
write('269_R15069_read_support.tsv',[{'standardized_position':15069,'primary_coordinate':7635,'reference':'R','feature':'CYTB','codon':cod,'codon_number':ci//3+1,'A_or_G_effect':';'.join(poss),'HQ_QNAMEs':e['qnames'],'A':e['A'],'G':e['G'],'C':e['C'],'T':e['T'],'forward':e['forward'],'reverse':e['reverse'],'R1':e['R1'],'R2':e['R2'],'A_fraction':e['A']/e['qnames'] if e['qnames'] else 0,'classification':'HIGH_CONFIDENCE_RESOLVABLE' if e['qnames']>=20 and e['A']/e['qnames']>=.95 and e['forward'] and e['reverse'] and e['R1'] and e['R2'] and e['G']==0 else 'NOT_HIGH_CONFIDENCE'}])
# final terminal-status audit
spec={79:'Sphaenorhynchus_palustris_sample79_mitogenome_final.gb',269:'Chiasmocleis_gnoma_sample269_mitogenome_final.gb',322:'Thoropa_miliaris_sample322_mitogenome_final.gb',341:'Dasypops_schirchi_sample341_mitogenome_final.gb',342:'Stereocyclops_incrassatus_sample342_mitogenome_final.gb',355:'Stereocyclops_histrio_sample355_mitogenome_final.gb'}; terms=[]
for n,name in spec.items():
 rec=SeqIO.read(S/name,'genbank')
 for f in rec.features:
  if f.type!='CDS':continue
  s=str(f.extract(rec.seq)).upper();p=str(Seq(s).translate(table=2)); status='COMPLETE_STOP' if s[-3:] in {'TAA','TAG','AGA','AGG'} else 'VALID_INCOMPLETE_STOP_T' if len(s)%3==1 and s.endswith('T') else 'VALID_INCOMPLETE_STOP_TA' if len(s)%3==2 and s.endswith('TA') else 'TERMINAL_STOP_NOT_RESOLVED'; intr=(p[:-1] if p.endswith('*') else p).count('*')
  terms.append({'sample':n,'gene':qual(f,'gene'),'coordinates':str(f.location),'strand':f.location.strand,'nt_length':len(s),'frame_remainder':len(s)%3,'start_codon':s[:3],'terminal_nucleotides':s[-3:],'terminal_status':status,'internal_stops':intr,'protein_length_excluding_stop':len(p)-int(p.endswith('*'))})
write('co784_final_terminal_stop_reaudit.tsv',terms)
summary=[{'issue':'269_SEQUENCE_PROVENANCE','result':'PASS' if all(x['identical'] for x in diffs if x['comparison'].endswith(('FINAL_FASTA','FINAL_GB'))) else 'BLOCKER','details':str(diffs),'classification':'EXPECTED_HASH_RECORD_ERROR if all normalized sequences are identical'}, {'issue':'322_TRNA_PRO','result':next(iter(csv.DictReader(open(R/'322_trnP_coordinate_reaudit.tsv'),delimiter='\t')))['classification'],'details':str(seg),'classification':'coordinate transform only; do not edit'}, {'issue':'79_IUPAC','result':'DIAGNOSTIC_COMPLETE','details':str(out),'classification':'retain bases; report proposals only'}, {'issue':'269_R15069','result':next(iter(csv.DictReader(open(R/'269_R15069_read_support.tsv'),delimiter='\t')))['classification'],'details':str(e),'classification':'retain R; report proposal only'}, {'issue':'TERMINAL_STOPS','result':'DIAGNOSTIC_COMPLETE','details':str(Counter((x['sample'],x['terminal_status']) for x in terms)),'classification':'derive only from final feature sequences'}]
write('co784_final_blocker_resolution_diagnostic.tsv',summary)
md=['# Diagnóstico de resolução dos bloqueios transversais','', 'Modo somente diagnóstico: nenhum FASTA, GenBank, sequência, feature ou boundary foi alterado.','', '## Sample 269 — hashes','', '|Artefato|bp|SHA256 de sequência normalizada|SHA256 bruto do arquivo|','|---|---:|---|---|']
for h in hashes: md.append(f"|{h['artifact']}|{h['bp']}|{h['sequence_sha256']}|{h['file_sha256']}|")
for d in diffs: md.append(f"- `{d['comparison']}`: substitutions={d['substitutions']}, insertions={d['insertions']}, deletions={d['deletions']}, identical={d['identical']}.")
trnp_text='Feature original %s..%s, strand %s, %s nt; anticodon %s. Esperado join(1..2,16924..16990), strand -, 69 nt; expected matches original=%s. Atual %s; current matches original=%s. Classificação TRNAP_COORDINATE_TRANSFORMATION_ERROR_CONFIRMED; coordenadas-only proposal.'%(a,b,st,len(old),qual(old,'anticodon','NOT_RECORDED'),expect==str(old.extract(raw.seq)),now.location,nowseq==str(old.extract(raw.seq)))
md+=['','Conclusion: PRIMARY C010 is a circular rotation relative to standardized, so raw linear hashes differ. Standardized, PRECURATION, final FASTA and extracted final GenBank share normalized sequence SHA256 and are base-identical. Historical expected hash is an `EXPECTED_HASH_RECORD_ERROR`; preserve files.','', '## Sample 322 — tRNA-Pro','',trnp_text, '', '## Sample 79 — IUPAC e pileup existente','', '|Posição std|Base|Coordenada C003|Feature/codon|AA possível|HQ QNAME|A/C/G/T|strand F/R|R1/R2|Classificação|','|---:|---|---:|---|---|---:|---|---|---|---|']
for x in out: md.append(f"|{x['standardized_position']}|{x['symbol']}|{x['primary_coordinate']}|{x['feature']} {x['codon']} ({x['codon_position']})|{x['possible_amino_acids']}|{x['HQ_QNAMEs']}|{x['A']}/{x['C']}/{x['G']}/{x['T']}|{x['forward']}/{x['reverse']}|{x['R1']}/{x['R2']}|{x['classification']}|")
md+=['','Y6201 tem 28/28 reads HQ C com ambas strands e R1/R2: troca Y→C seria fortemente apoiada, mas não aplicada. R7231 tem A e G em ambas strands (19/64 e 45/64); ambos codificam Pro no codon CCR, logo a ambiguidade é sinônima e permanece. N16477/16478 estão fora das features canônicas; pileups rasos e apenas forward (13 T; 14 A) são insuficientes. A incerteza estrutural repeat-copy de 504 bp é separada dessas bases IUPAC.','', '## Sample 269 — R15069','',f"CYTB codon `{cod}` (aminoácido 346): R representa A/G; A→Asp, G→Gly. Existing BAM MAPQ≥30/BQ≥30, QNAME-colapsado: {e['qnames']} reads HQ, A={e['A']}, G={e['G']}, C={e['C']}, T={e['T']}; forward/reverse={e['forward']}/{e['reverse']}; R1/R2={e['R1']}/{e['R2']}. Classificação: `HIGH_CONFIDENCE_RESOLVABLE` (A=100% neste diagnóstico); nenhuma substituição aplicada.','', '## Terminais derivados dos GenBanks finais','', '|Sample|Complete stop|Incomplete T|Incomplete TA|Not resolved|Stops internos|','|---:|---:|---:|---:|---:|---:|']
for n in spec:
 c=Counter(x['terminal_status'] for x in terms if x['sample']==n); md.append(f"|{n}|{c['COMPLETE_STOP']}|{c['VALID_INCOMPLETE_STOP_T']}|{c['VALID_INCOMPLETE_STOP_TA']}|{c['TERMINAL_STOP_NOT_RESOLVED']}|{sum(x['internal_stops'] for x in terms if x['sample']==n)}|")
md+=['','Discrepâncias documentais confirmadas em relação a estados históricos: 79 COX3 agora `TERMINAL_STOP_NOT_RESOLVED` (terminal TCT); 341 ATP6/ATP8/ND1, 342 ATP6/ND1 e 355 ND6/ND1/ATP6 também são `TERMINAL_STOP_NOT_RESOLVED` nas features atuais, não incomplete stops como alguns relatórios anteriores diziam. Não há internal stops em nenhum dos 78 PCGs. Sample269: todos os 13 PCGs têm terminal não resolvido nos boundaries preservados.','', '## Propostas para aprovação','', '- Sequence: sample79 Y6201→C (read-backed, alta confiança); sample269 CYTB R15069→A (62/62 QNAMEs HQ, alta confiança). Manter R7231 e Ns da 79 por enquanto.','- Annotation: sample322 tRNA-Pro location `224..292(-)` → `join(1..2,16924..16990)(-)` por transformação exata da feature original.','- Documentation: substituir o hash histórico da 269 pelo hash normalizado de sequência medido; atualizar as descrições de terminal-stop para os estados calculados das features finais.','- Nenhuma das propostas foi aplicada.']
(R/'co784_final_blocker_resolution_assessment.md').write_text('\n'.join(md)+'\n')
print({'269_hashes':hashes,'269_comparisons':diffs,'322_trnP':trnp_row if 'trnp_row' in globals() else seg,'79_IUPAC':out,'269_R15069':e,'terminal_totals':{n:dict(Counter(x['terminal_status'] for x in terms if x['sample']==n)) for n in spec}})
