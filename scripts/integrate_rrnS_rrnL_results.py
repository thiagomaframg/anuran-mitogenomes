#!/usr/bin/env python3
"""Integrate existing 12S and 16S summaries and make shared-mask 269 comparisons."""
from pathlib import Path
import csv, subprocess, tempfile
from io import StringIO
from Bio import SeqIO, AlignIO
ROOT=Path(__file__).resolve().parents[1]; L=ROOT/'reports/rrnL_core_nt_blast_20261007'; S=ROOT/'reports/rrnS_core_nt_blast_20261007'
species={'79':'Sphaenorhynchus palustris','164':'Chiasmocleis schubarti','211':'Trachycephalus mesophaeus','230':'Nyctimantis brunoi','269':'Chiasmocleis gnoma','283':'Phyllodytes maculosus','284':'Phyllodytes melanomystax','322':'Thoropa miliaris','341':'Dasypops schirchi','342':'Stereocyclops incrassatus','348':'Chiasmocleis veracruz','355':'Stereocyclops histrio'}
expq={f'sample{k}_rrnL':v for k,v in species.items()}; expq.update({f'sample{k}_rrnS':v for k,v in species.items()})
def load(path): return list(csv.DictReader(path.open(),delimiter='\t'))
lp=load(L/'rrnL_blast_top5_species_harmonized_v2.tsv'); sp=load(S/'rrnS_blast_top5_species_harmonized.tsv'); lpv=load(L/'rrnL_query_provenance.tsv'); spv=load(S/'rrnS_query_provenance.tsv')
def top(rows,q):
 x=[r for r in rows if r['qseqid']==q]; return x[0] if x else {}
def status(rows,q,expected):
 x=[r for r in rows if r['qseqid']==q and r['harmonized_species']==expected]
 return ('PRESENT_IN_TOP5',x[0]) if x else ('NOT_IN_HARMONIZED_TOP5',{})
joint=[]
for sample,spc in species.items():
 l=top(lp,'sample'+sample+'_rrnL'); s=top(sp,'sample'+sample+'_rrnS'); lv=next(x for x in lpv if x['sample']==sample); sv=next(x for x in spv if x['sample']==sample)
 ls,lr=status(lp,'sample'+sample+'_rrnL',spc); ss,sr=status(sp,'sample'+sample+'_rrnS',spc)
 joint.append({'sample':sample,'species':spc,'rrnL_query_bp':lv['length_bp'],'rrnL_condition':lv['condition'],'rrnL_top_species':l.get('harmonized_species',''),'rrnL_top_literal_species':l.get('literal_species',''),'rrnL_top_accession':l.get('saccver',''),'rrnL_top_pident':l.get('pident',''),'rrnL_top_qcovs':l.get('qcovs',''),'rrnL_top_aligned_bp':l.get('length',''),'rrnL_expected_status':ls,'rrnS_query_bp':sv['length_bp'],'rrnS_condition':sv['condition'],'rrnS_top_species':s.get('harmonized_species',''),'rrnS_top_literal_species':s.get('literal_species',''),'rrnS_top_accession':s.get('saccver',''),'rrnS_top_pident':s.get('pident',''),'rrnS_top_qcovs':s.get('qcovs',''),'rrnS_top_aligned_bp':s.get('length',''),'rrnS_expected_status':ss})
with (ROOT/'reports/rrnL_rrnS_joint_summary.tsv').open('w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=list(joint[0]),delimiter='\t'); w.writeheader();w.writerows(joint)

# Sample 269: query + Scaphiophryne + each relevant Chiasmocleis on identical masks.
q=next(r for r in SeqIO.parse(L/'rrnL_queries.fasta','fasta') if r.id=='sample269_rrnL')
refs={r.id:str(r.seq).upper() for r in SeqIO.parse(L/'directed_reference_sequences.fasta','fasta')}
accs=['MG020782.1','MG020774.1','KM509112.1','MT992096.1','JN604510.1','GQ891752.1','KM509109.1']
rows=[]
for ca in accs[1:]:
 with tempfile.TemporaryDirectory(prefix='rrnl_shared_') as td:
  inp=Path(td)/'x.fa'; inp.write_text(f'>sample269_rrnL\n{q.seq}\n>MG020782.1\n{refs["MG020782.1"]}\n>{ca}\n{refs[ca]}\n')
  txt=subprocess.run(['mafft','--auto','--quiet',str(inp)],capture_output=True,text=True,check=True).stdout
  aln=list(AlignIO.read(StringIO(txt),'fasta')); qa=next(r for r in aln if r.id=='sample269_rrnL'); aa=next(r for r in aln if r.id=='MG020782.1'); cc=next(r for r in aln if r.id==ca)
  for label,a,b in [('Q1_500',1,500),('Q501_1000',501,1000),('Q1001_1497',1001,1497)]:
   qpos=0; vals=[]
   for x,y,z in zip(str(qa.seq).upper(),str(aa.seq).upper(),str(cc.seq).upper()):
    if x!='-': qpos+=1
    if a<=qpos<=b and all(t in 'ACGT' for t in (x,y,z)): vals.append((qpos,x,y,z))
   def met(i):
    m=sum(v[1]==v[i] for v in vals); mm=len(vals)-m
    return m,mm,round(100*m/len(vals),4) if vals else '',round(mm/len(vals),6) if vals else ''
   ma,xa,ia,pa=met(2); mc,xc,ic,pc=met(3)
   rows.append({'query':'sample269_rrnL','window':label,'scaphiophryne_accession':'MG020782.1','chiasmocleis_accession':ca,'shared_acgt_columns':len(vals),'query_start':min((v[0] for v in vals),default=''),'query_end':max((v[0] for v in vals),default=''),'scap_matches':ma,'scap_mismatches':xa,'scap_identity_percent':ia,'scap_p_distance':pa,'chiasm_matches':mc,'chiasm_mismatches':xc,'chiasm_identity_percent':ic,'chiasm_p_distance':pc,'gaps_excluded_from_mask':'YES'})
with (ROOT/'reports/sample269_rrnL_shared_mask_comparisons.tsv').open('w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t'); w.writeheader();w.writerows(rows)
(ROOT/'reports/rrnL_rrnS_integrated_interpretation.md').write_text('''# Integrated 12S/16S interpretation\n\nThe joint table is `rrnL_rrnS_joint_summary.tsv`. Both markers were extracted from the current documented representations; 16S results were not rerun. The 12S BLASTn used `blastn -task blastn -num_threads 64 -evalue 1e-6 -max_target_seqs 500` against the same local `core_nt` database.\n\n## Sample 269\n\n12S strongly recovers *Chiasmocleis gnoma* (MH884976.1; 99.880% identity; 89% query coverage; 834 bp aligned). The 16S global ranking is led by *Scaphiophryne boribory* MG020782.1, while *C. gnoma* was not among the collapsed returned subjects. Directed 16S comparisons show that coverage contributes to the global bit-score ordering, but does not explain all identity differences: under pairwise alignment, Scaphiophryne has higher identity than *C. ventrimaculata* in Q501–1000 and Q1001–1497, whereas Chiasmocleis is higher in Q1–500. The shared-mask table applies exactly the same A/C/G/T columns to both references in each window and reports gaps separately. This marker discordance remains unresolved; it is not interpreted as taxonomic error or chimerism.\n\n12S and 16S are complementary observations from the same mitochondrial representation, not independent biological replicates.\n\nThe expected species status for both markers is retained as a returned-result status; absence from the 500-subject result set is not treated as absence from the full database.\n''')
print('joint rows',len(joint),'shared-mask rows',len(rows))
