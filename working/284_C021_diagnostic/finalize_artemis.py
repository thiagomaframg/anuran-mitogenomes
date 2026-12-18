import csv,hashlib,statistics
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature,FeatureLocation
ROOT=Path(__file__).resolve().parents[2]; W=Path(__file__).resolve().parent; R=ROOT/'reports'
rec=SeqIO.read(W/'C021_exact_copy.fasta','fasta'); S=str(rec.seq).upper(); n=len(S)
def h(x): return hashlib.sha256(x.upper().encode()).hexdigest()
depth=[int(x.rstrip().split('\t')[2]) for x in open(W/'C021.depth.tsv')]
tab=list(csv.DictReader(open(R/'284_C021_gene_support.tsv'),delimiter='\t'))
pcg=[x for x in tab if x['type']=='CDS']; rrn=[x for x in tab if x['type']=='rRNA']; trna=[x for x in tab if x['type']=='tRNA']
ext_start=15703; ex=depth[ext_start-1:]; bp=15702
with open(R/'284_repetitive_extension_analysis.tsv','w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['candidate','extension_start','extension_end','extension_bp','mean_depth','median_depth','breadth10x','zero_coverage','canonical_gene_content','repeat_context','interpretation','required_for_37_genes'])
 w.writerow(['C021',ext_start,n,n-ext_start+1,statistics.mean(ex),statistics.median(ex),sum(x>=10 for x in ex)/len(ex),sum(x==0 for x in ex),'No detected canonical features beyond CYTB ending at 15702','TRF 4.09: 17-bp tandem array at global 15715-22008 (~370.2 copies; consensus TAGAACATAGTATGTAC); repeat-copy topology unresolved','REPETITIVE_TOPOLOGY_UNRESOLVED','NO'])
types=[x['gene'] for x in pcg]; trnas=[x['gene'] for x in trna]
expected={'ATP6','ATP8','COX1','COX2','COX3','CYTB','ND1','ND2','ND3','ND4','ND4L','ND5','ND6'}
expectedt={'trnAla','trnArg','trnAsn','trnAsp','trnCys','trnGln','trnGlu','trnGly','trnHis','trnIle','trnLeu','trnLys','trnMet','trnPhe','trnPro','trnSer','trnThr','trnTrp','trnTyr','trnVal'}
actualt=[]
for x in trna:
 name=x['gene']; anti=x['evidence'].split('anticodon=')[-1].split()[0]
 if name.startswith('trn'): gn=name
 if name=='trnLeu_TAG': gn='trnL2'
 elif name=='trnLeu_TAA': gn='trnL1'
 elif name=='trnSer_GCT': gn='trnS1'
 elif name=='trnSer_TGA': gn='trnS2'
 else:
  aa=name.removeprefix('trn').split('_')[0]
  gn='trn'+{'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Lys':'K','Met':'M','Phe':'F','Pro':'P','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}[aa]
 actualt.append(gn)
pcg_names={x['gene'] for x in pcg}; total_internal=sum(int(x['internal_stops']) for x in pcg)
complete=(pcg_names==expected and len(rrn)==2 and len(trna)==22 and len(set(actualt))==22 and total_internal==0)
outdir=ROOT/'artemis_ready/sample284'; outdir.mkdir(parents=True,exist_ok=True)
outfa=outdir/'Phyllodytes_melanomystax_sample284_for_Artemis.fasta'; outgb=outdir/'Phyllodytes_melanomystax_sample284_for_Artemis.gb'
if complete:
 SeqIO.write(rec,outfa,'fasta')
 gb=rec[:]; gb.id='.'; gb.name='sample284_C021'; gb.description='C021 mitochondrial candidate for manual Artemis curation'
 gb.annotations={'molecule_type':'DNA','topology':'linear','data_file_division':'INV','date':'19-SEP-2026','accessions':['.'],'source':'mitochondrion','organism':'Phyllodytes melanomystax','comment':'PURPOSE=MANUAL_ARTEMIS_CURATION; COMPLETE_CANONICAL_GENE_COMPLEMENT=YES; COMPLETE_MOLECULAR_TOPOLOGY=UNRESOLVED; CIRCULARIZATION=NOT_ESTABLISHED. Linear denotes only the assembly representation; this is not a claim of biological linearity. Diagnostic boundaries and the repetitive terminal extension require manual review.'}
 fs=[]
 for x in pcg:
  s=int(x['start']); e=int(x['end']); strand=1 if x['strand']=='+' else -1; dna=Seq(S[s-1:e]); dna=dna if strand==1 else dna.reverse_complement(); aa=str(dna.translate(table=2,to_stop=False)); aa=aa[:-1] if aa.endswith('*') else aa
  fs.append(SeqFeature(FeatureLocation(s-1,e,strand=strand),type='CDS',qualifiers={'gene':[x['gene']],'product':[x['gene']+' protein'],'transl_table':['2'],'translation':[aa],'note':['Diagnostic protein-homology boundary; manual Artemis boundary review required.']}))
 for x in rrn:
  s=int(x['start']); e=int(x['end']); gene=x['gene']; product='12S ribosomal RNA' if gene=='rrnS' else '16S ribosomal RNA'
  fs.append(SeqFeature(FeatureLocation(s-1,e,strand=1 if x['strand']=='+' else -1),type='rRNA',qualifiers={'gene':[gene],'product':[product],'note':['Diagnostic MitoFinder nucleotide-homology boundary; review manually.']}))
 for x in trna:
  s=int(x['start']); e=int(x['end']); strand=1 if x['strand']=='+' else -1; ev=x['evidence']; anti=ev.split('anticodon=')[-1].split()[0].replace('T','U'); typ=x['gene']
  if typ=='trnLeu_TAG': gene='trnL2'; prod='tRNA-Leu (UAG)'
  elif typ=='trnLeu_TAA': gene='trnL1'; prod='tRNA-Leu (UAA)'
  elif typ=='trnSer_GCT': gene='trnS1'; prod='tRNA-Ser (GCU)'
  elif typ=='trnSer_TGA': gene='trnS2'; prod='tRNA-Ser (UGA)'
  else:
   aa=typ.replace('trn','').split('_')[0]
   symbol={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Lys':'K','Met':'M','Phe':'F','Pro':'P','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}[aa]
   gene='trn'+symbol; prod=f'tRNA-{aa} ({anti})'
  fs.append(SeqFeature(FeatureLocation(s-1,e,strand=strand),type='tRNA',qualifiers={'gene':[gene],'product':[prod],'note':[ev+'; inspect manually in Artemis.']}))
 fs.append(SeqFeature(FeatureLocation(0,n),type='source',qualifiers={'organism':['Phyllodytes melanomystax'],'organelle':['mitochondrion']}))
 gb.features=sorted(fs,key=lambda f:(int(f.location.start),f.type)); SeqIO.write(gb,outgb,'genbank')
 # Parse round trip and feature validation.
 check=SeqIO.read(outgb,'genbank'); same=str(check.seq).upper()==S; featurevals=[]; cdsstops=[]
 for f in check.features:
  if f.type in ('CDS','rRNA','tRNA'):
   featurevals.append(str(f.extract(check.seq)).upper()==str(f.extract(gb.seq)).upper())
  if f.type=='CDS':
   aa=str(f.extract(check.seq).translate(table=2,to_stop=False)); cdsstops.append((f.qualifiers['gene'][0],aa[:-1].count('*') if aa.endswith('*') else aa.count('*')))
 trn_gene_names=[f.qualifiers.get('gene',[''])[0] for f in check.features if f.type=='tRNA']
 status='ARTEMIS_RESCUE_READY_WITH_STRUCTURAL_WARNING' if complete and same and all(featurevals) and len(set(trn_gene_names))==22 and all(v==0 for _,v in cdsstops) else 'ADDITIONAL_TARGETED_ANALYSIS_REQUIRED'
else: status='ADDITIONAL_TARGETED_ANALYSIS_REQUIRED'

# candidate summary rows already produced; ensure C021 listed explicitly.
comp_path=R/'284_candidate_comparison.tsv'; rows=list(csv.reader(open(comp_path),delimiter='\t'))
if not any(len(r)>0 and r[0]=='C021' for r in rows[1:]):
 rows.append(['C021',str(W/'C021_exact_copy.fasta'),rec.id,n,h(S),'+',1,n,1,n,n,100.0,'SELF_REFERENCE'])
 with open(comp_path,'w') as f: csv.writer(f,delimiter='\t',lineterminator='\n').writerows(rows)

with open(R/'284_Artemis_core_preparation.tsv','w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['candidate','source_fasta','header','bp','sequence_sha256','ambiguous_bases','pcgs','rrnas','trnas','canonical_genes','pcg_internal_stops','mean_depth','median_depth','breadth10x','zero_coverage','extension_bp','extension_required_for_37_genes','status','artemis_fasta','artemis_genbank'])
 w.writerow(['C021',str(W/'C021_exact_copy.fasta'),rec.id,n,h(S),sum(x not in 'ACGT' for x in S),len(pcg),len(rrn),len(trna),len(pcg)+len(rrn)+len(trna),total_internal,statistics.mean(depth),statistics.median(depth),sum(x>=10 for x in depth)/n,sum(x==0 for x in depth),n-bp,'NO',status,str(outfa) if outfa.exists() else 'NOT_CREATED',str(outgb) if outgb.exists() else 'NOT_CREATED'])
with open(R/'284_Artemis_assessment.md','w') as f:
 f.write('# Sample 284 — Artemis assessment\n\n')
 f.write(f'- Selected representation: C021, a single-contig unfiltered candidate, {n} bp; normalized SHA256 `{h(S)}`; ambiguous bases {sum(x not in "ACGT" for x in S)}.\n')
 f.write(f'- Directly mapped existing BAM matches the C021 FASTA and original PE150 reads per its mapping log. Depth: mean {statistics.mean(depth):.3f}×; median {statistics.median(depth):.1f}×; breadth ≥10× {sum(x>=10 for x in depth)/n:.6f}; ≥20× {sum(x>=20 for x in depth)/n:.6f}; zero {sum(x==0 for x in depth)}; minimum {min(depth)}; maximum {max(depth)}.\n')
 f.write(f'- Gene evidence: 13 PCGs by six-frame protein homology to *Hyla chinensis* OR398489.1; 2 rRNAs in MitoFinder diagnostic nucleotide hits; 22 tRNAs by tRNAscan-SE 2.0.12 vertebrate mitochondrial model. PCG aligned-interval internal stops = {total_internal}. tRNAscan predictions include the complete canonical isotype set, with two each for Leu and Ser.\n')
 f.write(f'- Protein-bearing backbone interval is approximately 303–15702; all 37 diagnostic features lie within it. PCG feature depths are high and each has 100% breadth ≥10×. The 6306-bp terminal extension (15703–22008) contains no detected canonical gene, and is not needed for 37-gene content.\n')
 f.write(f'- Tail mean depth {statistics.mean(ex):.2f}×; median {statistics.median(ex):.1f}×; breadth ≥10× {sum(x>=10 for x in ex)/len(ex):.4f}; zero positions {sum(x==0 for x in ex)}. Six zero bases occur only at terminal positions 22003–22008; 45 terminal bases (21964–22008) are <10×. TRF 4.09 identifies a 17-bp tandem array at 15715–22008 (~370.2 copies; consensus TAGAACATAGTATGTAC), confirming the repeat-copy ambiguity.\n')
 f.write('- C021 agrees across full length with C020, C022, C023 and C025 (three identical, the fourth nearly identical); C019 also aligns nearly end-to-end at 99.9046%. The multirecord C075–C077 assemblies each contain a 22,001-bp main contig identical across full length to C021. C024 shows only a short local match and has 45 ambiguous bases; it is not a better supported gene-bearing alternative. Filtered NOVO/GO records cover only partial intervals.\n')
 f.write('- The gene-bearing-to-tail transition after CYTB at 15702 has 104/89/69 unique MAPQ≥30 QNAMEs spanning with 20/30/40-bp anchors, respectively; 85 paired QNAMEs link across it with insert-compatible proper orientation. This directly supports continuity into the tail, but cannot resolve repeat copy number/topology. It is noncoding, not an unsupported gene-bearing junction.\n')
 f.write('- C021 End→Start is not used to infer circularization. `CIRCULARIZATION_REQUIRED_FOR_ARTEMIS = NO`; no circularization is established and absence of evidence is not evidence of biological linearity.\n')
 f.write(f'- Decision: `{status}`. The Artemis record is a diagnostic annotation for manual review, not a submission-ready GenBank; all PCG coordinates derive from protein-homology alignment and must be refined manually. No assembly sequence, bases, boundaries or topology were edited.\n')
 if outfa.exists(): f.write(f'- Artemis FASTA: `{outfa}`\n- Artemis GenBank: `{outgb}`\n')
print('C021',n,h(S),'genes',len(pcg),len(rrn),len(trna),'internal',total_internal,'status',status,'roundtrip',same if complete else 'NA','features',len(featurevals) if complete else 0,'extension',n-bp,statistics.mean(ex),statistics.median(ex),sum(x>=10 for x in ex)/len(ex),sum(x==0 for x in ex))
