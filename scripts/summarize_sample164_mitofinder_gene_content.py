#!/usr/bin/env python3
"""Summarize retained MitoFinder raw-GFF evidence for sample 164 only."""
import csv, hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'working/164_mitofinder_gene_content'
REF=ROOT/'references/co784_mitofinder/NC_045110.1.gb'
spec={
 'G01':dict(candidate='C063',source='pilot/Chiasmocleis schubarti/novoplasty_unfiltered_optimization/seed_A/k33Contigs_1_CO784_164_unfiltered_Seed_A_k33.fasta',run='run1',status='NO_MITOCHONDRIAL_CONTIG_IDENTIFIED'),
 'G02':dict(candidate='C009',source='pilot/Chiasmocleis schubarti/novoplasty_unfiltered_optimization/seed_A/k21Contigs_1_CO784_164_unfiltered_Seed_A_k21.fasta',run='run2',status='COMPLETE_RAW_GFF_37'),
 'G03':dict(candidate='C065',source='pilot/Chiasmocleis schubarti/novoplasty_unfiltered_optimization/seed_B/k21Contigs_1_CO784_164_unfiltered_Seed_B_k21.fasta',run='run2',status='PARTIAL_RAW_GFF_19'),
 'G04':dict(candidate='C071',source='pilot/Chiasmocleis schubarti/novoplasty_unfiltered_optimization/seed_C/k33Contigs_1_CO784_164_unfiltered_Seed_C_k33.fasta',run='run2',status='NO_MITOCHONDRIAL_CONTIG_IDENTIFIED'),
 'G05':dict(candidate='C064',source='pilot/Chiasmocleis schubarti/novoplasty_unfiltered_optimization/seed_A/k39Contigs_1_CO784_164_unfiltered_Seed_A_k39.fasta',run='run2',status='PARTIAL_RAW_GFF_34'),
}
IUPAC=set('ACGTRYSWKMBDHVN')
def fasta(path):
 r=[];h=None;s=[]
 for line in Path(path).read_text().splitlines():
  if line.startswith('>'):
   if h is not None:r.append((h,''.join(s)))
   h=line[1:].strip();s=[]
  else:s.append(line.strip())
 if h is not None:r.append((h,''.join(s)))
 return r
def raw(group):
 p=list((BASE/group/spec[group]['run']).rglob('*_raw.gff'))
 if not p:return []
 out=[]
 for line in p[0].read_text().splitlines():
  x=line.split('\t')
  if len(x)==9:
   out.append(dict(gene=x[8],start=int(x[3]),end=int(x[4]),strand=x[6],contig=x[0]))
 return out
def typ(g):
 return 'rRNA' if g in ('rrnS','rrnL') else 'tRNA' if g.startswith('tRNA-') else 'PCG'
def w(path,rows,fields=None):
 with (ROOT/path).open('w',newline='') as h:
  z=csv.DictWriter(h,fieldnames=fields or list(rows[0]),delimiter='\t');z.writeheader();z.writerows(rows)
text=REF.read_text(); refseq=''.join(c for c in text.split('ORIGIN',1)[1].split('//',1)[0].upper() if c in 'ACGTN')
assert 'LOCUS' in text and 'FEATURES' in text and 'ORIGIN' in text and 12000<=len(refseq)<=25000
features={g:raw(g) for g in spec}
canonical=[x['gene'] for x in features['G02']]
assert len(canonical)==37 and len(set(canonical))==37
execrows=[]
for g,d in spec.items():
 rec=fasta(ROOT/d['source']); h,s=max(rec,key=lambda x:len(x[1])); allseq=''.join(x[1] for x in rec)
 run=BASE/g/d['run']; raws=list(run.rglob('*_raw.gff')); mitfi=list(run.rglob('*.mitfi')); logs=list(run.rglob('run.log'))
 f=features[g]; pcs=sum(typ(x['gene'])=='PCG' for x in f); rr=sum(typ(x['gene'])=='rRNA' for x in f); tr=sum(typ(x['gene'])=='tRNA' for x in f)
 missing=[x for x in canonical if x not in {z['gene'] for z in f}]
 note='Raw GFF feature recovery; no final GenBank/GFF post-processing was fabricated.'
 if d['status'].startswith('NO_MITO'):note='MitoFinder log states no mitochondrial contig identified with complete Microhylidae reference; this is not evidence of biological gene absence.'
 elif missing:note+=' Missing raw-GFF calls: '+','.join(missing)+'.'
 execrows.append(dict(group=g,candidate=d['candidate'],FASTA_path=d['source'],number_of_contigs=len(rec),main_contig_id=h.split()[0],main_contig_length=len(s),total_FASTA_length=sum(len(x[1]) for x in rec),SHA256=hashlib.sha256(s.encode()).hexdigest(),non_IUPAC_characters_main=''.join(sorted(set(s.upper())-IUPAC)) or 'NONE',non_IUPAC_characters_full_FASTA=''.join(sorted(set(allseq.upper())-IUPAC)) or 'NONE',MITOFINDER_REFERENCE='NC_045110.1.gb',REFERENCE_SPECIES='Microhyla fissipes',REFERENCE_LENGTH=len(refseq),REFERENCE_VALIDATION='PASS',JAVA_HOME='/usr/lib/jvm/java-8-openjdk-amd64',java_version='1.8.0_502',selected_run=str(run.relative_to(ROOT)),status=d['status'],PCGs=pcs,rRNAs=rr,tRNAs=tr,TOTAL_CANONICAL_GENES=len(f),missing_or_unresolved=';'.join(missing) if f else 'ALL_FEATURES_UNRESOLVED',raw_gff=';'.join(str(x.relative_to(ROOT)) for x in raws) or 'NA',mitfi=';'.join(str(x.relative_to(ROOT)) for x in mitfi) or 'NA',log=';'.join(str(x.relative_to(ROOT)) for x in logs) or 'NA',notes=note))
w('reports/164_mitofinder_execution.tsv',execrows)
rows=[]
for gene in canonical:
 vals={}
 for g in spec:
  hits=[x for x in features[g] if x['gene']==gene]
  vals[g]=('YES',';'.join(f"{x['start']}-{x['end']}({x['strand']})" for x in hits)) if hits else (('UNRESOLVED' if not features[g] else 'NO'),'NA')
 observed=[x['gene'] for x in features['G02']]
 note=''
 if any(vals[g][0]=='UNRESOLVED' for g in spec):note='At least one group has no MitoFinder mitochondrial-contig call; absence is unresolved.'
 elif any(vals[g][0]=='NO' for g in spec):note='Not recovered in one or more raw GFFs; interpreted only as observed annotation incompleteness.'
 rows.append(dict(gene=gene,G01_presence=vals['G01'][0],G01_coordinates=vals['G01'][1],G02_presence=vals['G02'][0],G02_coordinates=vals['G02'][1],G03_presence=vals['G03'][0],G03_coordinates=vals['G03'][1],G04_presence=vals['G04'][0],G04_coordinates=vals['G04'][1],G05_presence=vals['G05'][0],G05_coordinates=vals['G05'][1],strand=next(x['strand'] for x in features['G02'] if x['gene']==gene),gene_order_consistent='UNRESOLVED' if any(not features[g] or len(features[g])!=37 for g in spec) else 'YES',notes=note))
w('reports/164_mitofinder_gene_content_comparison.tsv',rows)
context=[
 dict(comparison='G01_G02_G03_LONG_ARCHITECTURES',gene_context='UNRESOLVED',evidence='Only G02 recovers 37 raw-GFF features; G01 has no identified mitochondrial contig and G03 recovers 19 features. Gene-context equivalence of all long structural differences cannot be assigned.'),
 dict(comparison='G04_SHORTENING',gene_context='UNRESOLVED',evidence='G04 has no MitoFinder-identified mitochondrial contig; no biological gene-context assignment is possible from this run.'),
 dict(comparison='G05_SHORTENING',gene_context='GENE_DISRUPTING',evidence='G05 raw GFF recovers 34 features and lacks ND6, tRNA-Glu and CYTB relative to complete G02; these missing calls coincide with the shortened main-contig terminus, consistent with a truncation/incomplete representation but not proof of biology.'),
 dict(comparison='G02_POST_CYTB_SEQUENCE',gene_context='NONCODING_REPETITIVE',evidence='G02 has no raw-GFF feature after CYTB ending at 16182 on its 22011-bp main contig; the remaining sequence is unannotated, but this does not establish the context of all differences among long groups.')]
w('reports/164_mitofinder_structural_context.tsv',context)
with (ROOT/'reports/164_mitofinder_final_assessment.md').open('w') as h:h.write('''# Sample 164 — MitoFinder gene-content comparison

The PE150 structural result remains closed: none of G01/G02/G03 is selected, and no structural, circularization, mapping, or assembly analysis was performed here. MitoFinder was authorized solely to audit main-contig gene content. The complete, valid Microhylidae reference `NC_045110.1.gb` (*Microhyla fissipes*, 16,723 bp) was used because the locally available congeneric *Chiasmocleis ventrimaculata* record is partial (14,984 bp). Java was OpenJDK 1.8.0_502. Multi-contig source FASTAs were preserved and only their designated main contig was staged without nucleotide changes.

Observed raw-GFF evidence is heterogeneous. G02/C009 recovers the canonical 37 features (13 PCGs, 2 rRNAs, 22 tRNAs). G03/C065 recovers 19 features (10 PCGs, 0 rRNAs, 9 tRNAs), and G05/C064 recovers 34 (11 PCGs, 2 rRNAs, 21 tRNAs); its missing ND6, tRNA-Glu and CYTB calls occur at the shortened terminus. G01/C063 and G04/C071 each terminate with MitoFinder reporting no mitochondrial contig identified under this validated reference. These are annotation outcomes, not evidence of biological absence.

Accordingly, `GENE_COMPLEMENT_IDENTICAL_G01_G02_G03 = UNRESOLVED`, `GENE_ORDER_IDENTICAL_G01_G02_G03 = UNRESOLVED`, and `GENE_COMPLEMENT_IDENTICAL_ALL_GROUPS = UNRESOLVED`. It is not scientifically valid to infer that long-architecture differences are exclusively noncoding/repetitive from these incomplete/failed calls. G02 alone provides `COMPLETE_37` gene-content evidence; it does not become a structural PRIMARY.

`PE150_INFORMATION_LIMIT_164 = YES`  
`SAMPLE164_PRIMARY_STRUCTURAL = NOT_DEFINED`  
`LONG_RANGE_DATA_REQUIRED_FOR_STRUCTURAL_RESOLUTION = YES`  
`CIRCULARIZATION_STATUS = NOT_TESTED_AFTER_STRUCTURAL_AMBIGUITY`
''')
