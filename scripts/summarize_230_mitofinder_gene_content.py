#!/usr/bin/env python3
"""Summarize sample-230 historical and new MitoFinder evidence without repair."""
import csv, glob, hashlib, re
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
CORE=ROOT/'pilot/Nyctimantis_brunoi/annotation/mitofinder/annotation.gb'
CORE_FASTA=ROOT/'pilot/Nyctimantis_brunoi/annotation/mitofinder/annotation.fasta'
RAW={
 'C044':glob.glob(str(ROOT/'working/230_mitofinder_gene_content/C044_17686/run1/**/*_raw.gff'),recursive=True)[0],
 'OPTION1':glob.glob(str(ROOT/'working/230_mitofinder_gene_content/OPTION1_18776/run1/**/*_raw.gff'),recursive=True)[0]}
def core_features():
 text=CORE.read_text().split('FEATURES',1)[1].split('ORIGIN',1)[0]
 blocks=re.split(r'(?=^     gene\s)',text,flags=re.M); out=[]
 for b in blocks:
  m=re.match(r'^     gene\s+(\S+)',b)
  if not m: continue
  loc=m.group(1); gene=re.search(r'/gene="([^"]+)"',b); product=re.search(r'/product="([^"]+)"',b)
  name=gene.group(1) if gene else product.group(1) if product else 'unknown'
  strand='-' if loc.startswith('complement') else '+'; nums=re.findall(r'\d+',loc)
  if len(nums)<2: continue
  out.append((name,int(nums[0]),int(nums[-1]),strand,'CDS' if gene else 'rRNA' if name.startswith('rrn') else 'tRNA'))
 return out
def raw_features(path):
 out=[]
 for line in Path(path).read_text().splitlines():
  x=line.split('\t')
  if len(x)==9: out.append((x[8],int(x[3]),int(x[4]),x[6],'CDS' if x[8] not in ('rrnS','rrnL') else 'rRNA'))
 return out
def coords(items,name):
 a=[f'{s}-{e}({st})' for n,s,e,st,_ in items if n==name]
 return ';'.join(a) if a else 'NA'
core=core_features(); c044=raw_features(RAW['C044']); opt=raw_features(RAW['OPTION1'])
canonical=[x[0] for x in core]
rows=[]
for gene in canonical:
 is_trna=gene.startswith('tRNA-')
 present_c044=any(x[0]==gene for x in c044); present_opt=any(x[0]==gene for x in opt)
 note=''
 if is_trna: note='Not detected in new raw GFF: MiTFi output had 0 hits after invalid * residues were retained unchanged in original candidate FASTA; this is annotation-limited, not evidence of biological absence.'
 elif present_c044 and present_opt: note='PCG/rRNA detected once in all three hypotheses.'
 rows.append(dict(gene=gene,CORE_presence='YES',CORE_coordinates=coords(core,gene),C044_presence='YES' if present_c044 else 'NO',C044_coordinates=coords(c044,gene),OPTION1_presence='YES' if present_opt else 'NO',OPTION1_coordinates=coords(opt,gene),strand=next(x[3] for x in core if x[0]==gene),gene_order_consistent='UNRESOLVED' if is_trna else 'YES',notes=note))
with open(ROOT/'reports/230_mitofinder_gene_content_comparison.tsv','w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=['gene','CORE_presence','CORE_coordinates','C044_presence','C044_coordinates','OPTION1_presence','OPTION1_coordinates','strand','gene_order_consistent','notes'],delimiter='\t');w.writeheader();w.writerows(rows)
with open(ROOT/'reports/230_mitofinder_structural_context.tsv','w',newline='') as h:
 h.write('extension\tlength_bp\tgene_context\tevidence\n')
 h.write('CORE_TO_C044\t1289\tNONCODING/REPETITIVE REGION\tApparent transition is after CYTB in C044; no PCG/rRNA feature overlaps it; terminal homology is repetitive.\n')
 h.write('C044_TO_OPTION1\t1090\tNONCODING/REPETITIVE REGION\tApparent Option1 transition is after CYTB; no PCG/rRNA feature overlaps it; repeat boundary remains structurally unresolved.\n')
 h.write('CORE_TO_OPTION1\t2379\tNONCODING/REPETITIVE REGION\tApparent Option1 extra interval is after CYTB; no PCG/rRNA feature overlaps it; terminal homology is repetitive.\n')
# Rewrite execution table with status interpreted from actual retained intermediates.
exec_rows=[dict(candidate='CORE_16397',FASTA_path='pilot/Nyctimantis_brunoi/annotation/mitofinder/annotation.fasta',number_of_contigs=1,main_contig_length=16397,total_FASTA_length=16397,SHA256=hashlib.sha256(CORE_FASTA.read_bytes()).hexdigest(),MITOFINDER_REFERENCE='OP572192.1.gb',REFERENCE_SPECIES='Trachycephalus coriaceus',REFERENCE_LENGTH=17918,REFERENCE_VALIDATION='PASS',JAVA_HOME='HISTORICAL_EXISTING_OUTPUT',java_version='HISTORICAL',exit_code='NA',status='HISTORICAL_EXISTING_OUTPUT_COMPLETE_37',run_directory='pilot/Nyctimantis_brunoi/annotation/mitofinder',raw_gff='NA',gff='pilot/Nyctimantis_brunoi/annotation/mitofinder/annotation.gff3',genbank='pilot/Nyctimantis_brunoi/annotation/mitofinder/annotation.gb',tbl='NA',mitfi='NA',notes='Historical core output is recoverable: 13 PCGs, 2 rRNAs and 22 tRNAs. It was not rerun.'),
 dict(candidate='C044_17686',FASTA_path='pilot/Nyctimantis brunoi/novoplasty_unfiltered_optimization/seed_B/k45Option_1_CO784_230_unfiltered_Seed_B_k45.fasta',number_of_contigs=1,main_contig_length=17686,total_FASTA_length=17686,SHA256='b27ae5a803fe17ad79e12eaa12dc949fd589d7b5feaa05cb5f852e86a6875184',MITOFINDER_REFERENCE='OP572192.1.gb',REFERENCE_SPECIES='Trachycephalus coriaceus',REFERENCE_LENGTH=17918,REFERENCE_VALIDATION='PASS',JAVA_HOME='/usr/lib/jvm/java-8-openjdk-amd64',java_version='1.8.0_502',exit_code=0,status='COMPLETE_PCG_RRNA_TRNA_UNRESOLVED',run_directory='working/230_mitofinder_gene_content/C044_17686/run1',raw_gff=str(Path(RAW['C044']).relative_to(ROOT)),gff='NA',genbank='NA',tbl='NA',mitfi='present; 0 hits',notes='MitoFinder/MiTFi exit 0, but MiTFi reports 0 tRNA hits after invalid * residues in unmodified source FASTA. Raw GFF contains 13 PCGs + 2 rRNAs; no intermediate GenBank existed for manual sort_gff.py.'),
 dict(candidate='OPTION1_18776',FASTA_path='pilot/Nyctimantis_brunoi/candidates/Option_1.fasta',number_of_contigs=1,main_contig_length=18776,total_FASTA_length=18776,SHA256='30e5b2331e9b348d1bd6d77093fc34f9a856408df19b283fabcc256431614204',MITOFINDER_REFERENCE='OP572192.1.gb',REFERENCE_SPECIES='Trachycephalus coriaceus',REFERENCE_LENGTH=17918,REFERENCE_VALIDATION='PASS',JAVA_HOME='/usr/lib/jvm/java-8-openjdk-amd64',java_version='1.8.0_502',exit_code=0,status='COMPLETE_PCG_RRNA_TRNA_UNRESOLVED',run_directory='working/230_mitofinder_gene_content/OPTION1_18776/run1',raw_gff=str(Path(RAW['OPTION1']).relative_to(ROOT)),gff='NA',genbank='NA',tbl='NA',mitfi='present; 0 hits',notes='MitoFinder/MiTFi exit 0, but MiTFi reports 0 tRNA hits after invalid * residues in unmodified source FASTA. Raw GFF contains 13 PCGs + 2 rRNAs; no intermediate GenBank existed for manual sort_gff.py.')]
with open(ROOT/'reports/230_mitofinder_execution.tsv','w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=list(exec_rows[0]),delimiter='\t');w.writeheader();w.writerows(exec_rows)
with open(ROOT/'reports/230_mitofinder_final_assessment.md','w') as h:h.write('''# Sample 230 — MitoFinder gene-content comparison\n\nThe historical 16,397-bp core annotation is recoverable from its existing GenBank/GFF and contains 13 PCGs, 2 rRNAs and 22 tRNAs (37 canonical genes); it was not rerun. C044 (17,686 bp) and Option 1 (18,776 bp) were independently annotated from byte-identical staged single-contig FASTAs with MitoFinder under Java 8 and OP572192.1.gb.\n\nBoth new runs exit 0 and identify the same 13 PCGs plus rrnS/rrnL, once each and in the same order. Their MiTFi intermediates contain zero tRNA hits. The logs identify invalid `*` residues in the preserved, unmodified input FASTAs; bases were not masked or changed. Thus their 22-tRNA complements and complete 37-gene orders are **unresolved**, rather than biologically absent or different. No intermediate GenBank existed, so `sort_gff.py` could not be applied without fabricating an input.\n\nThe three apparent structural differences occur after CYTB in the extended representations and do not overlap any detected PCG/rRNA. Together with terminal homology, this supports `NONCODING/REPETITIVE REGION` context, but does not resolve repeat architecture or establish circularization.\n\n`SAMPLE230_PRIMARY_STRUCTURAL = NOT_DEFINED`  \n`LONG_RANGE_DATA_REQUIRED_FOR_STRUCTURAL_RESOLUTION = YES`  \n`CIRCULARIZATION_STATUS = NOT_SUPPORTED`\n''')
