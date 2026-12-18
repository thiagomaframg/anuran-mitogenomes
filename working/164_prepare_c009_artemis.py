#!/usr/bin/env python3
"""Create Artemis working copies for C009 without modifying its source files."""
from pathlib import Path
import csv, hashlib, shutil, statistics
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation

root=Path.cwd()
src=root/'pilot/Chiasmocleis schubarti/novoplasty_unfiltered_optimization/seed_A/k21Contigs_1_CO784_164_unfiltered_Seed_A_k21.fasta'
gff=root/'working/164_mitofinder_gene_content/G02/run2/sample164_G02_C009_gene_content/sample164_G02_C009_gene_content_tmp/sample164_G02_C009_gene_content_mtDNA_contig_raw.gff'
outdir=root/'artemis_ready/sample164'; outdir.mkdir(parents=True,exist_ok=True)
fa=outdir/'Chiasmocleis_schubarti_sample164_for_Artemis.fasta'
gb=outdir/'Chiasmocleis_schubarti_sample164_for_Artemis.gb'
record=next(SeqIO.parse(src,'fasta')); sequence=str(record.seq).upper(); n=len(sequence)
seqsha=hashlib.sha256(sequence.encode()).hexdigest()
shutil.copyfile(src,fa)

features=[]
for line in gff.read_text().splitlines():
    if not line or line.startswith('#'): continue
    c=line.split('\t'); name=c[8].split(';')[0]; start=int(c[3]); end=int(c[4]); strand=c[6]
    if start<1 or end>n or end<start: raise SystemExit(f'Invalid GFF bounds: {line}')
    if name in {'ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB'}: key='CDS'
    elif name in {'rrnS','rrnL'}: key='rRNA'
    elif name.startswith('tRNA-'): key='tRNA'
    else: raise SystemExit(f'Unknown C009 gene label {name}')
    loc=FeatureLocation(start-1,end,strand=1 if strand=='+' else -1)
    extracted=str(loc.extract(record.seq)).upper()
    quals={'gene':[name],'note':['Transferred without coordinate change from C009-specific MitoFinder GFF; verify manually in Artemis.']}
    if key=='CDS':
        if len(extracted)%3: raise SystemExit(f'CDS not divisible by 3: {name}')
        trans=str(Seq(extracted).translate(table=2,cds=False))
        internal=trans[:-1].count('*')
        if internal: raise SystemExit(f'Internal stop in {name}: {internal}')
        quals['product']=[name if name!='CYTB' else 'cytochrome b']
        quals['transl_table']=['2']
        quals['translation']=[trans.rstrip('*')]
        category='PCG'; terminal=extracted[-3:]
    elif key=='rRNA':
        quals['product']=['12S ribosomal RNA' if name=='rrnS' else '16S ribosomal RNA']
        category='rRNA'; terminal='NA'; internal='NA'
    else:
        quals['product']=[name.replace('tRNA-','tRNA-')]
        category='tRNA'; terminal='NA'; internal='NA'
    features.append((SeqFeature(loc,type=key,qualifiers=quals),{'gene':name,'type':category,'start':start,'end':end,'strand':strand,'length':end-start+1,'internal_stops':internal,'terminal_sequence':terminal,'crosses_record_boundary':'NO','validation':'PASS'}))

counts={k:sum(1 for _,x in features if x['type']==k) for k in ['PCG','rRNA','tRNA']}
names=[x['gene'] for _,x in features]
if counts!={'PCG':13,'rRNA':2,'tRNA':22} or len(names)!=37 or len(set(names))!=37:
    raise SystemExit(f'Canonical inventory failed: {counts}, names={len(names)}/{len(set(names))}')

gbrec=record[:]
gbrec.id='.'; gbrec.name='sample164_C009'; gbrec.description='Chiasmocleis schubarti mitochondrial candidate C009; manual Artemis curation copy'
gbrec.annotations={'molecule_type':'DNA','data_file_division':'UNA','date':'19-SEP-2026','accession':'.','source':'Chiasmocleis schubarti','organism':'Chiasmocleis schubarti','taxonomy':[],'comment':[
 'PURPOSE = MANUAL_ARTEMIS_CURATION.',
 'COMPLETE_CANONICAL_GENE_COMPLEMENT = YES (37 annotations: 13 PCGs, 2 rRNAs, 22 tRNAs; diagnostic C009-specific MitoFinder GFF).',
 'COMPLETE_MOLECULAR_TOPOLOGY = UNRESOLVED; bases are displayed in linear coordinate space only; biological linearity is not asserted.',
 'CIRCULARIZATION = NOT ESTABLISHED.',
 'STRUCTURAL WARNING: repetitive/alternative assembly context at C009 transitions after 7632 and 14529; inspect in Artemis. Both transitions have PE150 spanning-read support in the C009-specific BAM, but copy-number/topology across competing assembly hypotheses remains unresolved.',
 'The terminal noncoding tail has a coverage decline; final 21 nt include the only zero-coverage position. All annotated canonical genes lie outside low-coverage segments.',
 f'Source C009 sequence SHA256 (uppercase normalized) = {seqsha}. No sequence, coordinate, or boundary changes were made.'
]}
gbrec.features=[SeqFeature(FeatureLocation(0,n),type='source',qualifiers={'organism':['Chiasmocleis schubarti'],'organelle':['mitochondrion'],'mol_type':['genomic DNA'],'note':['C009 single-contig candidate; manual curation representation, topology unresolved.']})]
gbrec.features.extend(x[0] for x in features)
SeqIO.write(gbrec,gb,'genbank')

# Round-trip checks on written working files.
fr=next(SeqIO.parse(fa,'fasta')); gr=next(SeqIO.parse(gb,'genbank'))
assert str(fr.seq).upper()==sequence and str(gr.seq).upper()==sequence
assert len(gr.seq)==n
seen=[]; validate=[]
for f,x in zip(gr.features[1:], [r[1] for r in features]):
    extr=str(f.extract(gr.seq)).upper(); original=str(FeatureLocation(x['start']-1,x['end'],strand=1 if x['strand']=='+' else -1).extract(record.seq)).upper()
    if extr!=original: raise SystemExit(f"Feature roundtrip mismatch {x['gene']}")
    seen.append(x['gene']); validate.append(x)
if len(validate)!=37: raise SystemExit(f'Feature count {len(validate)}')

prep=root/'reports/164_C009_Artemis_preparation.tsv'
with prep.open('w',newline='') as h:
    w=csv.DictWriter(h,fieldnames=['sample','species','candidate','source_fasta','source_gff','source_bam','sequence_sha256','fasta_copy','genbank_copy','bp','PCGs','rRNAs','tRNAs','canonical_genes','PCG_internal_stops','features_validated','sequence_changes','boundary_changes','topology_asserted','purpose','status'],delimiter='\t'); w.writeheader()
    w.writerow({'sample':164,'species':'Chiasmocleis schubarti','candidate':'C009','source_fasta':str(src.resolve()),'source_gff':str(gff.resolve()),'source_bam':str((root/'pilot/Chiasmocleis schubarti/read_validation/C009/C009.sorted.bam').resolve()),'sequence_sha256':seqsha,'fasta_copy':str(fa.relative_to(root)),'genbank_copy':str(gb.relative_to(root)),'bp':n,'PCGs':counts['PCG'],'rRNAs':counts['rRNA'],'tRNAs':counts['tRNA'],'canonical_genes':37,'PCG_internal_stops':0,'features_validated':'37/37 sequence extraction; bounds valid','sequence_changes':'NONE','boundary_changes':'NONE','topology_asserted':'NO; unresolved/nonassertive representation','purpose':'MANUAL_ARTEMIS_CURATION','status':'ARTEMIS_RESCUE_READY_WITH_STRUCTURAL_WARNING'})
print('created',fa,gb,'sha',seqsha,'counts',counts,'features',len(validate),'length',n)
