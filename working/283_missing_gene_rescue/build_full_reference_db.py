#!/usr/bin/env python3
from Bio import SeqIO
from pathlib import Path
import csv
out=Path('working/283_missing_gene_rescue'); refs=['references/co784_mitofinder/MG020774.1.gb','references/co784_mitofinder/OR398489.1.gb','references/co784_mitofinder/NC_045110.1.gb','references/co784_mitofinder/OP572192.1.gb']
aa=[]; rr=[]; meta=[]
for path in refs:
 for rec in SeqIO.parse(path,'genbank'):
  for i,f in enumerate(rec.features):
   if f.type not in ('CDS','rRNA'):continue
   gene=(f.qualifiers.get('gene') or [''])[0]
   product=(f.qualifiers.get('product') or [''])[0]
   if f.type=='CDS':
    gene=gene.upper()
    gene={'COI':'COX1','CO1':'COX1','COII':'COX2','CO2':'COX2','COIII':'COX3','CO3':'COX3','COB':'CYTB'}.get(gene,gene)
    tr=(f.qualifiers.get('translation') or [''])[0].replace(' ','').replace('\n','')
    if gene and tr:
     ident=f'{rec.id}|{gene}|aa';aa.append((ident,tr));meta.append([ident,path,rec.id,rec.description,gene,len(tr),'CDS translation from annotated GenBank'])
   else:
    ident=f'{rec.id}|{product}|rRNA';rr.append((ident,str(f.extract(rec.seq)).upper()))
with (out/'all_reference_pcg_proteins.fasta').open('w') as f:
 for n,s in aa:f.write(f'>{n}\n{s}\n')
with (out/'reference_rrnas.fasta').open('w') as f:
 for n,s in rr:f.write(f'>{n}\n{s}\n')
with (out/'all_reference_pcg_provenance.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['probe_id','reference_path','accession','description','gene','protein_length_aa','source']);w.writerows(meta)
print(len(aa),len(rr))
