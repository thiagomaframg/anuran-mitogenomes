#!/usr/bin/env python3
"""Create diagnostic gene probes from local amphibian mitogenome GenBanks."""
from Bio import SeqIO
from pathlib import Path
import csv, re

OUT = Path('working/283_missing_gene_rescue')
OUT.mkdir(parents=True, exist_ok=True)
refs = [
 'references/co784_mitofinder/MG020774.1.gb',
 'references/co784_mitofinder/OR398489.1.gb',
 'references/co784_mitofinder/NC_045110.1.gb',
 'references/co784_mitofinder/OP572192.1.gb',
]
missing_pcg = {'ND1','ND2','COX2','ATP8','ND3','CYTB'}
missing_trna = {'tRNA-Leu-UCN','tRNA-Ile','tRNA-Trp','tRNA-Asn','tRNA-Cys','tRNA-Tyr','tRNA-Ser-AGN','tRNA-Arg','tRNA-His','tRNA-Glu'}
gene_alias = {'COI':'COX1','CO1':'COX1','COII':'COX2','COIII':'COX3','COB':'CYTB','ND4L':'ND4L'}
records=[]; rows=[]
for path in refs:
    for rec in SeqIO.parse(path,'genbank'):
        for feat in rec.features:
            if feat.type not in {'CDS','tRNA'}: continue
            gene=(feat.qualifiers.get('gene') or [''])[0].upper()
            prod=(feat.qualifiers.get('product') or [''])[0]
            if feat.type=='CDS':
                gene=gene_alias.get(gene,gene)
                if gene not in missing_pcg: continue
                seq=str(feat.extract(rec.seq)).upper().replace('U','T')
                if len(seq)%3: seq=seq[:len(seq)//3*3]
                from Bio.Seq import Seq
                prot=str(Seq(seq).translate(table=2,to_stop=True))
                pid=f'{rec.id}|{gene}|nt'
                records.append((pid,seq)); records.append((f'{rec.id}|{gene}|aa',prot))
                rows.append([pid,path,rec.id,rec.description,gene,feat.location.strand,int(feat.location.start)+1,int(feat.location.end),len(seq),'PCG nucleotide probe'])
            else:
                # Normalize product/qualifier labels to canonical names.
                text=(prod+' '+gene+' '+str(feat.qualifiers.get('product',[''])[0])).lower()
                aa_match=re.search(r'trna[- ]([a-z]+)', text)
                aa=aa_match.group(1).capitalize() if aa_match else ''
                antic=(feat.qualifiers.get('anticodon') or [''])[0]
                if isinstance(antic,dict): antic=str(antic)
                ident='tRNA-'+aa
                if ident=='tRNA-Leu': ident='tRNA-Leu-UCN' if 'trnl1' in text or 'leu1' in text else 'tRNA-Leu-CUN'
                if ident=='tRNA-Ser': ident='tRNA-Ser-AGN' if ('trns1' in text or 'ser1' in text) else 'tRNA-Ser-UCN'
                if ident not in missing_trna: continue
                seq=str(feat.extract(rec.seq)).upper().replace('U','T')
                pid=f'{rec.id}|{ident}|trna'
                records.append((pid,seq))
                rows.append([pid,path,rec.id,rec.description,ident,feat.location.strand,int(feat.location.start)+1,int(feat.location.end),len(seq),'tRNA sequence probe; identity to be checked against synteny/anticodon'])
with (OUT/'missing_gene_probes.fasta').open('w') as f:
    for name,seq in records: f.write(f'>{name}\n{seq}\n')
with (OUT/'missing_gene_nucleotide_probes.fasta').open('w') as f:
    for name,seq in records:
        if name.endswith('|aa'): continue
        f.write(f'>{name}\n{seq}\n')
with (OUT/'missing_pcg_protein_probes.fasta').open('w') as f:
    for name,seq in records:
        if name.endswith('|aa'): f.write(f'>{name}\n{seq}\n')
with (OUT/'reference_query_provenance.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['probe_id','reference_path','accession','description','target_gene','strand','reference_start','reference_end','length_nt_or_aa','probe_type']);w.writerows(rows)
# Add C013 terminal gene-bearing sequence and its pre-repeat edge as recruitment probes.
c013_path=Path('pilot/Phyllodytes maculosus/novoplasty_unfiltered_optimization/seed_B/k33Contigs_1_CO784_283_unfiltered_Seed_B_k33.fasta')
c013=next(SeqIO.parse(c013_path,'fasta'))
with (OUT/'missing_gene_nucleotide_probes.fasta').open('a') as f:
    for name,start,end in [('C013_ND4L_edge',7988,8254),('C013_ND4_edge',8323,9645),('C013_ND5_edge',9812,11611),('C013_ND6_edge',11601,12092),('C013_pre_repeat_edge',11500,12310)]:
        # Coordinates in report are 1-based inclusive.
        f.write(f'>{name}\n{str(c013.seq[start-1:end])}\n')
print(f'probes={len(records)} provenance_rows={len(rows)} fasta={OUT}/missing_gene_probes.fasta')
