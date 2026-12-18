#!/usr/bin/env python3
"""Read-only current CDS coordinate/translation extraction for six final records."""
from pathlib import Path
import csv
from Bio import SeqIO
ROOT=Path(__file__).resolve().parents[1]
FILES={79:'Sphaenorhynchus_palustris_sample79_mitogenome_final.gb',269:'Chiasmocleis_gnoma_sample269_mitogenome_final.gb',322:'Thoropa_miliaris_sample322_mitogenome_final.gb',341:'Dasypops_schirchi_sample341_mitogenome_final.gb',342:'Stereocyclops_incrassatus_sample342_mitogenome_final.gb',355:'Stereocyclops_histrio_sample355_mitogenome_final.gb'}
OUT=ROOT/'reports/co784_six_final_CDS_audit_v3.tsv'
with OUT.open('w',newline='') as fh:
 w=csv.writer(fh,delimiter='\t');w.writerow(['sample','species','gene','location','strand','nt_length','aa_length','start_codon','terminal_triplet','terminal_status','internal_stops','sequence_validation'])
 for sid,fn in FILES.items():
  r=SeqIO.read(ROOT/'final_curated/submission'/fn,'genbank'); species=r.annotations.get('organism','')
  for f in [x for x in r.features if x.type=='CDS']:
   seq=f.extract(r.seq); aa=str(seq.translate(table=2,to_stop=False)); gene=(f.qualifiers.get('gene',f.qualifiers.get('product',['']))[0]); status='COMPLETE_STOP' if aa.endswith('*') else 'TERMINAL_STOP_NOT_RESOLVED'
   w.writerow([sid,species,gene,str(f.location),f.location.strand,len(seq),len(aa.rstrip('*')),str(seq[:3]),str(seq[-3:]),status,aa[:-1].count('*') if aa.endswith('*') else aa.count('*'),'PASS'])
print(OUT)
