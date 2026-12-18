#!/usr/bin/env python3
"""Summarize existing rrnS BLAST output; collapse subjects and local names."""
from pathlib import Path
import csv, re
from collections import defaultdict
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'reports/rrnS_core_nt_blast_20261007'
fields='qseqid sseqid saccver staxids sscinames pident length qlen qstart qend sstart send evalue bitscore qcovs qcovhsp stitle'.split()
syn={'Phrynohyas venulosa':'Trachycephalus venulosus','Trachycephalus venulosus':'Trachycephalus venulosus','Aparasphenodon brunoi':'Nyctimantis brunoi'}
def sp(title):
 m=re.match(r'^([A-Z][A-Za-z-]+) ([a-z][A-Za-z-]+)(?:\s|$)',title or '')
 return f'{m.group(1)} {m.group(2)}' if m else 'UNRESOLVED'
rows=[]
raw=OUT/'rrnS_blast_raw.tsv'
if not raw.exists() or raw.stat().st_size==0: raise SystemExit('rrnS raw BLAST output is absent or empty')
for line in raw.read_text().splitlines():
 v=line.split('\t')
 if len(v)!=len(fields): continue
 d=dict(zip(fields,v)); d['pident']=float(d['pident']); d['bitscore']=float(d['bitscore']); d['qcovs']=float(d['qcovs']); d['qcovhsp']=float(d['qcovhsp']); d['length']=int(d['length']); rows.append(d)
byq=defaultdict(list)
for d in rows: byq[d['qseqid']].append(d)
def sortkey(d): return (-d['bitscore'],-d['qcovs'],-d['pident'],-d['length'])
out=[]
for q,rr in byq.items():
 bys=defaultdict(list)
 for d in rr: bys[d['saccver']].append(d)
 best=[]
 for acc,hs in bys.items():
  b=sorted(hs,key=sortkey)[0].copy(); b['literal_species']=sp(b['stitle']); b['harmonized_species']=syn.get(b['literal_species'],b['literal_species']); b['harmonization_source']='documented local taxid 213803' if b['literal_species']=='Phrynohyas venulosa' else ('references/reference_manifest.tsv; references/ncbi_summaries.json' if b['saccver']=='AY843567.1' else 'NONE'); best.append(b)
 best.sort(key=sortkey); seen=set(); rank=0
 for b in best:
  if b['harmonized_species']=='UNRESOLVED' or b['harmonized_species'] in seen: continue
  seen.add(b['harmonized_species']); rank+=1
  if rank<=5: b['rank_harmonized']=rank; out.append(b)
of=fields+['literal_species','harmonized_species','harmonization_source','rank_harmonized']
with (OUT/'rrnS_blast_top5_species_harmonized.tsv').open('w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=of,delimiter='\t'); w.writeheader(); w.writerows(out)
print(len(rows),len(out))
