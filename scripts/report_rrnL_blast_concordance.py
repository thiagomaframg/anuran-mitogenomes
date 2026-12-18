#!/usr/bin/env python3
from pathlib import Path
import csv

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'reports/rrnL_core_nt_blast_20261007'
expected={
 'sample79_rrnL':'Sphaenorhynchus palustris','sample164_rrnL':'Chiasmocleis schubarti',
 'sample211_rrnL':'Trachycephalus mesophaeus','sample230_rrnL':'Nyctimantis brunoi',
 'sample269_rrnL':'Chiasmocleis gnoma','sample283_rrnL':'Phyllodytes maculosus',
 'sample284_rrnL':'Phyllodytes melanomystax','sample322_rrnL':'Thoropa miliaris',
 'sample341_rrnL':'Dasypops schirchi','sample342_rrnL':'Stereocyclops incrassatus',
 'sample348_rrnL':'Chiasmocleis veracruz','sample355_rrnL':'Stereocyclops histrio'}
with (OUT/'rrnL_blast_top5_species.tsv').open() as h: rows=list(csv.DictReader(h,delimiter='\t'))
for r in rows:
 r['partial_alignment']='YES' if float(r['qcovs'])<100 or int(r['qstart'])>1 or int(r['qend'])<int(r['qlen']) else 'NO'
 r['expected_species']=expected[r['qseqid']]
 r['expected_species_in_top5']='YES' if any(x['qseqid']==r['qseqid'] and x['resolved_species']==r['expected_species'] for x in rows) else 'NO'
fields=list(rows[0])+['partial_alignment','expected_species','expected_species_in_top5']
with (OUT/'rrnL_blast_top5_species_for_report.tsv').open('w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)

with (OUT/'rrnL_blast_concordance.tsv').open('w',newline='') as h:
 fields2=['qseqid','expected_species','expected_species_in_top5','top_species','top_accession','top_bitscore','top_pident','top_qcovs','top_evalue','expected_best_accession','expected_best_bitscore','expected_best_pident','expected_best_qcovs','interpretation']
 w=csv.DictWriter(h,fieldnames=fields2,delimiter='\t');w.writeheader()
 for q, exp in expected.items():
  rs=[x for x in rows if x['qseqid']==q]; top=rs[0] if rs else {}
  er=[x for x in rs if x['resolved_species']==exp]
  eb=er[0] if er else {}
  if er: interp='expected species present among five best resolved species'
  else: interp='expected species absent from five best resolved species; this does not establish misidentification'
  w.writerow({'qseqid':q,'expected_species':exp,'expected_species_in_top5':'YES' if er else 'NO',
   'top_species':top.get('resolved_species',''),'top_accession':top.get('saccver',''),'top_bitscore':top.get('bitscore',''),
   'top_pident':top.get('pident',''),'top_qcovs':top.get('qcovs',''),'top_evalue':top.get('evalue',''),
   'expected_best_accession':eb.get('saccver',''),'expected_best_bitscore':eb.get('bitscore',''),
   'expected_best_pident':eb.get('pident',''),'expected_best_qcovs':eb.get('qcovs',''),'interpretation':interp})

with (OUT/'rrnL_blast_concordance.md').open('w') as h:
 h.write('# rrnL/16S local-core concordance\n\n')
 h.write('The expected species is compared descriptively with the five best **resolved** species per query. Absence from this local top-five list or a higher-scoring congener is not treated as evidence of sample misidentification. No universal 16S taxonomic threshold was applied.\n\n')
 for q,exp in expected.items():
  rs=[x for x in rows if x['qseqid']==q]; er=[x for x in rs if x['resolved_species']==exp]
  top=rs[0] if rs else None
  h.write(f"- `{q}` expected **{exp}**; top hit **{top['resolved_species']}** ({top['saccver']})" if top else f"- `{q}` has no resolved hit")
  if er: h.write(f"; expected species is present at rank {rs.index(er[0])+1}.\n")
  else: h.write('; expected species is not among the five resolved species; interpret as database/topology coverage limitation, not proof of an identification error.\n')
