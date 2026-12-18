#!/usr/bin/env python3
"""Additional sequence-only documentation of flank repeats; no mapping."""
from pathlib import Path
import csv, edlib
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'working/342_C035_circular_junction/run1'
fa=ROOT/'pilot/Stereocyclops incrassatus/novoplasty_unfiltered_optimization/seed_A/k21Circularized_assembly_1_CO784_342_unfiltered_Seed_A_k21.fasta'
s=''.join(x for x in fa.read_text().splitlines() if not x.startswith('>')).upper()
def rc(x):return x.translate(str.maketrans('ACGTN','TGCAN'))[::-1]
rows=[]
for side,k,target in [('END',s[-500:],s[:-500]),('START',s[:500],s[500:])]:
 for ori,t in [('+',target),('-',rc(target))]:
  z=edlib.align(k,t,mode='HW',task='locations')
  rows.append(dict(test=side+'_500bp_against_non_source_C035',orientation=ori,query_bp=500,edit_distance=z['editDistance'],locations_in_excluded_target=str(z['locations']),interpretation='Best gapped alternative; edit distance is not nucleotide identity; source 500bp excluded'))
z=edlib.align(s[-500:],s[:500],mode='NW',task='locations')
rows.append(dict(test='END500_vs_START500',orientation='+',query_bp=500,edit_distance=z['editDistance'],locations_in_excluded_target=str(z['locations']),interpretation='Full-flank similarity, not anchor uniqueness'))
for side,flank in [('END',s[-500:]),('START',s[:500])]:
 events=[]
 for unit in range(1,31):
  for i in range(len(flank)-3*unit+1):
   motif=flank[i:i+unit];copies=1
   while flank[i+copies*unit:i+(copies+1)*unit]==motif:copies+=1
   if copies>=3 and copies*unit>=12:events.append((i+1,unit,copies))
 rows.append(dict(test=side+'_exact_tandem_screen',orientation='+',query_bp=500,edit_distance='NA',locations_in_excluded_target=str(events),interpretation='Motif lengths 1..30; at least 3 copies and 12bp; overlapping/nested calls, not biological copy number'))
with open(OUT/'flank_repeat_audit.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
for r in rows:print(r['test'],r['orientation'],r['edit_distance'],r['locations_in_excluded_target'][:250])


