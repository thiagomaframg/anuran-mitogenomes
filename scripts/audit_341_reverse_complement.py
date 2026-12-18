#!/usr/bin/env python3
"""Verify rejected RC alternatives with full IUPAC complement semantics."""
import csv
from pathlib import Path
from collections import Counter,defaultdict
from Bio import SeqIO
import edlib
ROOT=Path(__file__).resolve().parents[1]
inv={r['candidate']:r for r in csv.DictReader(open(ROOT/'reports/341_candidate_inventory.tsv'),delimiter='\t')}
rows=[]
for p in csv.DictReader(open(ROOT/'reports/341_rotation_aware_comparison.tsv'),delimiter='\t'):
 a=str(SeqIO.read(inv[p['candidate_A']]['absolute_path'],'fasta').seq).upper()
 b=str(SeqIO.read(inv[p['candidate_B']]['absolute_path'],'fasta').seq.reverse_complement()).upper()
 ix=defaultdict(list)
 for j in range(len(b)-30):ix[b[j:j+31]].append(j)
 votes=Counter((j-i)%len(b) for i in range(0,len(a)-31,50) for j in ix.get(a[i:i+31],[]))
 offsets=[o for o,n in votes.most_common(12)] or [0]
 distances=[(edlib.align(a,b[o:]+b[:o],mode='NW')['editDistance'],o) for o in offsets]
 d,o=min(distances);assert d>int(p['mismatches'])+int(p['indel_bp'])
 rows.append(dict(candidate_A=p['candidate_A'],candidate_B=p['candidate_B'],orientation='REVERSE_COMPLEMENT',IUPAC_complement='COMPLETE',seed_offsets_tested=str(offsets),best_tested_offset=o,edit_distance=d,interpretation='Rejected; forward full alignment is better; no forward comparisons repeated'))
with open(ROOT/'working/341_structural_curation/reverse_complement_audit.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
print(rows)
