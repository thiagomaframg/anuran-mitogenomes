#!/usr/bin/env python3
from pathlib import Path
from Bio import SeqIO
import hashlib,csv
root=Path.cwd(); out=root/'working/283_missing_gene_rescue'; records=[]; rows=[]
paths=sorted(set(Path('pilot/Phyllodytes maculosus').rglob('*'))|set(Path('pilot/CO784/Phyllodytes_maculosus').rglob('*')))
for path in paths:
 if not path.is_file() or path.suffix.lower() not in {'.fa','.fasta','.fna'}:continue
 try:
  for i,r in enumerate(SeqIO.parse(path,'fasta'),1):
   seq=str(r.seq).upper(); sha=hashlib.sha256(seq.encode()).hexdigest(); ident=f'EXIST{i}_{sha[:12]}_{len(records)}'
   records.append((ident,seq)); rows.append([ident,str(path.resolve()),r.id,r.description,len(seq),sha,sum(c not in 'ACGT' for c in seq)])
 except Exception:pass
with (out/'existing_sample283_sequences.fasta').open('w') as f:
 for n,s in records:f.write(f'>{n}\n{s}\n')
with (out/'existing_sample283_sequences.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['sequence_key','absolute_path','header','description','bp','sequence_sha256','ambiguous_bases']);w.writerows(rows)
print('records',len(records),'files',len(set(r[1] for r in rows)))
