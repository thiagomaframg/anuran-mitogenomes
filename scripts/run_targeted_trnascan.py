#!/usr/bin/env python3
"""Targeted existing-sequence tRNAscan-SE audit; never edits final records."""
from pathlib import Path
import subprocess, shutil, csv, hashlib
from Bio import SeqIO

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'working/targeted_trnascan_20261006'; OUT.mkdir(parents=True,exist_ok=True)
TARGETS={
 79:('Sphaenorhynchus_palustris','artemis_ready/all_species/079_Sphaenorhynchus_palustris.fasta',True),
 164:('Chiasmocleis_schubarti','artemis_ready/all_species/164_Chiasmocleis_schubarti.fasta',False),
 211:('Trachycephalus_mesophaeus','artemis_ready/all_species/211_Trachycephalus_mesophaeus.fasta',False),
 230:('Nyctimantis_brunoi','artemis_ready/all_species/230_Nyctimantis_brunoi.fasta',False),
 322:('Thoropa_miliaris_original_order','artemis_ready/sample322_original_order/Thoropa_miliaris_sample322_original_order_for_Artemis.fasta',False),
}
rows=[]
for sid,(name,src,circular) in TARGETS.items():
    rec=SeqIO.read(ROOT/src,'fasta'); seq=str(rec.seq).upper(); n=len(seq)
    work=OUT/f'{sid}_{name}_input.fasta'
    work.write_text(f'>{sid}_{name}_diagnostic_{"doubled" if circular else "single"}\n{seq+seq if circular else seq}\n')
    out=OUT/f'{sid}_{name}.out'; struct=OUT/f'{sid}_{name}.struct'; stats=OUT/f'{sid}_{name}.stats'
    cmd=['tRNAscan-SE','-M','vert','-I','-o',str(out),'-f',str(struct),'-m',str(stats),str(work)]
    p=subprocess.run(cmd,cwd=ROOT,text=True,capture_output=True)
    (OUT/f'{sid}_{name}.stderr').write_text(p.stderr); (OUT/f'{sid}_{name}.stdout').write_text(p.stdout)
    rows.append({'sample':sid,'source_fasta':src,'input_fasta':str(work.relative_to(ROOT)),'sequence_bp':n,'diagnostic_input_bp':len(seq+seq if circular else seq),'circular_context_doubled':'YES' if circular else 'NO','command':' '.join(cmd),'exit_code':p.returncode,'output':str(out.relative_to(ROOT)),'structure':str(struct.relative_to(ROOT)),'stats':str(stats.relative_to(ROOT)),'sequence_sha256':hashlib.sha256(seq.encode()).hexdigest()})
with (ROOT/'reports/targeted_trnascan_commands.tsv').open('w',newline='') as h:
    w=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
print('targeted runs',len(rows),'outputs',OUT)
for r in rows: print(r['sample'],r['exit_code'],r['output'])
