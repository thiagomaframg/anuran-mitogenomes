#!/usr/bin/env python3
from pathlib import Path
import hashlib
ROOT=Path('/home/thiagomafra/projetos/mitogenomas/anuros/mitogenome_pipeline')
fa=ROOT/'pilot/Phyllodytes maculosus/novoplasty_unfiltered_optimization/seed_B/k33Contigs_1_CO784_283_unfiltered_Seed_B_k33.fasta'
out=ROOT/'working/283_repeat_origin'
lines=fa.read_text().splitlines(); seq=''.join(x.strip() for x in lines if not x.startswith('>')).upper()
# One-based region definitions from the sequence/TRF exact-period scan.
parts={
 'REGION_A_unique_gene_bearing_1_12092':(1,12092),
 'REGION_B_pre_repeat_transition_12093_12310':(12093,12310),
 'REGION_C_exact_tandem_array_12311_22000':(12311,22000),
 'REGION_D_terminal_nonrepeat_22001_22006':(22001,22006),
}
with (out/'283_C013_repeat_regions.fasta').open('w') as f:
 for name,(a,b) in parts.items(): f.write(f'>{name}\n{seq[a-1:b]}\n')
# Local diagnostic junction reference: 1,000 bp before the exact array + first 200 bp.
left_start=11311; boundary=12310; right_end=12510
junction=seq[left_start-1:boundary]+seq[boundary:right_end]
assert len(junction)==1200 and junction[1000:]==seq[boundary:right_end]
with (out/'283_C013_unique_to_repeat_junction.fasta').open('w') as f:
 f.write('>C013_11311-12310_unique_plus_12311-12510_repeat boundary0=1000\n')
 for i in range(0,len(junction),80): f.write(junction[i:i+80]+'\n')
with (out/'283_region_definitions.tsv').open('w') as f:
 f.write('region\tstart_1based\tend_1based\tlength\tsha256\tsequence_role\n')
 for name,(a,b) in parts.items():
  s=seq[a-1:b]; f.write(f'{name}\t{a}\t{b}\t{len(s)}\t{hashlib.sha256(s.encode()).hexdigest()}\tderived diagnostic extraction only\n')
 f.write(f'UNIQUE_TO_REPEAT_TEST\t{left_start}\t{right_end}\t{len(junction)}\t{hashlib.sha256(junction.encode()).hexdigest()}\tderived in-silico junction reference; boundary after offset 1000\n')
print('len',len(seq),'junction',len(junction),'unique side',boundary-left_start+1,'repeat side',right_end-boundary,'SHA256',hashlib.sha256(junction.encode()).hexdigest())
