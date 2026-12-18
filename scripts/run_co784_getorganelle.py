#!/usr/bin/env python3
import csv, pathlib, subprocess, datetime, shlex

ROOT = pathlib.Path(__file__).resolve().parents[1]
GO = '/home/thiagomafra/bin/anaconda3/envs/getOrganelle/bin/get_organelle_from_reads.py'
rows = [r for r in csv.DictReader((ROOT/'metadata/sample_manifest.tsv').open(), delimiter='\t') if r['sequencing_project']=='CO784']
for row in rows:
    species = row['species'].replace(' ', '_')
    base = ROOT/'pilot/CO784'/species
    r1 = base/'reads'/pathlib.Path(row['R1']).name
    r2 = base/'reads'/pathlib.Path(row['R2']).name
    out = base/'getorganelle'/'run1'
    out.mkdir(parents=True, exist_ok=True)
    if (out/'get_org.log').exists() or any(out.glob('*.fasta')):
        print('SKIP existing', species)
        continue
    cmd = [GO, '-1', str(r1), '-2', str(r2), '-F', 'animal_mt', '-o', str(out), '-R', '10', '-k', '21,45,65,85,105', '--reduce-reads-for-coverage', '500', '--prefix', 'co784_']
    log = out/'command.log'
    log.write_text('DATE '+datetime.datetime.now().isoformat()+'\nCMD '+shlex.join(cmd)+'\n')
    print(shlex.join(cmd), flush=True)
    with log.open('a') as f:
        subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, check=False)
