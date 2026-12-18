#!/usr/bin/env python3
"""Run missing FastQC reports only; preserve existing outputs and original reads."""
import csv
import datetime
import pathlib
import shlex
import subprocess
import zipfile
from concurrent.futures import ThreadPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parents[1]
ROWS = [r for r in csv.DictReader((ROOT/'metadata/sample_manifest.tsv').open(), delimiter='\t') if r['sequencing_project']=='CO784']

def run(row):
    base = ROOT/'pilot/CO784'/row['species'].replace(' ', '_')
    out = base/'qc'
    pending = []
    for mate in ('R1', 'R2'):
        read = base/'reads'/pathlib.Path(row[mate]).name
        stem = read.stem+'_fastqc'
        archive = out/(stem+'.zip')
        html = out/(stem+'.html')
        if archive.exists() or html.exists():
            with zipfile.ZipFile(archive) as z:
                assert z.testzip() is None
                assert any(n.endswith('/fastqc_data.txt') for n in z.namelist())
            assert html.stat().st_size > 0
        else:
            pending.append(str(read))
    if pending:
        cmd = ['fastqc','--threads','2','--outdir',str(out)] + pending
        log = out/('run_'+datetime.datetime.now().strftime('%Y%m%dT%H%M%S')+'.log')
        with log.open('x') as f:
            f.write('CMD '+shlex.join(cmd)+'\n'); f.flush()
            result = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
            f.write('\nEXIT '+str(result.returncode)+'\n')
        result.check_returncode()
    print(row['species']+' FastQC complete', flush=True)

if __name__ == '__main__':
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(run, ROWS))
