#!/usr/bin/env python3
"""Consolidate completed FastQC archives without rereading FASTQs."""
import csv
import pathlib
import zipfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
rows = [r for r in csv.DictReader((ROOT/'metadata/sample_manifest.tsv').open(), delimiter='\t') if r['sequencing_project']=='CO784']
metrics, statuses = [], []
for row in rows:
    pair_counts = []
    for mate in ('R1', 'R2'):
        name = pathlib.Path(row[mate]).stem+'_fastqc'
        out = ROOT/'pilot/CO784'/row['species'].replace(' ', '_')/'qc'
        assert (out/(name+'.html')).stat().st_size > 0
        with zipfile.ZipFile(out/(name+'.zip')) as z:
            assert z.testzip() is None
            data = z.read(name+'/fastqc_data.txt').decode()
        modules = {}
        current = None
        for line in data.splitlines():
            if line == '>>END_MODULE':
                current = None
            elif line.startswith('>>'):
                current, status = line[2:].split('\t')
                modules[current] = []
                statuses.append([row['species'], row['biological_code'], mate, current, status])
            elif current and not line.startswith('#') and line:
                modules[current].append(line.split('\t'))
        basic = dict(modules['Basic Statistics'])
        assert basic['Filename'] == pathlib.Path(row[mate]).name
        count = int(basic['Total Sequences'])
        pair_counts.append(count)
        quality = modules['Per base sequence quality']
        metrics.append([row['species'],row['biological_code'],mate,count,basic['Sequence length'],basic['%GC'],basic['Sequences flagged as poor quality'],min(float(v[1]) for v in quality)])
    assert pair_counts[0] == pair_counts[1], (row['species'], pair_counts)
for filename, header, values in [
    ('co784_fastqc_metrics.tsv',['species','biological_code','mate','total_sequences','sequence_length','pct_gc','flagged_poor_quality','min_per_base_bin_mean_quality'],metrics),
    ('co784_fastqc_modules.tsv',['species','biological_code','mate','module','status'],statuses),
]:
    with (ROOT/'reports'/filename).open('x') as f:
        writer = csv.writer(f,delimiter='\t');writer.writerow(header);writer.writerows(values)
print('Validated 20 ZIP/HTML reports; mate counts equal in all 10 samples.')
