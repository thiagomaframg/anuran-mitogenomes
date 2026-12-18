#!/usr/bin/env python3
from pathlib import Path
import csv

ROOT = Path(__file__).resolve().parents[1]
RAW = Path('/data/reads/mitogenomas/anuros/rawdata')
MANIFEST = ROOT / 'metadata' / 'sample_manifest.tsv'
ORDER = ['79','164','211','230','269','283','284','322','341','342','348','355']
OUT = ROOT / 'reports' / 'raw_reads_sample_mapping.tsv'

rows = {}
with MANIFEST.open() as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        sid = r['biological_code']
        if sid not in ORDER:
            continue
        # The authoritative manifest identifies the sequencing run. Prefer the
        # rawdata copy for CO784; retain the manifest path for CO065 because
        # those original files are stored outside the designated rawdata dir.
        rid = r['sequencing_sample']
        r1_raw = RAW / f'{rid}_1.fq.gz'
        r2_raw = RAW / f'{rid}_2.fq.gz'
        if r1_raw.exists() and r2_raw.exists():
            r1, r2 = r1_raw, r2_raw
            source = 'sample_manifest.tsv;filename_explicit_sample_id;rawdata'
            note = 'Manifest-confirmed; rawdata gzip pair selected over duplicate/uncompressed alternatives.'
        else:
            r1, r2 = Path(r['R1']), Path(r['R2'])
            source = 'sample_manifest.tsv;documented_manifest_path'
            note = 'Manifest-confirmed, but files are outside designated rawdata directory.'
        status = 'CONFIRMED' if r1.exists() and r2.exists() else 'MISSING'
        rows[sid] = {
            'sample': sid, 'species': r['species'], 'R1_path': str(r1),
            'R2_path': str(r2), 'R1_basename': r1.name, 'R2_basename': r2.name,
            'mapping_source': source, 'mapping_status': status, 'notes': note,
        }

OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open('w', newline='') as fh:
    fields = ['sample','species','R1_path','R2_path','R1_basename','R2_basename',
              'mapping_source','mapping_status','notes']
    w = csv.DictWriter(fh, fieldnames=fields, delimiter='\t')
    w.writeheader()
    for sid in ORDER:
        w.writerow(rows[sid])
print(OUT)
