#!/usr/bin/env python3
from pathlib import Path
import csv, json, statistics, zipfile

ROOT = Path(__file__).resolve().parents[1]
MAP = ROOT / 'reports' / 'raw_reads_sample_mapping.tsv'
FASTP = ROOT / 'qc_raw_reads' / 'fastp'
FASTQC = ROOT / 'qc_raw_reads' / 'fastqc'
STATS = ROOT / 'reports' / 'co784_raw_read_statistics.tsv'
MD = ROOT / 'reports' / 'co784_raw_read_statistics.md'
SUMMARY = ROOT / 'reports' / 'co784_raw_read_summary.md'
ORDER = ['79','164','211','230','269','283','284','322','341','342','348','355']
OUTCOMES = {s: ('COMPLETE' if s in {'79','269','322','341','342','355'} else 'PARTIAL_STRUCTURALLY_AMBIGUOUS') for s in ORDER}

def fastqc_status(path):
    zips = list(FASTQC.glob(path.name.replace('.gz','').replace('.fq','').replace('.fastq','') + '_fastqc.zip'))
    if not zips:
        # FastQC preserves the full basename before _fastqc.
        zips = list(FASTQC.glob(path.name + '_fastqc.zip'))
    if not zips:
        return 'MISSING'
    statuses = []
    with zipfile.ZipFile(zips[0]) as z:
        name = next((n for n in z.namelist() if n.endswith('fastqc_data.txt')), None)
        if name:
            for line in z.read(name).decode(errors='replace').splitlines():
                if line.startswith('>>') and not line.startswith('>>END_MODULE'):
                    parts = line.split('\t')
                    if len(parts) > 1 and parts[1] in {'pass','warn','fail'}:
                        statuses.append(parts[1])
    if 'fail' in statuses: return 'FAIL'
    if 'warn' in statuses: return 'WARN'
    return 'PASS' if statuses else 'VALID'

rows=[]
with MAP.open() as fh:
    for m in csv.DictReader(fh, delimiter='\t'):
        sid=m['sample']
        d=json.load((FASTP/f'{sid}.json').open())['summary']['before_filtering']
        total_reads=int(d['total_reads']); pairs=total_reads//2
        rows.append({
            'sample':sid, 'species':m['species'], 'read_pairs':pairs,
            'total_reads':total_reads, 'total_bases':int(d['total_bases']),
            'total_Gb':int(d['total_bases'])/1e9,
            'R1_length_bp':d.get('read1_mean_length','NA'), 'R2_length_bp':d.get('read2_mean_length','NA'),
            'Q20_percent':d['q20_rate']*100, 'Q30_percent':d['q30_rate']*100,
            'GC_percent':d['gc_content']*100,
            'FastQC_R1_status':fastqc_status(Path(m['R1_path'])),
            'FastQC_R2_status':fastqc_status(Path(m['R2_path'])),
            'mitogenome_outcome':OUTCOMES[sid],
        })
rows.sort(key=lambda x: ORDER.index(x['sample']))
fields=['sample','species','read_pairs','total_reads','total_bases','total_Gb','R1_length_bp','R2_length_bp','Q20_percent','Q30_percent','GC_percent','FastQC_R1_status','FastQC_R2_status','mitogenome_outcome']
with STATS.open('w',newline='') as fh:
    w=csv.DictWriter(fh,fieldnames=fields,delimiter='\t'); w.writeheader(); w.writerows(rows)

def fmt(v, nd=2): return f'{v:.{nd}f}'
table=['| sample | species | read pairs | Gb | Q20 (%) | Q30 (%) | GC (%) | outcome |','|---:|---|---:|---:|---:|---:|---:|---|']
for r in rows:
    table.append(f"| {r['sample']} | {r['species']} | {r['read_pairs']:,} | {r['total_Gb']:.3f} | {r['Q20_percent']:.2f} | {r['Q30_percent']:.2f} | {r['GC_percent']:.2f} | {r['mitogenome_outcome']} |" )
with MD.open('w') as fh:
    fh.write('# CO784 raw read statistics\n\n')
    fh.write('Metrics are from fastp `before_filtering` for the original paired FASTQs. Q20/Q30 are percentages of bases with Phred >=20/30, not percentages of reads. FastQC statuses summarize module-level PASS/WARN/FAIL for the corresponding raw file.\n\n')
    fh.write('\n'.join(table)+'\n')

def group(rs):
    gb=[r['total_Gb'] for r in rs]; q30=[r['Q30_percent'] for r in rs]
    return len(rs), statistics.median(gb), min(gb), max(gb), statistics.median(q30), min(q30), max(q30)
allgb=[r['total_Gb'] for r in rows]; allpairs=[r['read_pairs'] for r in rows]; allq20=[r['Q20_percent'] for r in rows]; allq30=[r['Q30_percent'] for r in rows]; allgc=[r['GC_percent'] for r in rows]
complete=[r for r in rows if r['mitogenome_outcome']=='COMPLETE']; partial=[r for r in rows if r['mitogenome_outcome']!='COMPLETE']
with SUMMARY.open('w') as fh:
    fh.write('# CO784 raw read descriptive summary\n\n')
    fh.write('No inferential statistical testing or causal interpretation was performed.\n\n')
    fh.write(f"- Samples: {len(rows)}\n- Read pairs: min {min(allpairs):,}; max {max(allpairs):,}; mean {statistics.mean(allpairs):,.0f}; median {statistics.median(allpairs):,.0f}\n")
    fh.write(f"- Total reads: min {min(r['total_reads'] for r in rows):,}; max {max(r['total_reads'] for r in rows):,}; mean {statistics.mean(r['total_reads'] for r in rows):,.0f}; median {statistics.median(r['total_reads'] for r in rows):,.0f}\n")
    fh.write(f"- Total Gb: min {min(allgb):.3f}; max {max(allgb):.3f}; mean {statistics.mean(allgb):.3f}; median {statistics.median(allgb):.3f}\n")
    fh.write(f"- Q20: min {min(allq20):.2f}%; max {max(allq20):.2f}%; mean {statistics.mean(allq20):.2f}%; median {statistics.median(allq20):.2f}%\n")
    fh.write(f"- Q30: min {min(allq30):.2f}%; max {max(allq30):.2f}%; mean {statistics.mean(allq30):.2f}%; median {statistics.median(allq30):.2f}%\n")
    fh.write(f"- GC: min {min(allgc):.2f}%; max {max(allgc):.2f}%; mean {statistics.mean(allgc):.2f}%; median {statistics.median(allgc):.2f}%\n\n")
    for name,rs in [('COMPLETE',complete),('PARTIAL_STRUCTURALLY_AMBIGUOUS',partial)]:
        n,med,lo,hi,qmed,qlo,qhi=group(rs)
        fh.write(f"## {name}\n\n- n = {n}\n- median total Gb = {med:.3f} (range {lo:.3f}–{hi:.3f})\n- median Q30 = {qmed:.2f}% (range {qlo:.2f}–{qhi:.2f}%)\n\n")
print(STATS); print(MD); print(SUMMARY)
