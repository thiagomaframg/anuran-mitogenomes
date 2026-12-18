#!/usr/bin/env python3
"""Gera validate_269.py a partir de scripts/validate_342_C035_circular_junction.py.

Só mudam entradas, destinos e rótulos. Critérios, limiares e comandos são os do ensaio formal da 342.
Acréscimos: insert_control da C010 (mesmo método de curate_342_unfiltered_structure.py) e a referência
CURRENT_CUT (corte atual do registro, suplementar; não entra na decisão).
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
src = (ROOT / "scripts/validate_342_C035_circular_junction.py").read_text()
src = src[:src.index("assessment=f'''")]


def sub(a, b, count=1):
    global src
    assert src.count(a) == count, (a, src.count(a))
    src = src.replace(a, b)


sub("ROOT=Path(__file__).resolve().parents[1]", f"ROOT=Path({str(ROOT)!r})")
sub("OUT=ROOT/'working/342_C035_circular_junction/run1'", "OUT=ROOT/'figures/rotation_check/269_junction_test/run1'")
sub("Unknown_CO784-001R0008", "Unknown_CO784-001R0003", 2)
sub("FA=ROOT/'pilot/Stereocyclops incrassatus/novoplasty_unfiltered_optimization/seed_A/k21Circularized_assembly_1_CO784_342_unfiltered_Seed_A_k21.fasta'",
    "FA=ROOT/'pilot/Chiasmocleis gnoma/novoplasty_unfiltered_optimization/seed_B/k21Circularized_assembly_1_CO784_269_unfiltered_Seed_B_k21.fasta'")
sub("assert len(seq)==16818", "assert len(seq)==16908")
sub("set(seq)<=set('ACGTN')", "set(seq)<=set('ACGTRYSWKMBDHVN')")  # como no script da 355 (há um R em 7635)
sub("candidate='C035',absolute_path", "candidate='C010',absolute_path")
# corte atual: posição 1 do registro atual = posição 9475 do contig
sub("refs={'JUNCTION':seq[-500:]+seq[:500], 'INTERNAL_CONTROL':seq[5500:6500]}",
    "refs={'JUNCTION':seq[-500:]+seq[:500], 'INTERNAL_CONTROL':seq[5500:6500], 'CURRENT_CUT':seq[8974:9974]}")
sub("C035 unchanged", "C010 unchanged")
insert_code = """insert_bam=ROOT/'pilot/Chiasmocleis gnoma/read_validation/C010/C010.sorted.bam'
def insert_control():
 byq=defaultdict(list)
 for line in run([SAM,'view','-F','3844',str(insert_bam)]).splitlines():
  p=line.split('\\t');byq[p[0]].append(dict(flag=int(p[1]),start=int(p[3])-1,mapq=int(p[4]),tlen=int(p[8])))
 normal=[]
 for q,rs in byq.items():
  if len(rs)!=2:continue
  l,r=sorted(rs,key=lambda x:x['start'])
  if all(x['flag']&2 and x['mapq']>=20 for x in rs) and not l['flag']&16 and r['flag']&16 and abs(l['tlen'])>0:normal.append(abs(l['tlen']))
 qs=np.quantile(normal,[.01,.5,.99])
 d=dict(pairs=len(normal),p01=float(qs[0]),median=float(qs[1]),p99=float(qs[2]),method='Existing C010 high-MAPQ primary proper FR pairs, one QNAME per pair')
 (OUT/'insert_control.json').write_text(json.dumps(d,indent=2));return d
insert=insert_control()"""
sub("insert=json.loads((ROOT/'working/342_structural_curation/insert_control.json').read_text())", insert_code)
sub("internal_C035_best_edit_distance", "internal_C010_best_edit_distance")
sub("candidate='C035',bp=16818", "candidate='C010',bp=16908")
sub("primary='C035',primary_confidence='HIGH'", "primary='C010',primary_confidence='MODERATE'")
sub("ROOT/'reports/342_circular_junction_validation.tsv'", "OUT/'junction_validation.tsv'")
sub("ROOT/'reports/342_C035_circular_junction_reads.tsv'", "OUT/'junction_reads.tsv'")
sub("ROOT/'reports/342_C035_circular_junction_specificity.tsv'", "OUT/'junction_specificity.tsv'")
sub("original_C035_boundary='6000/6001'", "original_C010_boundary='6000/6001'")
sub("ROOT/'reports/342_C035_circular_junction_internal_control.tsv'", "OUT/'internal_control.tsv'")
src += "print('STATUS',status,confidence,'control',ctrl)\n"
(HERE / "validate_269.py").write_text(src)
