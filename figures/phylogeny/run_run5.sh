#!/bin/bash
# run5: mesmos 92 táxons e protocolo da run4 (run_run4.sh + run_pmsf_seeds.sh), com os GenBank atuais em 2026-12-24.
# 1) ModelFinder + busca; 2) mais 4 buscas (nt12, aa); 3) PMSF guiado pela melhor aa; 4) mais 4 buscas PMSF.
# A escolha da melhor busca usa LC_ALL=C (ver sensitivity_20261208/README.md). Uso: bash figures/phylogeny/run_run5.sh
export LC_ALL=C
cd "$(dirname "$0")/run5" || exit 1
T=6
SUP="-B 1000 -alrt 1000"
run() { local p=$1; shift; iqtree2 "$@" -T $T --prefix $p > $p.stdout 2>&1; echo "$p exit $? $(date +%H:%M)"; }
best() { for f in "$@"; do echo "$(grep 'BEST SCORE FOUND' $f.log | awk '{print $NF}') $f"; done | sort -gr | head -1 | awk '{print $2}'; }

for m in nt nt_no283ND6 nt12; do
  run $m -s $m.fasta -p $m.partitions.nex -m MFP+MERGE $SUP -seed 20261203 &
done
run aa -safe -s aa.fasta -p aa.partitions.nex -m MFP+MERGE -msub mitochondrial $SUP -seed 20261203 &
wait
for seed in 1 2 3 4; do
  run nt12_s$seed -s nt12.fasta -p nt12.best_scheme.nex $SUP -seed $seed &
  run aa_s$seed -safe -s aa.fasta -p aa.best_scheme.nex $SUP -seed $seed &
done
wait
b=$(best nt12 nt12_s1 nt12_s2 nt12_s3 nt12_s4); echo "melhor nt12: $b"; cp $b.treefile nt12_best.treefile
g=$(best aa aa_s1 aa_s2 aa_s3 aa_s4); echo "melhor aa (guia): $g"; cp $g.treefile aa_best.treefile
run aa_pmsf -safe -s aa.fasta -m mtZOA+C20+F+G -ft $g.treefile $SUP -seed 20261203
for seed in 1 2 3 4; do
  run aa_pmsf_s$seed -safe -s aa.fasta -m mtZOA+C20+F+G -fs aa_pmsf.sitefreq $SUP -seed $seed &
done
wait
b=$(best aa_pmsf aa_pmsf_s1 aa_pmsf_s2 aa_pmsf_s3 aa_pmsf_s4); echo "melhor pmsf: $b"; cp $b.treefile aa_pmsf_best.treefile
grep "BEST SCORE FOUND" nt.log nt_no283ND6.log nt12*.log aa*.log
echo concluido
