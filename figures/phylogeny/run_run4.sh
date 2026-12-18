#!/bin/bash
# IQ-TREE 2.0.7 sobre run4/ (92 táxons): 1) ModelFinder + busca; 2) mais 4 buscas independentes (nt12 e aa) com o
# mesmo esquema; 3) aminoácidos com modelo de mistura de sítios (PMSF, mtZOA+C20+F+G), guiado pela melhor árvore aa.
# aa usa -safe (underflow numérico já visto com 55 táxons). Uso: bash figures/phylogeny/run_run4.sh
cd "$(dirname "$0")/run4" || exit 1
T=6
SUP="-B 1000 -alrt 1000"
run() { local p=$1; shift; iqtree2 "$@" -T $T --prefix $p > $p.stdout 2>&1; echo "$p exit $? $(date +%H:%M)"; }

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
best=$(for f in aa.log aa_s[1-4].log; do echo "$(grep 'BEST SCORE FOUND' $f | awk '{print $NF}') ${f%.log}"; done |
       sort -gr | head -1 | awk '{print $2}')
echo "melhor aa: $best"
run aa_pmsf -safe -s aa.fasta -m mtZOA+C20+F+G -ft $best.treefile $SUP -seed 20261203
echo concluido
