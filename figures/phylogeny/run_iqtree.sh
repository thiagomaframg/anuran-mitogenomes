#!/bin/bash
# IQ-TREE 2.0.7 nas matrizes de run1/. Uso: bash figures/phylogeny/run_iqtree.sh [nt12]
# Sem argumento: nt, nt_no283ND6 e aa. Com "nt12": só a matriz sem a terceira posição dos códons.
set -euo pipefail
cd "$(dirname "$0")/${RUN:-run1}"   # RUN=run3: conjunto ampliado

COMMON=(-m MFP+MERGE -B 1000 -alrt 1000 -seed 20261203 -T 8)

if [ "${1:-}" = nt12 ]; then
  iqtree2 -s nt12.fasta -p nt12.partitions.nex "${COMMON[@]}" --prefix nt12 > nt12.stdout 2>&1
  echo concluido
  exit 0
fi

iqtree2 -s nt.fasta -p nt.partitions.nex "${COMMON[@]}" --prefix nt > nt.stdout 2>&1 &
p1=$!
iqtree2 -s nt_no283ND6.fasta -p nt_no283ND6.partitions.nex "${COMMON[@]}" --prefix nt_no283ND6 > nt_no283ND6.stdout 2>&1 &
p2=$!
iqtree2 -s aa.fasta -p aa.partitions.nex "${COMMON[@]}" -msub mitochondrial --prefix aa > aa.stdout 2>&1 &
p3=$!
wait $p1
wait $p2
wait $p3
echo concluido
