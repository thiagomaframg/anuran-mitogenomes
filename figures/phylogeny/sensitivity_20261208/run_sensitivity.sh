#!/bin/bash
# Mesmo protocolo de ../run_run4.sh e ../run_pmsf_seeds.sh nos três conjuntos da análise de sensibilidade:
# nt12 e aa com ModelFinder + mais 4 buscas com o mesmo esquema; PMSF (mtZOA+C20+F+G) guiado pela melhor árvore aa,
# mais 4 buscas com os mesmos perfis de sítio. IQ-TREE 2.0.7. Diferenças: 4 threads por busca e fila limitada
# (servidor compartilhado). Uso: bash figures/phylogeny/sensitivity_20261208/run_sensitivity.sh
cd "$(dirname "$0")" || exit 1
BASE=$PWD
SETS="poda ranoides poda_ranoides"
T=4
SUP="-B 1000 -alrt 1000"

# run <conjunto> <prefixo> <argumentos do iqtree2>; não repete busca já concluída
run() {
  local s=$1 p=$2
  shift 2
  cd "$BASE/$s" || return 1
  if grep -q "Date and Time:" "$p.log" 2>/dev/null && [ -s "$p.treefile" ]; then return 0; fi
  nice -n 10 iqtree2 "$@" -T $T --prefix "$p" > "$p.stdout" 2>&1
  echo "$s/$p exit $? $(date +%H:%M)"
}
pool() { while [ "$(jobs -rp | wc -l)" -ge "$1" ]; do wait -n; done; }
best() {  # melhor busca entre os prefixos dados (maior verossimilhança)
  for p in "$@"; do echo "$(grep 'BEST SCORE FOUND' "$p.log" | awk '{print $NF}') $p"; done |
    LC_ALL=C sort -gr | head -1 | awk '{print $2}'  # LC_ALL=C: no locale pt, sort -g descartava as casas decimais
}

for s in $SETS; do
  pool 6; run $s nt12 -s nt12.fasta -p nt12.partitions.nex -m MFP+MERGE $SUP -seed 20261203 &
  pool 6; run $s aa -safe -s aa.fasta -p aa.partitions.nex -m MFP+MERGE -msub mitochondrial $SUP -seed 20261203 &
done
wait
for seed in 1 2 3 4; do
  for s in $SETS; do
    pool 6; run $s nt12_s$seed -s nt12.fasta -p nt12.best_scheme.nex $SUP -seed $seed &
    pool 6; run $s aa_s$seed -safe -s aa.fasta -p aa.best_scheme.nex $SUP -seed $seed &
  done
done
wait
for s in $SETS; do
  ( cd "$s" || exit 1
    for m in nt12 aa; do
      b=$(best $m ${m}_s1 ${m}_s2 ${m}_s3 ${m}_s4)
      echo "$s melhor $m: $b"
      cp "$b.treefile" ${m}_best.treefile
    done )
done
# PMSF: cerca de 4 GB por busca enquanto os perfis são calculados
for s in $SETS; do
  pool 3; run $s aa_pmsf -safe -s aa.fasta -m mtZOA+C20+F+G -ft aa_best.treefile $SUP -seed 20261203 &
done
wait
for seed in 1 2 3 4; do
  for s in $SETS; do
    pool 6; run $s aa_pmsf_s$seed -safe -s aa.fasta -m mtZOA+C20+F+G -fs aa_pmsf.sitefreq $SUP -seed $seed &
  done
done
wait
for s in $SETS; do
  ( cd "$s" || exit 1
    b=$(best aa_pmsf aa_pmsf_s1 aa_pmsf_s2 aa_pmsf_s3 aa_pmsf_s4)
    echo "$s melhor pmsf: $b"
    cp "$b.treefile" aa_pmsf_best.treefile )
done
echo concluido
