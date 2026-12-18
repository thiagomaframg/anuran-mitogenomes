#!/bin/bash
# Teste aa da run3: a busca restrita padrão (run_test.sh run3) aborta com "numerical underflow" no IQ-TREE 2.0.7,
# com e sem -safe. Aqui a busca parte da árvore ML nt12 (que já tem Hylidae monofilética); tenta outras sementes
# se abortar. A restrição, a matriz e os modelos são os mesmos.
# Uso: bash figures/phylogeny/hylidae_test/run_test_aa_run3.sh
cd "$(dirname "$0")/run3" || exit 1
R=../../run3
for seed in 20261203 1 2 3; do
  if iqtree2 -safe -redo -s $R/aa.fasta -p $R/aa.best_scheme.nex -g constraint.nwk -t $R/nt12.treefile \
       -seed $seed -T 8 --prefix aa_constrained > aa_constrained.stdout 2>&1; then
    echo "busca restrita ok, semente $seed"
    cat $R/aa.treefile aa_constrained.treefile > aa_candidates.trees
    iqtree2 -safe -redo -s $R/aa.fasta -p $R/aa.best_scheme.nex -z aa_candidates.trees -n 0 -zb 10000 -au \
      -seed 20261203 -T 8 --prefix aa_test > aa_test.stdout 2>&1 || { echo "teste falhou"; exit 1; }
    grep -A10 "^USER TREES" aa_test.iqtree
    exit 0
  fi
  echo "semente $seed abortou"
done
exit 1
