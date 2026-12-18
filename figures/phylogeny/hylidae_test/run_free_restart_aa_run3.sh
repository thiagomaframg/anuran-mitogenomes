#!/bin/bash
# Busca livre aa da run3 repetida a partir da melhor árvore restrita (a busca original ficou num ótimo local).
# Uso: bash figures/phylogeny/hylidae_test/run_free_restart_aa_run3.sh   (depois de run_test_aa_run3.sh)
cd "$(dirname "$0")/run3" || exit 1
R=../../run3
iqtree2 -safe -s $R/aa.fasta -p $R/aa.best_scheme.nex -t aa_constrained.treefile -seed 20261203 -T 8 \
  -B 1000 -alrt 1000 --prefix aa_free_restart > aa_free_restart.stdout 2>&1
