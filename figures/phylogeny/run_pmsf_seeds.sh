#!/bin/bash
# Quatro buscas independentes extras para run4/aa_pmsf, com o mesmo modelo e os mesmos perfis de sítio
# (aa_pmsf.sitefreq, árvore-guia aa.treefile), para conferir ótimo local. IQ-TREE 2.0.7.
# Uso: bash figures/phylogeny/run_pmsf_seeds.sh
cd "$(dirname "$0")/run4" || exit 1
for seed in 1 2 3 4; do
  iqtree2 -safe -s aa.fasta -m mtZOA+C20+F+G -fs aa_pmsf.sitefreq -B 1000 -alrt 1000 -seed $seed -T 6 \
          --prefix aa_pmsf_s$seed > aa_pmsf_s$seed.stdout 2>&1 &
done
wait
grep "BEST SCORE FOUND" aa_pmsf.log aa_pmsf_s[1-4].log
