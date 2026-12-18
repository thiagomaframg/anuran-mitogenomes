#!/bin/bash
# Reseleciona, em cada conjunto, a melhor busca (maior verossimilhança) entre a busca base e as
# quatro sementes, para nt12, aa e aa_pmsf, e regrava os *_best.treefile.
# Motivo: na execução de 08-09/12/2026, best() de run_sensitivity.sh rodou com locale pt_PT e o
# `sort -g` truncava as casas decimais; empates de parte inteira foram desempatados pelo nome.
# Se um *_best.treefile mudar, o anterior fica salvo como *_best.selecao_inicial.treefile.
cd "$(dirname "$0")" || exit 1
for s in poda ranoides poda_ranoides; do
  ( cd "$s" || exit 1
    for m in nt12 aa aa_pmsf; do
      b=$(for p in $m ${m}_s1 ${m}_s2 ${m}_s3 ${m}_s4; do
            echo "$(grep 'BEST SCORE FOUND' $p.log | awk '{print $NF}') $p"; done |
          LC_ALL=C sort -gr | head -1 | awk '{print $2}')
      if cmp -s "$b.treefile" ${m}_best.treefile; then echo "$s $m: $b (inalterado)"
      else
        cp -n ${m}_best.treefile ${m}_best.selecao_inicial.treefile
        cp "$b.treefile" ${m}_best.treefile; echo "$s $m: $b (ALTERADO)"
      fi
    done )
done
