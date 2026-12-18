#!/bin/bash
# Teste de topologia: Hylidae (14 terminais) forçada monofilética x árvore ML sem restrição.
# IQ-TREE 2.0.7; mesmas matrizes e esquema de partições/modelos das análises em ../run1.
# Uso: bash figures/phylogeny/hylidae_test/run_test.sh [run3]
# Com "run3": conjunto ampliado (18 Hylidae s.l., com Pelodryadidae); saídas em hylidae_test/run3/.
set -euo pipefail
cd "$(dirname "$0")"
RUN=${1:-run1}
# com 55 táxons, aa falhou por "numerical underflow" sem -safe
SAFE=""; [ "$RUN" = run1 ] || SAFE="-safe"
if [ "$RUN" = run1 ]; then R=../run1; N=14; T=38; else mkdir -p $RUN; cd $RUN; R=../../$RUN; N=18; T=55; fi
python3 - "$R/nt12.fasta" $N $T > constraint.nwk <<'PY'
import re, sys
taxa = [l[1:].split()[0] for l in open(sys.argv[1]) if l.startswith(">")]
hyl = ("Phyllomedusa", "Bokermannohyla", "Aplastodiscus", "Sphaenorhynchus", "Hyla_", "Pseudis",
       "Nyctimantis", "Trachycephalus", "Phyllodytes", "Osteocephalus", "Tepuihyla", "Dryaderces",
       "Pithecopus", "Nyctimystes", "Ranoidea", "Dryophytes")
inside = [t for t in taxa if t.startswith(hyl)]
assert len(inside) == int(sys.argv[2]) and len(taxa) == int(sys.argv[3]), (len(inside), len(taxa))
print("((%s),%s);" % (",".join(inside), ",".join(t for t in taxa if t not in inside)))
PY
for m in nt12 aa; do
  (
    iqtree2 $SAFE -redo -s $R/$m.fasta -p $R/$m.best_scheme.nex -g constraint.nwk -seed 20261203 -T 8 \
      --prefix ${m}_constrained > ${m}_constrained.stdout 2>&1
    cat $R/$m.treefile ${m}_constrained.treefile > ${m}_candidates.trees
    iqtree2 $SAFE -redo -s $R/$m.fasta -p $R/$m.best_scheme.nex -z ${m}_candidates.trees -n 0 -zb 10000 -au \
      -seed 20261203 -T 8 --prefix ${m}_test > ${m}_test.stdout 2>&1
  ) &
done
wait
for m in nt12 aa; do echo "== $m"; grep -A12 "^USER TREES" ${m}_test.iqtree; done
