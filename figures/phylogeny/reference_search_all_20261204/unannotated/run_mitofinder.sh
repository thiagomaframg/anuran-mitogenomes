#!/bin/bash
# MitoFinder 1.4.1 sobre cada FASTA de work/ (código genético 2; tRNAs com ARWEN, não usados na filogenia).
# Uso: bash run_mitofinder.sh [acessos...]
cd "$(dirname "$0")/work" || exit 1
export PATH=/home/thiagomafra/bin/anaconda3/envs/mitofinder_py2/bin:$PATH
MF=/home/thiagomafra/bin/MitoFinder/mitofinder
ids=("$@")
[ ${#ids[@]} -gt 0 ] || mapfile -t ids < <(ls [A-Z]*.fasta | sed 's/\.fasta$//')
printf '%s\n' "${ids[@]}" | xargs -P 6 -I{} sh -c \
  "/home/thiagomafra/bin/anaconda3/envs/mitofinder_py2/bin/python $MF -j {} -a {}.fasta -r reference.gb -o 2 -p 4 -t arwen --override > {}.stdout 2>&1; echo {} exit \$?"
