#!/bin/bash
# Teste da junção terminal do candidato C001 (211). Executar na raiz do mitogenome_pipeline:
#   bash curated_versions/211/juncao_C001_20261203/map_junction.sh
# Referências derivadas (o FASTA original não é alterado):
#   direct  = últimos 500 bp + primeiros 500 bp (mesmo desenho dos testes anteriores do projeto)
#   rotated = molécula inteira, com a junção no meio (as reads competem com todo o candidato)
set -euo pipefail
D=curated_versions/211/juncao_C001_20261203
E=/home/thiagomafra/bin/anaconda3/envs/mitocurator/bin
C001="pilot/Trachycephalus mesophaeus/novoplasty_unfiltered_optimization/seed_B/k51Circularized_assembly_1_CO784_211_unfiltered_Seed_B_k51.fasta"
R=/data/reads/mitogenomas/anuros/2696-2bacteria/Data/Unknown_CO065-001R0001_good
[ -e $D/direct.bam ] && { echo "já existe; não sobrescrevo"; exit 1; }
$E/python - "$C001" $D <<'PY'
import sys
from Bio import SeqIO
s = str(SeqIO.read(sys.argv[1], "fasta").seq).upper(); h = len(s) // 2
open(sys.argv[2] + "/direct.fasta", "w").write(f">direct\n{s[-500:]}{s[:500]}\n")
open(sys.argv[2] + "/rotated.fasta", "w").write(f">rotated\n{s[h:]}{s[:h]}\n")
PY
for ref in direct rotated; do
  $E/minimap2 -ax sr -t 16 $D/$ref.fasta ${R}_1.fq.gz ${R}_2.fq.gz 2> $D/$ref.minimap2.log | $E/samtools view -u -F 4 - | $E/samtools sort -@ 4 -o $D/$ref.bam -
  $E/samtools index $D/$ref.bam
done
