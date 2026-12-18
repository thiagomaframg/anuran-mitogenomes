#!/bin/bash
# Mapeia as reads PE150 de cada amostra na sua montagem inteira (MQ>=20, sem -F 2308). Executar na raiz do mitogenome_pipeline.
set -euo pipefail
export PATH=/home/thiagomafra/bin/anaconda3/envs/mitocurator/bin:$PATH
G=/data/reads/mitogenomas/anuros/good_reads
declare -A LIB=([269]=0003 [284]=0005 [322]=0006 [341]=0007 [342]=0008 [348]=0009 [355]=0010)
for n in 269 284 322 341 342 348 355; do
  D=mitocurator_runs/manual_full/$n; mkdir -p $D
  cp artemis_ready/mitogenomas_12amostras_curadoria_Artemis_20261007/${n}_*.fasta $D/genome.fa
  minimap2 -t 16 -ax sr $D/genome.fa $G/Unknown_CO784-001R${LIB[$n]}_good_1.fq $G/Unknown_CO784-001R${LIB[$n]}_good_2.fq 2>$D/minimap2.log \
    | samtools view -u -q 20 -F 2308 - | samtools sort -@ 4 -o $D/mapped.bam - 2>/dev/null
  samtools index $D/mapped.bam
  echo "$n $(samtools view -c $D/mapped.bam) reads"
done
