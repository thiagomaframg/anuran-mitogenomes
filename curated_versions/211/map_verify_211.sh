#!/bin/bash
# Mapeia as reads PE150 da 211 no core de 15.953 bp (MQ>=20, -F 2308) e verifica suporte. Executar na raiz do mitogenome_pipeline.
set -euo pipefail
export PATH=/home/thiagomafra/bin/anaconda3/envs/mitocurator/bin:$PATH
D=mitocurator_runs/211_suggest_2e58a00/manual_full; R=/data/reads/mitogenomas/anuros/2696-2bacteria/Data/Unknown_CO065-001R0001_good
mkdir -p $D
cp curated_versions/211/211.fasta $D/genome.fa
minimap2 -t 16 -ax sr $D/genome.fa ${R}_1.fq.gz ${R}_2.fq.gz 2>$D/minimap2.log | samtools view -u -q 20 -F 2308 - | samtools sort -@ 4 -o $D/mapped.bam -
samtools index $D/mapped.bam
echo "reads mapeadas: $(samtools view -c $D/mapped.bam)"; minimap2 --version; samtools --version | head -1
python curated_versions/211/verify_reads_211.py
