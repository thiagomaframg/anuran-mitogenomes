#!/bin/bash
# Recria two_blocks.fa (C013 + contig SPAdes de 8.026 bp), mapeia as reads PE150 e verifica o suporte.
# Executar na raiz do mitogenome_pipeline. minimap2 -ax sr; samtools -F 2304 -G 12. MAPQ>=20 na análise.
set -euo pipefail
export PATH=/home/thiagomafra/bin/anaconda3/envs/mitocurator/bin:$PATH
D=mitocurator_runs/283_manual; R=/data/reads/mitogenomas/anuros/good_reads/Unknown_CO784-001R0004_good
mkdir -p $D
awk '/^>C013$/{p=1;print;next} /^>/{p=0} p' curated_versions/283/283_contigs.fasta > $D/two_blocks.fa
awk '/^>L8026 /{p=1;print ">L8026";next} /^>/{p=0} p' curated_versions/283/long_contigs.fasta >> $D/two_blocks.fa
minimap2 -t 16 -ax sr $D/two_blocks.fa ${R}_1.fq ${R}_2.fq 2>$D/minimap2_two.log | samtools view -u -F 2304 -G 12 - | samtools sort -@ 4 -o $D/two_blocks.bam -
samtools index $D/two_blocks.bam
python curated_versions/283/verify_blocks_283.py
