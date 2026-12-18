#!/usr/bin/env bash
set -u
date -Is
for tool in conda mamba NOVOPlasty get_organelle_from_reads.py mitofinder runmitos.py spades.py megahit bowtie2 bwa minimap2 samtools bcftools bedtools blastn seqkit fastp fastqc multiqc; do
 command -v "$tool"
 which "$tool"
 type -a "$tool"
done
conda env list
mamba env list
rg -n 'PATH|alias|module|conda|mamba' ~/.bashrc
for envname in getOrganelle mitofinder_py2 mitohifi_env mitocurator; do
 conda list -n "$envname"
done
get_organelle_from_reads.py --version
/home/thiagomafra/bin/anaconda3/envs/getOrganelle/bin/python /opt/apps/GetOrganelle/get_organelle_from_reads.py --version
spades.py --version
megahit --version
bwa
/usr/bin/samtools --version
bcftools --version
bedtools --version
blastn -version
seqkit version
fastp --version
fastqc --version
multiqc --version
perl -c /opt/apps/NOVOPlasty-NOVOPlasty4.3.5/NOVOPlasty4.3.5.pl
