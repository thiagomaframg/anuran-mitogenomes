#!/usr/bin/env bash
set -euo pipefail
sp="$1"; r1="$2"; r2="$3"; ref="$4"; out="$5"
mkdir -p "$out"
seqkit stats -T "$r1" "$r2" > "$out/read_stats.tsv"
bwa index "$ref" >/dev/null 2>&1
bwa mem -t 8 "$ref" "$r1" "$r2" | samtools sort -o "$out/reads.sorted.bam"
samtools index "$out/reads.sorted.bam"
samtools flagstat "$out/reads.sorted.bam" > "$out/flagstat.txt"
samtools coverage "$out/reads.sorted.bam" > "$out/coverage.tsv"
samtools depth -aa "$out/reads.sorted.bam" | awk 'BEGIN{n=0;s=0;min=1e99;max=0;c1=0;c5=0;c10=0;c20=0}{n++;s+=$3;if($3<min)min=$3;if($3>max)max=$3;if($3>=1)c1++;if($3>=5)c5++;if($3>=10)c10++;if($3>=20)c20++}END{if(n)printf "length\t%d\nmean\t%.3f\nmin\t%d\nmax\t%d\npct_1x\t%.3f\npct_5x\t%.3f\npct_10x\t%.3f\npct_20x\t%.3f\n",n,s/n,min,max,100*c1/n,100*c5/n,100*c10/n,100*c20/n}' > "$out/depth_summary.tsv"
