#!/usr/bin/env python3
"""Summarize protein-homology spans against the unmodified query sequence."""
import sys
from Bio import SeqIO
from Bio.Seq import Seq

fasta, blast_tsv = sys.argv[1:3]
record = next(SeqIO.parse(fasta, 'fasta'))
seq = str(record.seq).upper()
for line in open(blast_tsv):
    f = line.rstrip('\n').split('\t')
    qid, subject = f[0], f[1]
    pident, alnlen = float(f[2]), int(f[3])
    qstart, qend, sstart, send = map(int, f[4:8])
    qframe = int(f[10])
    lo, hi = min(qstart, qend), max(qstart, qend)
    strand = 1 if qframe > 0 else -1
    nseq = Seq(seq[lo-1:hi])
    oriented = nseq if strand == 1 else nseq.reverse_complement()
    codons = [str(oriented[i:i+3]) for i in range(0, len(oriented)-2, 3)]
    protein = str(oriented.translate(table=2, to_stop=False))
    internal = protein[:-1].count('*') if protein else 0
    print('\t'.join(map(str, [subject.split('@')[-1], lo, hi, strand,
                              hi-lo+1, len(protein), qframe, sstart, send,
                              pident, alnlen, codons[0] if codons else '',
                              codons[-1] if codons else '', internal,
                              protein[:15], protein[-15:]])))
