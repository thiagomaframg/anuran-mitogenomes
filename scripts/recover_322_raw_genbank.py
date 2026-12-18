#!/usr/bin/env python2
"""Sorting input only: exact original bases and exact preserved raw GFF coords."""
import sys
from Bio import SeqIO
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio.Seq import Seq
from Bio.Alphabet import generic_dna
gff=sys.argv[1]; record=SeqIO.read(sys.argv[2],'fasta',generic_dna)
assert len(record)==16990
record.id='C028';record.name='C028';record.description='Thoropa miliaris C028; postprocessing recovery; circularization not supported'
pcgs=['ATP6','ATP8','COX1','COX2','COX3','CYTB','ND1','ND2','ND3','ND4','ND4L','ND5','ND6']
for line in open(gff):
 p=line.strip().split('\t')
 if len(p)!=9:continue
 gene=p[8];kind='CDS' if gene in pcgs else 'rRNA' if gene in ['rrnS','rrnL'] else 'tRNA'
 loc=FeatureLocation(int(p[3])-1,int(p[4]),strand=-1 if p[6]=='-' else 1)
 qualifiers={'gene':[gene]}
 if kind=='CDS':
  dna=str(loc.extract(record.seq)); qualifiers['transl_table']=['2']
  qualifiers['translation']=[str(Seq(dna[:len(dna)//3*3]).translate(table=2)).rstrip('*')]
 record.features.append(SeqFeature(loc,type=kind,qualifiers=qualifiers))
SeqIO.write(record,gff.replace('_raw.gff','.gb'),'genbank')
