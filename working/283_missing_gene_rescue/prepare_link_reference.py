from Bio import SeqIO
from pathlib import Path
out=Path('working/283_missing_gene_rescue')
c013=next(SeqIO.parse('pilot/Phyllodytes maculosus/novoplasty_unfiltered_optimization/seed_B/k33Contigs_1_CO784_283_unfiltered_Seed_B_k33.fasta','fasta'))
with (out/'C013_edge_plus_rescued_blocks.fasta').open('w') as f:
 f.write('>C013_pre_repeat_11500_12310\n'+str(c013.seq[11499:12310])+'\n')
 major={'NODE_1_length_5356_cov_42.371628','NODE_2_length_4914_cov_63.316114','NODE_3_length_1786_cov_47.040439','NODE_7_length_1055_cov_13.237000','NODE_11_length_806_cov_2.797603','NODE_14_length_711_cov_4.030488'}
 for r in SeqIO.parse(out/'spades/contigs.fasta','fasta'):
  if r.id in major:f.write(f'>{r.id}\n{r.seq}\n')
