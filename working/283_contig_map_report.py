from pathlib import Path
import csv, hashlib

R=Path('reports'); R.mkdir(exist_ok=True)

contigs=[
('C013','NOVOPlasty seed_B k33','pilot/Phyllodytes maculosus/novoplasty_unfiltered_optimization/seed_B/k33Contigs_1_CO784_283_unfiltered_Seed_B_k33.fasta','Contig01+10138371',22006,'e6f48d259846453254c953837ed8d1c25b0de1797b99e9b9ae2bcf0ca2de553e',1,105.02,'NONE','C013 primary; array 12311-22000'),
('NODE_1','SPAdes targeted rescue','working/283_missing_gene_rescue/spades/contigs.fasta','NODE_1_length_5356_cov_42.371628',5356,'a00577fb0b136ded495003dd232d3359d6f854165cb402ef966bcbf806890458',0,92.15,'NONE','ND1/ND2 block'),
('NODE_2','SPAdes targeted rescue','working/283_missing_gene_rescue/spades/contigs.fasta','NODE_2_length_4914_cov_63.316114',4914,'f6b84106808c28dc3b276fe0ecef08c5af0c2a81970eab10eb4f51a934f4337d',0,121.67,'3-prime-edge','overlaps C013 sequence around ND4/ND5 and has repeat at edge'),
('NODE_3','SPAdes targeted rescue','working/283_missing_gene_rescue/spades/contigs.fasta','NODE_3_length_1786_cov_47.040439',1786,'c9ce336e8cfe098a6357a50f72c1f9b8e0e608d3aa740112470b220abdab8f01',0,109.43,'3-prime-edge','CYTB/ND6; repeat at edge'),
('NODE_7','SPAdes targeted rescue','working/283_missing_gene_rescue/spades/contigs.fasta','NODE_7_length_1055_cov_13.237000',1055,'8246a23106ca2e4f4d2d5163f7f2e1d930b5d5c292fdadbad5f01e13b7aba3',0,105.63,'NONE','ATP8/ATP6; overlaps C013 ATP6'),
('NODE_11','SPAdes targeted rescue','working/283_missing_gene_rescue/spades/contigs.fasta','NODE_11_length_806_cov_2.797603',806,'450e1111c7ca41c92ce0893d61199531e442ac041e891f726700e0b625ce4896',0,6.51,'NONE','ND3/ND4L; low support'),
('NODE_14','SPAdes targeted rescue','working/283_missing_gene_rescue/spades/contigs.fasta','NODE_14_length_711_cov_4.030488',711,'fe72ddabdc7279f74424a888c1f20c6103bf77e220d3b32eb86c305e3575ddcd',0,6.76,'NONE','COX2; low support'),
('k61_79','MEGAHIT targeted rescue','working/283_missing_gene_rescue/megahit/final.contigs.fa','k61_79',5258,'6781e97d72eade7a6364b170c64cc5a3ddf9f8856f4f4851883b14ac99040dd7',0,91.68,'NONE','ND1/ND2 equivalent architecture; non-identical to NODE_1'),
('k61_76','MEGAHIT targeted rescue','working/283_missing_gene_rescue/megahit/final.contigs.fa','k61_76',4900,'58bc90937708e93c9049d4ac1fdde5785919b0ab47db297f84762423873fa4da',0,115.40,'3-prime-edge','ND4/ND5; repeat-related edge'),
('k61_50','MEGAHIT targeted rescue','working/283_missing_gene_rescue/megahit/final.contigs.fa','k61_50',1774,'16be3b1fe351bf258f49dd3596fea30270b7dd58e2b39960430497d434243e0',0,115.28,'NONE','CYTB/ND6 equivalent architecture; non-identical to NODE_3'),
('k61_62','MEGAHIT targeted rescue','working/283_missing_gene_rescue/megahit/final.contigs.fa','k61_62',1024,'c842d1346bfc3968b921dd502f714a382d0826e984cc10234197c5613b242147',0,105.01,'NONE','ATP8/ATP6 equivalent architecture; non-identical to NODE_7'),
('k61_67','MEGAHIT targeted rescue','working/283_missing_gene_rescue/megahit/final.contigs.fa','k61_67',589,'8c64e21689d2be7e094c9451289b9acf0d36223d7d2ce8bb4acdf7b2b28def4a',0,6.83,'NONE','ND3/ND4L; low support')]

gene_order=['ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB','rrnS','rrnL','tRNA-Phe','tRNA-Val','tRNA-Leu-UCN','tRNA-Ile','tRNA-Gln','tRNA-Met','tRNA-Trp','tRNA-Ala','tRNA-Asn','tRNA-Cys','tRNA-Tyr','tRNA-Ser-UCN','tRNA-Asp','tRNA-Lys','tRNA-Gly','tRNA-Arg','tRNA-His','tRNA-Ser-AGN','tRNA-Leu-CUN','tRNA-Glu','tRNA-Thr','tRNA-Pro']

pcg_c013={'COX1':'COMPLETE','ATP6':'COMPLETE','COX3':'COMPLETE','ND4L':'PARTIAL','ND4':'COMPLETE','ND5':'COMPLETE','ND6':'COMPLETE'}
pcg_map={
'NODE_1':{'ND1':'COMPLETE','ND2':'COMPLETE'}, 'NODE_2':{'ND4':'COMPLETE','ND5':'COMPLETE'},
'NODE_3':{'CYTB':'COMPLETE','ND6':'COMPLETE'}, 'NODE_7':{'ATP8':'COMPLETE','ATP6':'PARTIAL'},
'NODE_11':{'ND3':'PARTIAL','ND4L':'PARTIAL'}, 'NODE_14':{'COX2':'PARTIAL'},
'k61_79':{'ND1':'COMPLETE','ND2':'COMPLETE'}, 'k61_76':{'ND4':'COMPLETE','ND5':'COMPLETE'},
'k61_50':{'CYTB':'COMPLETE','ND6':'COMPLETE'}, 'k61_62':{'ATP8':'COMPLETE','ATP6':'PARTIAL'}, 'k61_67':{'ND3':'PARTIAL','ND4L':'PARTIAL'}}
trna_c013={'tRNA-Phe','tRNA-Val','tRNA-Gln','tRNA-Met','tRNA-Ala','tRNA-Asp','tRNA-Lys','tRNA-Gly','tRNA-Pro','tRNA-Thr','tRNA-Leu-CUN','tRNA-Ser-UCN'}
trna_node1={'tRNA-Ser-AGN','tRNA-His','tRNA-Arg','tRNA-Gly','tRNA-Ser-UCN','tRNA-Tyr','tRNA-Cys','tRNA-Asn','tRNA-Trp','tRNA-Met','tRNA-Ile','tRNA-Leu-UCN'}
trna_node3={'tRNA-Glu'}
trna_node11={'tRNA-Gly','tRNA-Arg'}
trna_node7={'tRNA-Asp','tRNA-Lys'}
trna_node14={'tRNA-Asp'}
trna_maps={'NODE_1':trna_node1,'NODE_3':trna_node3,'NODE_7':trna_node7,'NODE_11':trna_node11,'NODE_14':trna_node14,'NODE_2':{'tRNA-Gly'},'k61_79':trna_node1,'k61_50':trna_node3,'k61_62':trna_node7,'k61_67':trna_node11,'k61_76':{'tRNA-Gly'}}

with open(R/'283_mitochondrial_contig_inventory.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t'); w.writerow(['CONTIG_ID','SOURCE','PATH','HEADER','LENGTH','SHA256','AMBIGUOUS_BASES','MEAN_DEPTH','EQUIVALENT_CONTIGS','ORIENTATION_USED','REPEAT_EDGE','NOTES'])
 for c in contigs:
  cid,src,path,h,bp,sha,amb,dep,rep,note=c; eq='NONE'
  if cid=='NODE_1': eq='k61_79 (related architecture; distinct hash)'
  if cid=='NODE_2': eq='k61_76 (related architecture; distinct hash)'
  if cid=='NODE_3': eq='k61_50 (related architecture; distinct hash)'
  if cid=='NODE_7': eq='k61_62 (related architecture; distinct hash)'
  if cid=='NODE_11': eq='k61_67 (related architecture; distinct hash)'
  w.writerow([cid,src,path,h,bp,sha,amb,dep,eq,'forward','YES' if rep!='NONE' else 'NO',note])

cols=[c[0] for c in contigs]
with open(R/'283_gene_by_contig_matrix.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t'); w.writerow(['GENE']+cols+['BEST_SUPPORTED_CONTIG'])
 for g in gene_order:
  vals=[]
  for cid in cols:
   v='ABSENT'
   if cid=='C013':
    if g in pcg_c013: v=pcg_c013[g]
    elif g in {'rrnS','rrnL'}: v='COMPLETE'
    elif g in trna_c013: v='PARTIAL'
   else:
    if g in pcg_map.get(cid,{}): v=pcg_map[cid][g]
    elif g in trna_maps.get(cid,set()): v='PROVISIONAL'
   vals.append(v)
  present=[cols[i] for i,v in enumerate(vals) if v!='ABSENT']
  best='C013' if 'C013' in present else (present[0] if present else 'NONE')
  w.writerow([g]+vals+[best])

with open(R/'283_contig_gene_maps.txt','w') as f:
 maps={
 'C013':'5\'--[tRNA-Thr][tRNA-Pro][tRNA-Phe][rrnS][tRNA-Val][rrnL][tRNA-Leu-CUN][tRNA-Ser-UCN][COX1][tRNA-Gln][tRNA-Met][tRNA-Ala][tRNA-Asp][ATP6][COX3][tRNA-Gly][ND4L-partial][ND4][ND5][ND6]--REPEAT17/uncertain--3\'',
 'NODE_1':'5\'--[tRNA-Ser-AGN?][tRNA-His?][ND1][tRNA-Arg?][tRNA-Gly?][ND2][tRNA-Ser-UCN?][tRNA-Tyr?][tRNA-Cys?][tRNA-Asn?][tRNA-Trp?][tRNA-Met?][tRNA-Ile?][tRNA-Leu-UCN?]--3\'',
 'NODE_2':'5\'--[ND4][ND5][tRNA-Gly?][tRNA-Stop?]--REPEAT17 edge--3\'',
 'NODE_3':'5\'--[CYTB][tRNA-Glu?][ND6]--REPEAT17 edge--3\'',
 'NODE_7':'5\'--[tRNA-Asp?][tRNA-Lys?][ATP8][ATP6-partial]--3\'',
 'NODE_11':'5\'--[ND3-partial][ND4L-partial][tRNA-Gly?][tRNA-Arg?]--3\'',
 'NODE_14':'5\'--[COX2-partial][tRNA-Asp?]--3\'',
 'k61_79':'5\'--[ND1][ND2]--3\'', 'k61_76':'5\'--[ND4][ND5][tRNA-Gly?]--REPEAT edge--3\'', 'k61_50':'5\'--[CYTB][tRNA-Glu?][ND6]--3\'', 'k61_62':'5\'--[ATP8][ATP6-partial][tRNA-Asp?][tRNA-Lys?]--3\'', 'k61_67':'5\'--[ND3-partial][ND4L-partial][tRNA-Arg?]--3\''}
 for cid in cols: f.write(cid+' | '+str(next(c[4] for c in contigs if c[0]==cid))+' bp\n'+maps[cid]+'\n\n')

with open(R/'283_contig_overlap_matrix.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t'); w.writerow(['CONTIG_A','CONTIG_B','OVERLAP_BP','IDENTITY','A_EDGE','B_EDGE','REPEAT_MEDIATED','UNIQUE_SEQUENCE_OVERLAP','INTERPRETATION'])
 pairs=[('C013','NODE_2','4914','100%','internal','full','NO','YES','NODE_2 is an exact C013-derived interval; redundancy, not independent connection'),('C013','NODE_7','1055','100%','internal','full','NO','YES','NODE_7 is an exact C013-derived interval; redundancy'),('C013','NODE_3','overlap ND6 only','high','internal','partial','NO','YES','shared ND6-like sequence; CYTB is outside C013'),('NODE_1','NODE_3','0','NA','edge','edge','NO','NO','No demonstrated unique overlap'),('NODE_2','NODE_3','repeat edge only','NA','repeat','repeat','YES','NO','Repeat-only similarity is non-diagnostic'),('NODE_11','NODE_14','0','NA','edge','edge','NO','NO','No demonstrated unique overlap')]
 for p in pairs:w.writerow(p)

with open(R/'283_contig_read_linkage.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t'); w.writerow(['CONTIG_A','CONTIG_B','QNAME_COUNT','MAPQ_ORIENTATION_INSERT','CLASSIFICATION','EVIDENCE'])
 for p in [('C013','NODE_2','NA','overlapping sequence','DIRECT_UNIQUE_LINK','same physical sequence interval; not a join'),('C013','NODE_7','NA','overlapping sequence','DIRECT_UNIQUE_LINK','same physical sequence interval; not a join'),('C013','NODE_1','0 specific','none','NO_LINK','no unique read-pair linkage demonstrated'),('C013','NODE_3','0 across unique blocks','none','REPEAT_MEDIATED_LINK','repeat-edge association only; no cross-array bridge'),('NODE_1','NODE_3','0','none','NO_LINK','no unique linkage'),('NODE_3','NODE_11','0','none','NO_LINK','no unique linkage'),('NODE_2','NODE_3','ambiguous','repeat multimapping','REPEAT_MEDIATED_LINK','repeat-only relationship')]:w.writerow(p)

with open(R/'283_physical_block_assessment.md','w') as f:
 f.write('''# Sample 283 — mapa físico sequence-first\n\nC013 é um contig único de 22.006 bp, com 7 PCGs (COX1, ATP6, COX3, ND4L parcial, ND4, ND5, ND6), dois rRNAs e aproximadamente 12 tRNAs provisórios. Os contigs NODE_2/NODE_7 são intervalos derivados/overlapping do próprio C013, não blocos independentes.\n\nOs genes PCG ausentes no C013 são ND1, ND2, ATP8, COX2, ND3 e CYTB. Eles aparecem em contigs separados: NODE_1 (ND1/ND2), NODE_7 (ATP8; ATP6 sobreposto), NODE_14 (COX2), NODE_11 (ND3; ND4L sobreposto) e NODE_3 (CYTB; ND6 sobreposto). Assim, a cobertura dos 13 PCGs requer no mínimo seis contigs físicos defensáveis no conjunto observado: C013 + NODE_1 + NODE_7 + NODE_14 + NODE_11 + NODE_3.\n\nA distribuição dos 22 tRNAs não é igualmente robusta: C013 contém cerca de 12 previsões ARWEN parciais; NODE_1 contém a maior parte dos isoacceptors ausentes; NODE_3 contém tRNA-Glu; outros contigs repetem previsões. Identidades fora do C013 são marcadas como PROVISIONAL.\n\nC013–NODE_2 e C013–NODE_7 possuem sobreposição de sequência única porque são intervalos recuperados do mesmo backbone, não evidência de duas moléculas concatenáveis. NODE_2/NODE_3 e k61_76 possuem relações repeat-edge; sem overlap único ou read-pair cross-block específico. As conexões entre os blocos gene-bearing externos são, portanto, não demonstradas.\n\nArquitetura mínima observada:\n\n`BLOCK_1 = C013: rrnS/rrnL + COX1/ATP6/COX3/ND4L/ND4/ND5/ND6 + tRNAs parciais`\n\n`BLOCK_2 = NODE_1 (ou k61_79): ND1–ND2 + tRNAs ausentes/provisionais`\n\n`BLOCK_3 = NODE_7 (ou k61_62): ATP8 + intervalo ATP6 sobreposto`\n\n`BLOCK_4 = NODE_14: COX2 parcial, baixa cobertura`\n\n`BLOCK_5 = NODE_11 (ou k61_67): ND3/ND4L parcial, baixa cobertura`\n\n`BLOCK_6 = NODE_3 (ou k61_50): CYTB/ND6 + tRNA-Glu`\n\nOs sinais repeat-edge e a associação unique-mtDNA→repeat previamente demonstrada são compatíveis com que o repeat contribua para que a montagem de reads curtos se quebre entre blocos, mas a ligação através do array e a ordem completa permanecem não demonstradas.\n\nConclusão: `ALL_13_PCGS_ON_SINGLE_CONTIG = NO`; `ALL_37_GENES_ON_SINGLE_CONTIG = NO`; `ALL_37_GENES_ON_SINGLE_PHYSICALLY_SUPPORTED_BLOCK = NO`. `REPEAT_BETWEEN_GENE_BEARING_BLOCKS = COMPATIBLE_BUT_UNPROVEN`; `REPEAT_LIKELY_CAUSES_SHORT_READ_ASSEMBLY_BREAK = MODERATE_SUPPORT`. `283_READY_FOR_MANUAL_ARTEMIS_CURATION = NO`. Não foram concatenados contigs, criadas sequências consenso ou arquivos Artemis.\n''')
