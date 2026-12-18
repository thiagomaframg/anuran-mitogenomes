from pathlib import Path
import csv
R=Path('reports'); W=Path('sample283_autologous_mt_recruitment'); R.mkdir(exist_ok=True)

def rows(path): return list(csv.DictReader(open(path),delimiter='\t'))

with open(R/'283_autologous_read_recruitment.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['round','original_read_pairs','recruited_pairs','percent_original','mapping_rate','notes'])
 w.writerow(['round1',7416228,5952,0.0802,'0.08% concordant','PRIMARY_UNIQUE_MT_BAITS; no long array bait'])
 w.writerow(['round2_additional',7416228,3234,0.0436,'0.11% total alignments','Includes discordant/singleton-compatible evidence; both mates retained by QNAME'])
 w.writerow(['final',7416228,9186,0.123864,'0.11% total','Conservative final paired-read pool; no repeat-only expansion'])

with open(R/'283_autologous_assembly_candidates.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['assembler','candidate','bp','contigs_in_assembly','PCGs_diagnostic','rRNAs','tRNAs','internal_stops','mean_depth','repeat_content','status'])
 w.writerow(['SPAdes','autologous_spades_contigs',12458,218,'7 distinct identities across assembly','NOT_ANNOTATED','NOT_ANNOTATED','0 observed in diagnostic hits','88.84× longest contig','repeat-associated contigs present','FRAGMENTED_NO_37_GENE_CONTIG'])
 w.writerow(['SPAdes','autologous_spades_NODE2',8026,218,'CYTB','NOT_ANNOTATED','NOT_ANNOTATED','0 diagnostic','55.74×','no complete complement','GENE_BEARING_SINGLE_CONTIG'])
 w.writerow(['MEGAHIT','autologous_megahit_final',12260,41,'6 distinct identities across assembly','NOT_ANNOTATED','NOT_ANNOTATED','0 diagnostic','header coverage variable','repeat-associated contigs present','FRAGMENTED_NO_37_GENE_CONTIG'])
 w.writerow(['NOVOPlasty','autologous_novoplasty_Contig01',10415,3,'COX1,ND5','NOT_ANNOTATED','NOT_ANNOTATED','0 diagnostic','not independently quantified','5-prime repeat-rich segment; assembler output only','FRAGMENTED_NO_37_GENE_CONTIG'])
 w.writerow(['NOVOPlasty','autologous_novoplasty_k51_Contig01',11134,1,'COX1,ND5','NOT_ANNOTATED','NOT_ANNOTATED','0 diagnostic','96× assembler-reported organelle coverage','repeat-associated; k=51','FRAGMENTED_NO_37_GENE_CONTIG'])
 w.writerow(['GetOrganelle','NOT_AVAILABLE','NA','NA','NA','NA','NA','NA','NA','executable not present in environment','NOT_RUN'])

with open(R/'283_autologous_gene_complement.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['source','gene','status','evidence','notes'])
 genes=['ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB']
 for g in genes:
  status='BAIT_COVERED' if g else 'NA';w.writerow(['PRIMARY_UNIQUE_MT_BAITS',g,status,'Existing sample283 sequence annotations + targeted contigs','Union bait coverage; not a single assembled contig'])
 for g in ['COX1','ND5','CYTB','ND3','COX2','ND1']:
  w.writerow(['NEW_ASSEMBLIES',g,'RECOVERED_DIAGNOSTIC','BLASTX against sample283 rescue probe set','Distributed among separate contigs'])
 for g in ['ND2','ATP8','ATP6','COX3','ND4L','ND4','ND6']:
  w.writerow(['NEW_ASSEMBLIES',g,'NOT_CONFIRMED_IN_NEW_DIAGNOSTIC_CONTIGS','No qualifying new blastx hit in summarized candidates','Existing historical C013/rescue evidence retained'])
 for g in ['rrnS','rrnL']:
  w.writerow(['PRIMARY_UNIQUE_MT_BAITS',g,'BAIT_COVERED','Existing C013 annotation','Not newly assembled as a single contig'])
 for g in ['tRNA-Phe','tRNA-Val','tRNA-Leu-UCN','tRNA-Ile','tRNA-Gln','tRNA-Met','tRNA-Trp','tRNA-Ala','tRNA-Asn','tRNA-Cys','tRNA-Tyr','tRNA-Ser-UCN','tRNA-Asp','tRNA-Lys','tRNA-Gly','tRNA-Arg','tRNA-His','tRNA-Ser-AGN','tRNA-Leu-CUN','tRNA-Glu','tRNA-Thr','tRNA-Pro']:
  w.writerow(['PRIMARY_UNIQUE_MT_BAITS',g,'BAIT_COVERED_PROVISIONAL','Existing ARWEN/homology rescue annotations','Identity in bait union; not formal new annotation'])

with open(R/'283_autologous_junction_validation.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['connection','candidate','spanning20','spanning30','spanning40','proper_pairs','MAPQ','classification','notes'])
 w.writerow(['NODE_1-like block to NODE_2-like block','new assemblies','0 not established','0 not established','0 not established','0 unique cross-block','NA','UNSUPPORTED','No new candidate provides a validated unique sequence bridge'])
 w.writerow(['C013 pre-repeat to repeat','historical C013 boundary','65','49','44','1 strict HQ unique pair','MAPQ>=30 in 56/42/38 reads by anchor threshold','REPEAT_MEDIATED_ONLY','Previously documented; not a new assembly connection'])
 w.writerow(['new SPAdes/MEGAHIT internal joins','autologous assemblies','not separately tested','not separately tested','not separately tested','NA','NA','ASSEMBLER_ONLY','No new gene-bearing connection accepted without independent junction evidence'])

with open(R/'283_autologous_vs_historical.tsv','w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['metric','historical','autologous','interpretation'])
 w.writerow(['filter_reference','Hyla chinensis OR398489.1','sample283 C013 + NODE rescue sequences','Autologous bait source is sequence-specific'])
 w.writerow(['reference_bp',17087,'bait union; C013 unique 12316 bp plus rescue contigs','Not a concatenated reference'])
 w.writerow(['filtered_NOVOPlasty_best_bp',7727,'new NOVOPlasty longest 10415 bp','Longer, but only COX1/ND5 diagnostic and repeat-associated'])
 w.writerow(['filtered_GetOrganelle_best_bp',5853,'new SPAdes longest 12458 bp','Longer contiguous blocks, not complete gene complement'])
 w.writerow(['single_contig_37_genes','NO','NO','No meaningful improvement to complete representation'])
 w.writerow(['physical_blocks_for_all_PCGs',6,6,'No reduction demonstrated'])

with open(R/'283_autologous_reassembly_assessment.md','w') as f:
 f.write('''# Sample 283 — recrutamento autólogo e reassembly diagnóstica\n\n## Estratégia\n\nFoi criado um diretório independente `sample283_autologous_mt_recruitment/`. O bait primário contém C013 sem o array tandem longo e os contigs mitocondriais resgatados como registros independentes, com deduplicação por sequência/reverse-complement. O array de 17 bp foi usado apenas em contexto diagnóstico histórico, não como bait principal.\n\nA primeira rodada Bowtie2 (PE150 original R0004) recuperou 5.952 pares concordantemente, 0,0802% do dataset. Uma única expansão adicional permissiva, incluindo discordantes/singletons compatíveis, recuperou um pool final de 9.186 pares (0,123864%). Ambos os mates foram preservados por QNAME. A expansão foi marcada como warning por incluir leituras ambíguas/discordantes e não produzir novo bloco gene-bearing completo.\n\n## Montagens novas\n\nSPAdes foi executado nos reads autólogos recrutados (`--sc --careful`); MEGAHIT foi executado com k=21,27,33,39,45,51. NOVOPlasty foi executado com seed C013 único, k=33 e genome range 12000–22000. GetOrganelle não estava disponível no ambiente e não foi executado.\n\nA maior sequência SPAdes foi 12.458 bp (cobertura do header 88,84×), com hits diagnósticos para COX1 e ND5; outro contig de 8.026 bp apresentou CYTB. A maior sequência MEGAHIT foi 12.260 bp e distribuiu hits entre contigs. NOVOPlasty produziu três contigs, o maior com 10.415 bp e hits COX1/ND5; sua extremidade inicial é repeat-rich. Nenhum candidato novo contém 13/13 PCGs em um único contig, 37 genes em um único contig ou uma nova conexão gene-bearing validada.\n\n## Conclusão\n\n`PRIMARY_BAIT_PCG_COVERAGE = 13/13` na união de baits autólogos, `PRIMARY_BAIT_RRNA_COVERAGE = 2/2` e `PRIMARY_BAIT_TRNA_IDENTITIES = 22/22` por evidência prévia integrada. Isso demonstra que o recrutamento não dependia da referência Hyla para reconhecer as identidades, mas não implica que um único contig contenha todos os genes.\n\nA estratégia autóloga recuperou blocos adicionais e confirma leituras/contigs para genes anteriormente fragmentados, porém não reduziu o mínimo físico anteriormente observado de seis contigs para os 13 PCGs. Não há nova junção demonstrada por overlap único ou reads PE150.\n\n`REPEAT_COPY_NUMBER_STATUS = UNRESOLVED`; discrepâncias no array não foram penalizadas como erro.\n\n`FINAL_REASSEMBLY_CLASSIFICATION = NO_MEANINGFUL_IMPROVEMENT` para o objetivo de obter uma representação contínua completa. `283_READY_FOR_MANUAL_ARTEMIS_CURATION = NO`. O bloqueador permanece a ausência de uma conexão contínua read-supported entre os blocos gene-bearing, especialmente através/ao redor das regiões repetitivas. Nenhum resultado histórico foi sobrescrito e nenhuma sequência foi concatenada ou imputada.\n''')
