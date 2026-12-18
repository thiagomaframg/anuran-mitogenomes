#!/usr/bin/env python3
"""Consolidate existing END/START evidence without remapping other samples."""
from pathlib import Path
import csv

ROOT=Path(__file__).resolve().parents[1]
src=ROOT/'reports/mitogenome_end_start_standardized_test.tsv'
rows={r['sample']:r for r in csv.DictReader(src.open(), delimiter='\t')}

# The four records were rotated after the first standardized test.  Use the
# newly executed current-sequence tests for their final counts/checksums.
for sid in ('79','341','342','355'):
    rr=list(csv.DictReader((ROOT/f'reports/end_start_standardized_current_rotated/{sid}_current_result.tsv').open(), delimiter='\t'))
    base=rows[sid]
    base.update({'selected_fasta':rr[0]['selected_fasta'],'bp':rr[0]['bp'],'sequence_sha256':rr[0]['sequence_sha256'],'junction_reference':rr[0]['junction_reference'],
                 'spanning_anchor20':rr[0]['spanning_qnames'],'spanning_anchor20_mapq30':rr[0]['mapq30_qnames'],'spanning_anchor20_unique':rr[0]['unique_qnames'],
                 'spanning_anchor30':rr[1]['spanning_qnames'],'spanning_anchor30_mapq30':rr[1]['mapq30_qnames'],'spanning_anchor30_unique':rr[1]['unique_qnames'],
                 'spanning_anchor40':rr[2]['spanning_qnames'],'spanning_anchor40_mapq30':rr[2]['mapq30_qnames'],'spanning_anchor40_unique':rr[2]['unique_qnames'],
                 'junction_compatible_pairs':rr[0]['compatible_pairs'],'junction_compatible_pairs_proper':rr[0]['proper_pairs'],'junction_compatible_pairs_mapq30':rr[0]['mapq30_pairs']})

# The historical 348 row used the pre-reverse-complement C079 representation.
# Replace it only with the newly executed current-C079 test.
cur348=list(csv.DictReader((ROOT/'reports/end_start_standardized_current_348/348_current_result.tsv').open(), delimiter='\t'))
r=rows['348']
r.update({'selected_fasta':'artemis_ready/all_species/348_Chiasmocleis_veracruz.fasta',
          'bp':cur348[0]['bp'], 'sequence_sha256':cur348[0]['sequence_sha256'],
          'junction_reference':cur348[0]['junction_reference'],
          'spanning_anchor20':cur348[0]['spanning_qnames'],
          'spanning_anchor20_mapq30':cur348[0]['mapq30_qnames'],
          'spanning_anchor20_unique':cur348[0]['unique_qnames'],
          'spanning_anchor30':cur348[1]['spanning_qnames'],
          'spanning_anchor30_mapq30':cur348[1]['mapq30_qnames'],
          'spanning_anchor30_unique':cur348[1]['unique_qnames'],
          'spanning_anchor40':cur348[2]['spanning_qnames'],
          'spanning_anchor40_mapq30':cur348[2]['mapq30_qnames'],
          'spanning_anchor40_unique':cur348[2]['unique_qnames'],
          'junction_compatible_pairs':cur348[0]['junction_compatible_pairs'],
          'junction_compatible_pairs_proper':cur348[0]['proper_pairs'],
          'junction_compatible_pairs_mapq30':cur348[0]['mapq30_pairs'],
          'junction_specificity':'NON_SPECIFIC_REPEAT_MAPPING',
          'repeat_context':'CURRENT C079 after RC; no independent end/start specificity beyond bounded flank test',
          'standardized_classification':'TOPOLOGY_UNRESOLVED',
          'notes':'Current-C079 test; zero spanning reads. Pre-RC mapping is retained only as historical evidence and was not transferred.'})

extra={
 '283': {'species':'Phyllodytes maculosus','selected_fasta':'C013 + NODE_1/NODE_2/NODE_3/NODE_7/NODE_11/NODE_14 (fragmented; no single FASTA)','bp':'NA','sequence_sha256':'NA','test_realizado':'reports/283_autologous_junction_validation.tsv; reports/283_unique_mt_repeat_junction.tsv; reports/283_rescued_block_linkage.tsv','specific':'0','ambiguous':'C013 pre-repeat→repeat: 65/49/44 at anchors 20/30/40; 56/42/38 MAPQ30','controls':'Unique-mtDNA→repeat control passed for the boundary; no cross-block unique bridge','classification':'NÃO TESTÁVEL','justification':'No continuous complete representation; repeat-edge support is not an END→START test.','faltante':'A single continuous 37-gene representation and physical linkage across the unresolved repeat.'}
}
species={r['sample']:r['species'] for r in rows.values()}
class_map={'79':'SUSTENTADA','341':'SUSTENTADA','342':'SUSTENTADA','355':'SUSTENTADA',
           '164':'INCONCLUSIVA','211':'INCONCLUSIVA','230':'INCONCLUSIVA','269':'INCONCLUSIVA','284':'INCONCLUSIVA','322':'INCONCLUSIVA','348':'INCONCLUSIVA'}
why={
 '164':('No direct spanning read; paired support is non-specific (75 total/64 proper/4 MAPQ30).','No unique junction-spanning fragment; internal COX1/ND6 transitions are competing repeat hypotheses.'),
 '211':('No direct spanning read; 16 pairs (13 proper/MAPQ30) do not discriminate the H001 termini.','Direct H001 END→START specificity test with competitive contexts.'),
 '230':('No direct spanning read; 42 pairs (34 proper/31 MAPQ30) are not junction-specific.','Direct terminal-specificity control for the historical core.'),
 '269':('57/46/39 bounded-flank spans are present, but the independent C010 assessment found anchor-context ambiguity and no validated junction-specific support.','Competitive-reference/repeat-context test resolving C010 terminal flanks.'),
 '284':('No direct spanning read; five paired records, none MAPQ30, while CYTB→repeat support is internal only.','Direct C021 END→START test with repeat-aware specificity control.'),
 '322':('The current Artemis/selected C028 remains unrotated (rrnS starts at position 73). The strict terminal assay found 0 spans and 0 pairs. The 92/82/66 and 97/87/69 counts belong to a proposed 12S-rotated diagnostic reference, not the current selected representation, and are internal-continuity counts without junction-specific validation.','A terminal END→START test on the current unrotated C028 would be needed only if the original strict assay is to be independently revisited; the proposed 12S rotation is not applied.'),
 '348':('Current post-RC C079 test: zero spans and zero compatible pairs despite mapped terminal halves (diagnostic END mean 279.9×, START mean 186.4×; minimum 6 and 28). Pre-RC result was not transferred.','A specific current-C079 END→START signal or independent long-range evidence.'),
}
why['322']=('The current selected C028 strict terminal assay found 0 spans and 0 pairs. Direct extraction shows the historical 97/87/69 and 92/82/66 reference actually tested the superseded adjacency old[290]|old[291], not the current terminal old[16990]|old[1] or hypothetical 12S cut old[72]|old[73].','A specific test of the current C028 terminal junction would be required; historical counts are invalid for that inference.')
out=ROOT/'reports/co784_end_start_current_reassessment.tsv'
cols=['sample','species','representation','bp','sequence_sha256','test_and_results','specific_independent_fragments','ambiguous_support','controls','classification','justification','evidence_missing']
with out.open('w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=cols,delimiter='\t'); w.writeheader()
 for sid in ['79','164','211','230','269','284','322','341','342','348','355']:
  r=rows[sid]; cls=class_map[sid]
  if sid in ('79','341','342','355'):
   spec=f"anchor20={r['spanning_anchor20_unique']} MAPQ30={r['spanning_anchor20_mapq30']}; anchor30={r['spanning_anchor30_unique']} MAPQ30={r['spanning_anchor30_mapq30']}"
   amb=f"paired={r['junction_compatible_pairs']} (proper={r['junction_compatible_pairs_proper']}, MAPQ30={r['junction_compatible_pairs_mapq30']})"
   ctl='Terminal and initial flanks unique in selected sequence; standardized assay reports UNIQUE_JUNCTION_SUPPORT.'
   just='Specific continuous reads cross artificial 500|501 with unique flanks and MAPQ≥30.'; miss='None for END→START classification.'
  else:
   spec='0'; amb=f"spans20/30/40={r['spanning_anchor20_mapq30']}/{r['spanning_anchor30_mapq30']}/{r['spanning_anchor40_mapq30']}; pairs={r['junction_compatible_pairs']} (proper={r['junction_compatible_pairs_proper']}, MAPQ30={r['junction_compatible_pairs_mapq30']})"; ctl='Flank/control result is insufficient to exclude competing repeat mappings.'; just,miss=why[sid]
  if sid in ('79','341','342','355'):
   testpath=f"{r['junction_reference']}; reports/end_start_standardized_current_rotated/{sid}_current_result.tsv; reports/end_start_standardized_current_rotated/{sid}.minimap2.log"
  else:
   testpath=f"{r['junction_reference']}; reports/end_start_standardized/{sid}.log; reports/end_start_standardized/{sid}.sorted.bam"
  w.writerow({'sample':sid,'species':r['species'],'representation':r['selected_fasta'],'bp':r['bp'],'sequence_sha256':r['sequence_sha256'],'test_and_results':testpath,'specific_independent_fragments':spec,'ambiguous_support':amb,'controls':ctl,'classification':cls,'justification':just,'evidence_missing':miss})
 for sid,r in extra.items(): w.writerow({'sample':sid,'species':r['species'],'representation':r['selected_fasta'],'bp':r['bp'],'sequence_sha256':r['sequence_sha256'],'test_and_results':r['test_realizado'],'specific_independent_fragments':r['specific'],'ambiguous_support':r['ambiguous'],'controls':r['controls'],'classification':r['classification'],'justification':r['justification'],'evidence_missing':r['faltante']})

md=ROOT/'reports/co784_end_start_current_reassessment.md'
with md.open('w') as h:
 h.write('# Reavaliação final das junções END→START\n\n')
 h.write('Os testes padronizados existentes foram reutilizados para as 10 representações contínuas já testadas. Foi executado nesta etapa somente o teste da representação corrente C079 de 348, porque o BAM anterior correspondia ao C079 pré-reverso complementar. Nenhuma montagem, concatenação ou reanotação foi feita.\n\n')
 h.write('## Classificação\n\n')
 h.write('- **SUSTENTADA:** 79, 341, 342 e 355; há reads individuais atravessando 500|501 com flancos únicos e MAPQ≥30.\n')
 h.write('- **INCONCLUSIVA:** 164, 211, 230, 269, 284, 322 e 348. Ausência/ambiguidade de reads específicos não é evidência de linearidade. Em 322, a reconciliação por sequência mostrou que as contagens históricas usam a adjacência superseded `old[290]|old[291]`; não são o corte hipotético em 12S nem a junção terminal corrente. 269 mantém discrepância entre ensaios/controles; 348 foi testada na C079 corrente e não teve spans.\n')
 h.write('- **NÃO TESTÁVEL:** 283; não há uma representação contínua completa. A borda mtDNA→repeat foi examinada, mas não é END→START.\n\n')
 h.write('## 283\n\n')
 h.write('Os blocos C013/NODE_1/NODE_2/NODE_3/NODE_7/NODE_11/NODE_14 permanecem separados. A ligação única entre blocos não foi demonstrada; não houve concatenação.\n')

# Sequence-first reconciliation of the historical terminal junction and the
# post-rotation 12S cut.  This is documentary only: no mappings are run here.
recon=ROOT/'reports/co784_end_start_reconciliation_v2.tsv'
recon_rows=[
 ['79','C003','18199','f64b1d9d5283501494718cb440a473effbf9d992d2c043cc268a4611028fc726','working/79_circular_junction/C003.junction.fasta','a5e354a74150f30534920263dc8cedc8be1619840564cf904eb8d278b92b8caa','old[18199]|old[1]','19/17 specific spans; 20 pairs','old[18199]|old[1] -> current[18128]|current[18129]','reports/end_start_standardized_current_rotated/79_end_start_1000bp.fasta','7767927d823ee0ea55fb8da33b0b33cfddf60da640778b1410184314c4eea9fb','old[71]|old[72] = current[18199]|current[1]; 41/28/23 spans (20/30/40), 53 pairs','Original terminal support retained; current 12S-cut test is internal continuity, not a replacement.'],
 ['341','C033','16797','23246a28b056ba33c32b98c9bde05fc618ed48f0281be5bf0725045970e01415','working/341_C033_circular_junction/run1/JUNCTION.analysis_only.fasta','c7448129e684a3409adc3fd5e9362f40396893bdf1475f7761962e0dadbf136c','old[16797]|old[1]','249/201 specific spans; 280 pairs','old[16797]|old[1] -> current[16727]|current[16728]','reports/end_start_standardized_current_rotated/341_end_start_1000bp.fasta','4a54309dee36c91c4440a517ec1b70c6d80ccbb7efbeb8cb178d470f86bbdba4','old[70]|old[71] = current[16797]|current[1]; 207/173/136 spans (20/30/40), 247 pairs','Original terminal support retained; current 12S-cut test is internal continuity, not a replacement.'],
 ['342','C035','16818','7c189f988e303bd4a9f33cc7f480ed42f28017e117cbb3586c4730734ad42c66','working/342_C035_circular_junction/run1/JUNCTION.analysis_only.fasta','9aa349a0df3cf217bc89bc763280d303b2d31a6ce0a027a2ba685afcd7b04f45','old[16818]|old[1]','165/128 specific spans; 188 pairs','old[16818]|old[1] -> current[16745]|current[16746]','reports/end_start_standardized_current_rotated/342_end_start_1000bp.fasta','887945c5fef2734a7a4c44cea03e1aedbeaab68e1159e2a4af16e2e8aea7282c','old[73]|old[74] = current[16818]|current[1]; 152/122/98 spans (20/30/40), 181 pairs','Original terminal support retained; current 12S-cut test is internal continuity, not a replacement.'],
 ['355','C041','16832','231bccf6a9650025240938e967c54c977931b572041bde8f276cf870cc2ac5b1','working/355_C041_circular_junction/run3/JUNCTION.analysis_only.fasta','1bfb823e772ae2c77340baab3e97769e127a2b67d207915035ae0833acc647c','old[16832]|old[1]','192/165 specific spans; 236 pairs','old[16832]|old[1] -> current[16761]|current[16762]','reports/end_start_standardized_current_rotated/355_end_start_1000bp.fasta','76019303b618f8d11590dc166526bc36f56a2bfc8da5811c9c9a8feef5bff5','old[71]|old[72] = current[16832]|current[1]; 251/212/172 spans (20/30/40), 314 pairs','Original terminal support retained; current 12S-cut test is internal continuity, not a replacement.'],
 ['322','C028','16990','8f4d898e991bd42fa6d09db64906c17ad5538a61c385095fb55600b0639f826b','working/322_C028_circular_junction/run1/JUNCTION.analysis_only.fasta','e67d49f61fac367a373fabeace1c35d4e08251fee0805ab93595fe2b0cbb5e5b','old[16990]|old[1]','0 spans; 0 pairs; internal control 56/52','No rotation: current selected C028 remains old[16990]|old[1]','reports/end_start_standardized/322_end_start_1000bp.fasta','3ac579ddf3dfabc5a5d21665388c5d224e93607d1111d8b4989227631542b170','Direct extraction shows this diagnostic reference is from the superseded standardized copy: superseded-parent[16491..16990]|superseded-parent[1..500] = original old[16990]|old[291], not old[72]|old[73] or old[16990]|old[1]. Raw 97/87/69 or 92/82/66 are not assignable to either target junction.','The algebraic hypothetical old[73] rotation would give 12S cut old[72]|old[73] = proposed[16990]|proposed[1] and original terminal old[16990]|old[1] = proposed[16918]|proposed[16919], but no existing diagnostic reference represents that proposed sequence; C028 was not rotated.']
]
# Correct the 322 row from direct sequence extraction.  The long literal
# above is retained only as historical context; this value is authoritative.
recon_rows[-1][11] = ('Direct extraction shows this diagnostic reference is from the superseded standardized copy: '
                      'superseded-parent[16491..16990]+superseded-parent[1..500] = '
                      'original old[16781..16990]+old[1..290], so it tests the natural internal '
                      'adjacency old[290]|old[291]. It is not old[72]|old[73] or old[16990]|old[1]. '
                      'Raw 97/87/69 or 92/82/66 are not assignable to either target junction.')
recon_rows[-1][12] = ('The algebraic hypothetical old[73] rotation would give 12S cut '
                      'old[72]|old[73] = proposed[16990]|proposed[1] and original terminal '
                      'old[16990]|old[1] = proposed[16918]|proposed[16919], but no existing '
                      'diagnostic reference represents that proposed sequence; C028 was not rotated.')
# Final sequence-first wording correction: old[290]|old[291] is a natural
# internal adjacency, valid for internal continuity only, not for closure.
recon_rows[-1][11] = ('Direct extraction shows the diagnostic was built from the superseded '
                      'standardized copy: superseded-parent[16491..16990]+superseded-parent[1..500] '
                      '= original old[16781..16990]+old[1..290], so it tests the natural internal '
                      'adjacency old[290]|old[291]. It is not old[72]|old[73] or old[16990]|old[1]; '
                      '97/87/69 and 92/82/66 are not assignable to either target closure junction.')
recon_rows[-1][12] = ('The hypothetical old[73] rotation would give old[72]|old[73] = '
                      'proposed[16990]|proposed[1] and old[16990]|old[1] = proposed[16918]|proposed[16919]. '
                      'No diagnostic reference represents that proposed sequence; C028 was not rotated.')
recon_cols=['sample','candidate','bp','original_source_sha256','original_junction_reference','original_junction_reference_sha256','original_adjacency','original_result','coordinate_transform_to_current','new_12S_reference','new_12S_reference_sha256','new_12S_cut_result','interpretation']
with recon.open('w',newline='') as h:
 w=csv.writer(h,delimiter='\t'); w.writerow(recon_cols); w.writerows(recon_rows)

# Explicit sequence correspondence for the 500|501 diagnostic boundary.
seqrep=ROOT/'reports/co784_end_start_sequence_correspondence.tsv'
seq_cols=['sample','parental_file','parental_sha256','diagnostic_file','diagnostic_sha256','diagnostic_boundary','left_flank_parent_coordinates','right_flank_parent_coordinates','adjacency_identity','notes']
seq_rows=[
 ['79','pilot/Sphaenorhynchus palustris/novoplasty_unfiltered_optimization/seed_A/k33Circularized_assembly_1_CO784_79_unfiltered_Seed_A_k33.fasta','f64b1d9d5283501494718cb440a473effbf9d992d2c043cc268a4611028fc726','working/79_circular_junction/C003.junction.fasta','a5e354a74150f30534920263dc8cedc8be1619840564cf904eb8d278b92b8caa','500|501','17700..18199','1..500','original terminal old[18199]|old[1]','Exact 500-bp flanks; pre-rotation C003.'],
 ['79','artemis_ready/all_species/079_Sphaenorhynchus_palustris.fasta','2b7f1bbbdef9d3b1cc753755c5f4709f03bb7dea3a792f728842ce13fc009d96','reports/end_start_standardized_current_rotated/79_end_start_1000bp.fasta','7767927d823ee0ea55fb8da33b0b33cfddf60da640778b1410184314c4eea9fb','500|501','17700..18199','1..500','12S cut current[N]|current[1] = old[71]|old[72]','Current sequence is the 12S-rotated permutation.'],
 ['341','pilot/Dasypops schirchi/novoplasty_unfiltered_optimization/seed_B/k21Circularized_assembly_1_CO784_341_unfiltered_Seed_B_k21.fasta','23246a28b056ba33c32b98c9bde05fc618ed48f0281be5bf0725045970e01415','working/341_C033_circular_junction/run1/JUNCTION.analysis_only.fasta','c7448129e684a3409adc3fd5e9362f40396893bdf1475f7761962e0dadbf136c','500|501','16298..16797','1..500','original terminal old[16797]|old[1]','Exact 500-bp flanks; pre-rotation C033.'],
 ['341','artemis_ready/all_species/341_Dasypops_schirchi.fasta','62a94a0ac0334de3dc5f7f5cd3e6721225ce9b39b8fbccf56d0f39f8ba1f0cb6','reports/end_start_standardized_current_rotated/341_end_start_1000bp.fasta','4a54309dee36c91c4440a517ec1b70c6d80ccbb7efbeb8cb178d470f86bbdba4','500|501','16298..16797','1..500','12S cut current[N]|current[1] = old[70]|old[71]','Current sequence is the 12S-rotated permutation.'],
 ['342','pilot/Stereocyclops incrassatus/novoplasty_unfiltered_optimization/seed_A/k21Circularized_assembly_1_CO784_342_unfiltered_Seed_A_k21.fasta','7c189f988e303bd4a9f33cc7f480ed42f28017e117cbb3586c4730734ad42c66','working/342_C035_circular_junction/run1/JUNCTION.analysis_only.fasta','9aa349a0df3cf217bc89bc763280d303b2d31a6ce0a027a2ba685afcd7b04f45','500|501','16319..16818','1..500','original terminal old[16818]|old[1]','Exact 500-bp flanks; pre-rotation C035.'],
 ['342','artemis_ready/all_species/342_Stereocyclops_incrassatus.fasta','963f40f7d4f35d393f19abeeacb373529dcb9be2ee08aadac86ebe5295560930','reports/end_start_standardized_current_rotated/342_end_start_1000bp.fasta','887945c5fef2734a7a4c44cea03e1aedbeaab68e1159e2a4af16e2e8aea7282c','500|501','16319..16818','1..500','12S cut current[N]|current[1] = old[73]|old[74]','Current sequence is the 12S-rotated permutation.'],
 ['355','pilot/Stereocyclops histrio/novoplasty_unfiltered_optimization/seed_A/k21Circularized_assembly_1_CO784_355_unfiltered_Seed_A_k21.fasta','231bccf6a9650025240938e967c54c977931b572041bde8f276cf870cc2ac5b1','working/355_C041_circular_junction/run3/JUNCTION.analysis_only.fasta','1bfb823e772ae2c77340baab3e97769e127a2b67d207915035ae0833acc647c','500|501','16333..16832','1..500','original terminal old[16832]|old[1]','Exact 500-bp flanks; pre-rotation C041.'],
 ['355','artemis_ready/all_species/355_Stereocyclops_histrio.fasta','422df9718b3d61062f0144bb9714f4f079d191ec42b8f397eab7ebd1f2778867','reports/end_start_standardized_current_rotated/355_end_start_1000bp.fasta','76019303b618f8d11590dc166526bc36f56a2bfc8da5811c9c9a8feef5bff5','500|501','16333..16832','1..500','12S cut current[N]|current[1] = old[71]|old[72]','Current sequence is the 12S-rotated permutation.'],
 ['322','pilot/Thoropa miliaris/novoplasty_unfiltered_optimization/seed_A/k33Contigs_1_CO784_322_unfiltered_Seed_A_k33.fasta','8f4d898e991bd42fa6d09db64906c17ad5538a61c385095fb55600b0639f826b','working/322_C028_circular_junction/run1/JUNCTION.analysis_only.fasta','e67d49f61fac367a373fabeace1c35d4e08251fee0805ab93595fe2b0cbb5e5b','500|501','16491..16990','1..500','current selected terminal old[16990]|old[1]','Exact flanks; strict terminal assay.'],
 ['322','standardized_origin/sample322_C028_standardized.fasta','a346886d24a68051dbfbb4b9824c24661d21d8749a5321541370bbc05061e595','reports/end_start_standardized/322_end_start_1000bp.fasta','3ac579ddf3dfabc5a5d21665388c5d224e93607d1111d8b4989227631542b170','500|501','superseded-parent[16491..16990] = original old[16781..16990]','superseded-parent[1..500] = original old[291..790]','actual diagnostic adjacency = natural internal original old[290]|old[291]','Analysis-only superseded rotation; valid for internal continuity only; not the original terminal closure and not the hypothetical old[73] representation.']
]
with seqrep.open('w',newline='') as h:
 w=csv.writer(h,delimiter='\t'); w.writerow(seq_cols); w.writerows(seq_rows)

finalrep=ROOT/'reports/co784_origin_12S_final_status.tsv'
final_cols=['sample','species','current_origin_or_orientation','junction_status','transformation_applied','pending','annotation_and_biology_note']
final_rows=[
 ['79','Sphaenorhynchus palustris','12S at position 1','SUSTENTADA','12S rotation applied','None for origin standardization','Feature coordinates were transformed and validated; this preserves annotations but does not by itself validate biological boundaries.'],
 ['341','Dasypops schirchi','12S at position 1','SUSTENTADA','12S rotation applied','None for origin standardization','Feature coordinates were transformed and validated; biological boundary interpretation remains separate.'],
 ['342','Stereocyclops incrassatus','12S at position 1','SUSTENTADA','12S rotation applied','None for origin standardization','Feature coordinates were transformed and validated; biological boundary interpretation remains separate.'],
 ['355','Stereocyclops histrio','12S at position 1','SUSTENTADA','12S rotation applied','None for origin standardization','Feature coordinates were transformed and validated; biological boundary interpretation remains separate.'],
 ['348','Chiasmocleis veracruz','Current orientation; 12S not standardized','INCONCLUSIVA','Reverse complement only; no rotation','Terminal END/START support not observed in current C079','Reverse-complement validation preserved feature sequences and strands; this is not evidence for circularity or gene-boundary validation.'],
 ['164','Chiasmocleis schubarti','Current orientation','INCONCLUSIVA','None','No specific terminal END/START support; repeat-associated alternatives remain','No sequence or annotation transformation applied.'],
 ['211','Trachycephalus mesophaeus','Current orientation','INCONCLUSIVA','None','Terminal-specific test remains insufficient','No sequence or annotation transformation applied.'],
 ['230','Nyctimantis brunoi','Current orientation','INCONCLUSIVA','None','Historical-core END/START specificity unresolved','No sequence or annotation transformation applied.'],
 ['269','Chiasmocleis gnoma','Current orientation','INCONCLUSIVA','None','Flank support is not specific in competing repeat contexts','No sequence or annotation transformation applied.'],
 ['284','Phyllodytes melanomystax','Current orientation','INCONCLUSIVA','None','Internal repeat transition does not establish terminal junction','No sequence or annotation transformation applied.'],
 ['322','Thoropa miliaris','Current orientation; 12S rotation proposed only','INCONCLUSIVA','None; proposed diagnostic copy not applied','Strict current C028 terminal test 0; historical 97/87/69 and 92/82/66 reference the superseded adjacency old[290]|old[291], not the hypothetical 12S or current terminal cut','No sequence or annotation transformation applied; annotation preservation is distinct from biological boundary validation.'],
 ['283','Phyllodytes maculosus','Fragmented; no common origin applicable','NÃO TESTÁVEL','None; no concatenation','No continuous complete representation for a terminal-junction test','Separate contigs remain unjoined; no sequence or annotation transformation applied.']
]
final_rows[10][5]='Strict current C028 terminal test 0; historical 97/87/69 and 92/82/66 reference superseded adjacency old[290]|old[291], not the hypothetical 12S or current terminal cut'
with finalrep.open('w',newline='') as h:
 w=csv.writer(h,delimiter='\t'); w.writerow(final_cols); w.writerows(final_rows)
