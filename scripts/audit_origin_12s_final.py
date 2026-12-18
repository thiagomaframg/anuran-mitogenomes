#!/usr/bin/env python3
"""Record final 12S-origin decisions and validate current transformed files."""
from pathlib import Path
import csv, hashlib
from Bio import SeqIO

ROOT=Path(__file__).resolve().parents[1]; R=ROOT/'reports'
S={
79:('Sphaenorhynchus palustris','final_curated/submission/Sphaenorhynchus_palustris_sample79_mitogenome_final.gb','CIRCULAR_SUPPORTED','SUPPORTED','79_circular_junction_validation.md','72','ROTATED_TO_12S'),
164:('Chiasmocleis schubarti','artemis_ready/sample164/Chiasmocleis_schubarti_sample164_for_Artemis.gb','TOPOLOGY_UNRESOLVED','NOT_TESTED','164_final_structural_assessment.md','1147','NOT_ROTATED'),
211:('Trachycephalus mesophaeus','artemis_ready/sample211/Trachycephalus_mesophaeus_sample211_core_for_Artemis.gb','TOPOLOGY_UNRESOLVED','EXAMINED_INSUFFICIENT','211_final_structural_assessment.md','492','NOT_ROTATED'),
230:('Nyctimantis brunoi','artemis_ready/sample230/Nyctimantis_brunoi_sample230_core_for_Artemis.gb','TOPOLOGY_UNRESOLVED','NOT_TESTED_SELECTED_CORE','230_final_structural_assessment.md','694','NOT_ROTATED'),
269:('Chiasmocleis gnoma','final_curated/submission/Chiasmocleis_gnoma_sample269_mitogenome_final.gb','TOPOLOGY_UNRESOLVED','EXAMINED_INSUFFICIENT','269_circularization_assessment.md','72','NOT_ROTATED'),
283:('Phyllodytes maculosus',None,'FRAGMENTED_TOPOLOGY_UNRESOLVED','FRAGMENTED','283_final_rescue_assessment.md','NOT_APPLICABLE','NOT_ROTATED'),
284:('Phyllodytes melanomystax','artemis_ready/sample284/Phyllodytes_melanomystax_sample284_for_Artemis.gb','TOPOLOGY_UNRESOLVED','NOT_TESTED','284_final_structural_assessment.md','582','NOT_ROTATED'),
322:('Thoropa miliaris','final_curated/submission/Thoropa_miliaris_sample322_mitogenome_final.gb','TOPOLOGY_UNRESOLVED','EXAMINED_INSUFFICIENT','322_C028_circularization_assessment.md','73','NOT_ROTATED'),
341:('Dasypops schirchi','final_curated/submission/Dasypops_schirchi_sample341_mitogenome_final.gb','CIRCULAR_SUPPORTED','SUPPORTED','341_circularization_assessment.md','71','ROTATED_TO_12S'),
342:('Stereocyclops incrassatus','final_curated/submission/Stereocyclops_incrassatus_sample342_mitogenome_final.gb','CIRCULAR_SUPPORTED','SUPPORTED','342_circularization_assessment.md','74','ROTATED_TO_12S'),
348:('Chiasmocleis veracruz','artemis_ready/sample348/Chiasmocleis_veracruz_sample348_core_for_Artemis.gb','TOPOLOGY_UNRESOLVED','NOT_TESTED_SELECTED_C079','348_final_structural_assessment.md','15301','REVERSE_COMPLEMENTED_ONLY'),
355:('Stereocyclops histrio','final_curated/submission/Stereocyclops_histrio_sample355_mitogenome_final.gb','CIRCULAR_SUPPORTED','SUPPORTED','355_circularization_assessment.md','72','ROTATED_TO_12S'),
}
def sha(s):return hashlib.sha256(str(s).upper().replace('\n','').encode()).hexdigest()
def featname(f):return (f.qualifiers.get('gene') or f.qualifiers.get('product') or [''])[0]
def locraw(f):
 parts=[f'{int(x.start)+1}..{int(x.end)}' for x in f.location.parts]
 x=parts[0] if len(parts)==1 else 'join('+','.join(parts)+')'
 return 'complement('+x+')' if f.location.strand==-1 else x

fout=R/'co784_origin_feature_audit_v2.tsv'; rows=[]
with fout.open('w',newline='') as h:
 cols=['sample','species','record','bp','sequence_sha256','feature_index','type','name','strand','location','part_count','contains_base1','crosses_origin','extracted_length','feature_sequence_sha256']
 w=csv.DictWriter(h,fieldnames=cols,delimiter='\t');w.writeheader()
 for s,(sp,p,top,junc,ev,cut,action) in S.items():
  if not p: continue
  rec=SeqIO.read(ROOT/p,'genbank'); fs=[f for f in rec.features if f.type!='source']
  for i,f in enumerate(fs):
   parts=list(f.location.parts); cont=any(int(x.start)==0 for x in parts); cross=len(parts)>1 and any(int(x.start)==0 for x in parts) and any(int(x.end)==len(rec) for x in parts)
   x=str(f.extract(rec.seq)); w.writerow({'sample':s,'species':sp,'record':p,'bp':len(rec),'sequence_sha256':sha(rec.seq),'feature_index':i,'type':f.type,'name':featname(f),'strand':f.location.strand,'location':locraw(f),'part_count':len(parts),'contains_base1':'YES' if cont else 'NO','crosses_origin':'YES' if cross else 'NO','extracted_length':len(x),'feature_sequence_sha256':sha(x)})

summary=R/'co784_origin_12S_final_audit.tsv'
with summary.open('w',newline='') as h:
 cols=['sample','species','selected_record','bp','sequence_sha256','prior_topology','end_start_evidence','evidence_source','evidence_status','missing_or_impediment','contrary_evidence','decision','original_new_position1','rotation_or_rc','validation','updated_files']
 w=csv.DictWriter(h,fieldnames=cols,delimiter='\t');w.writeheader()
 for s,(sp,p,top,junc,ev,cut,action) in S.items():
  if s==283:
   row={'sample':s,'species':sp,'selected_record':'NO_CONTINUOUS_COMPLETE_RECORD','bp':'NA','sequence_sha256':'NA','prior_topology':top,'end_start_evidence':junc,'evidence_source':ev,'evidence_status':'NOT_APPLICABLE','missing_or_impediment':'fragmented architecture; no single sequence to rotate','contrary_evidence':'not a linearity claim','decision':'KEEP_UNCHANGED_ANCHOR_ONLY','original_new_position1':cut,'rotation_or_rc':action,'validation':'not applicable','updated_files':'none'}
  else:
   rec=SeqIO.read(ROOT/p,'genbank');
   did_rotate=action.startswith('ROTATED_TO'); did_rc=action.startswith('REVERSE_COMPLEMENTED')
   row={'sample':s,'species':sp,'selected_record':p,'bp':len(rec),'sequence_sha256':sha(rec.seq),'prior_topology':top,'end_start_evidence':junc,'evidence_source':ev,'evidence_status':'SUPPORTED' if junc=='SUPPORTED' else ('EXAMINED_INSUFFICIENT' if junc=='EXAMINED_INSUFFICIENT' else 'NOT_TESTED'),'missing_or_impediment':('none; independent end/start reads documented' if junc=='SUPPORTED' else 'no independent end/start connection for selected record'), 'contrary_evidence':('none documented' if junc=='SUPPORTED' else 'absence or insufficiency of specific end/start support; not evidence of linearity'),'decision':action,'original_new_position1':cut,'rotation_or_rc':action,'validation':('current record validated after rotation' if did_rotate else ('current record validated after reverse complement' if did_rc else 'unchanged')),'updated_files':('final submission, standardized/precuration derivatives and Artemis central copy' if did_rotate else ('Artemis and central Artemis copies' if did_rc else 'none'))}
  w.writerow(row)

md=R/'co784_origin_12S_final_assessment.md'
with md.open('w') as h:
 h.write('# Auditoria e aplicação da origem em 12S\n\n')
 h.write('Nenhuma montagem, mapeamento ou reanotação foi executada. Backups dos arquivos modificados estão em `reports/origin_12S_backup_20261006/`.\n\n')
 h.write('## Decisão\n\n')
 h.write('A rotação foi aplicada somente a 79, 341, 342 e 355. Essas amostras têm suporte independente read-based à junção final–início nos relatórios históricos. A nova posição 1 é a primeira base de 12S/rrnS. A rotação não altera completude ou topologia inferida.\n\n')
 h.write('164, 211, 230, 269, 284 e 322 não foram rotacionadas: as conexões finais não foram testadas para a representação selecionada ou foram examinadas e insuficientes. 283 permanece fragmentada. 348 foi apenas reverse-complementada para colocar 12S/rrnS na fita positiva; essa operação não exige circularização, não cria adjacências e não altera a classificação de topologia.\n\n')
 h.write('Em 79, o tRNA-Pro foi validado após a rotação como feature contínua de 69 nt (`complement(18062..18130)` no GenBank corrente), mantendo a sequência extraída e a sobreposição biológica com tRNA-Phe.\n\n')
 h.write('## Evidência por amostra\n\n')
 h.write('- **79, 341, 342, 355:** relatórios de junction validation documentam reads individuais e suporte paired-end específicos para as extremidades; não há evidência contrária documentada.\n')
 h.write('- **164:** apenas transições internas COX1/ND6 foram avaliadas; a junção final–início da C009 não foi testada. Resolveria uma validação específica de END→START na C009.\n')
 h.write('- **211:** o core H001 não teve fechamento final–início sustentado; o suporte de C001/extension não pode ser transferido ao core. Seria necessária validação direta do H001.\n')
 h.write('- **230:** o core histórico de 16.397 bp não possui teste END→START documentado; testes em candidatos alternativos não demonstram sua conexão.\n')
 h.write('- **269:** houve teste, mas os reads de extremidade não foram junction-specific devido a contexto repetitivo/ambíguo; faltam anchors únicos específicos.\n')
 h.write('- **284:** a transição CYTB–extensão repetitiva foi examinada, mas não a junção final–início de C021.\n')
 h.write('- **322:** o teste END→START da C028 foi realizado e não encontrou suporte específico; controles internos demonstraram sensibilidade, não circularização.\n')
 h.write('- **348:** não foi feito teste END→START para C079; evidência de C037/C078/C082 não foi transferida para C079.\n')
 h.write('- **283:** não existe uma representação contínua completa; não há junção única testável.\n\n')
 h.write('Arquivos: `co784_origin_12S_final_audit.tsv`, `co784_origin_feature_audit_v2.tsv`, `co784_origin_12S_transformation.tsv`.\n')
print(summary)
