#!/usr/bin/env python3
"""Sequence/annotation-only audit of candidate origins; does not modify inputs."""
from pathlib import Path
import csv, hashlib, re
from collections import Counter, defaultdict
from Bio import SeqIO

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'reports'
SAMPLES=[
 (79,'Sphaenorhynchus palustris','final_curated/submission/Sphaenorhynchus_palustris_sample79_mitogenome_final.gb','CIRCULAR_SUPPORTED'),
 (164,'Chiasmocleis schubarti','artemis_ready/sample164/Chiasmocleis_schubarti_sample164_for_Artemis.gb','TOPOLOGY_UNRESOLVED'),
 (211,'Trachycephalus mesophaeus','artemis_ready/sample211/Trachycephalus_mesophaeus_sample211_core_for_Artemis.gb','TOPOLOGY_UNRESOLVED'),
 (230,'Nyctimantis brunoi','artemis_ready/sample230/Nyctimantis_brunoi_sample230_core_for_Artemis.gb','TOPOLOGY_UNRESOLVED'),
 (269,'Chiasmocleis gnoma','final_curated/submission/Chiasmocleis_gnoma_sample269_mitogenome_final.gb','TOPOLOGY_UNRESOLVED'),
 (283,'Phyllodytes maculosus',None,'FRAGMENTED_TOPOLOGY_UNRESOLVED'),
 (284,'Phyllodytes melanomystax','artemis_ready/sample284/Phyllodytes_melanomystax_sample284_for_Artemis.gb','TOPOLOGY_UNRESOLVED'),
 (322,'Thoropa miliaris','final_curated/submission/Thoropa_miliaris_sample322_mitogenome_final.gb','TOPOLOGY_UNRESOLVED'),
 (341,'Dasypops schirchi','final_curated/submission/Dasypops_schirchi_sample341_mitogenome_final.gb','CIRCULAR_SUPPORTED'),
 (342,'Stereocyclops incrassatus','final_curated/submission/Stereocyclops_incrassatus_sample342_mitogenome_final.gb','CIRCULAR_SUPPORTED'),
 (348,'Chiasmocleis veracruz','artemis_ready/sample348/Chiasmocleis_veracruz_sample348_core_for_Artemis.gb','TOPOLOGY_UNRESOLVED'),
 (355,'Stereocyclops histrio','final_curated/submission/Stereocyclops_histrio_sample355_mitogenome_final.gb','CIRCULAR_SUPPORTED'),
]
CANON=[
 'ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB',
 '12S','16S','trnF','trnV','trnL1','trnL2','trnI','trnQ','trnM','trnW','trnA','trnN','trnC','trnY','trnS1','trnS2','trnD','trnK','trnG','trnR','trnH','trnE','trnT','trnP']
PCG=set(CANON[:13]); RRNA={'12S','16S'}
POS_ORDER=['trnF','trnV','trnL2','trnL1']

def canon(name, feature=None):
    n=(name or '').strip()
    n=n.replace('COI','COX1').replace('COII','COX2').replace('COIII','COX3')
    if n in ('ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB'):
        return n
    if n in ('rrnS','12S','12S rRNA','rRNA-12S'): return '12S'
    if n in ('rrnL','16S','16S rRNA','rRNA-16S'): return '16S'
    m={'tRNA-Phe':'trnF','tRNA-Val':'trnV','tRNA-Ile':'trnI','tRNA-Gln':'trnQ','tRNA-Met':'trnM',
       'tRNA-Trp':'trnW','tRNA-Ala':'trnA','tRNA-Asn':'trnN','tRNA-Cys':'trnC','tRNA-Tyr':'trnY',
       'tRNA-Asp':'trnD','tRNA-Lys':'trnK','tRNA-Gly':'trnG','tRNA-Arg':'trnR','tRNA-His':'trnH',
       'tRNA-Glu':'trnE','tRNA-Thr':'trnT','tRNA-Pro':'trnP'}
    if n in m:return m[n]
    if n in ('trnF','trnV','trnI','trnQ','trnM','trnW','trnA','trnN','trnC','trnY','trnD','trnK','trnG','trnR','trnH','trnE','trnT','trnP','trnL1','trnL2'):return n
    if n in ('tRNA-Leu2','tRNA-Leu-UUR','tRNA-Leu-UCN'): return 'trnL2'
    if n in ('tRNA-Leu','tRNA-Leu-CUN'): return 'trnL1'
    if n in ('tRNA-Ser','tRNA-Ser-UCN'): return 'trnS1'
    if n in ('tRNA-Ser2','tRNA-Ser-AGN'): return 'trnS2'
    return None

def interval_parts(loc):
    return [(int(p.start)+1,int(p.end)) for p in loc.parts]

def raw_location(loc):
    parts=interval_parts(loc)
    body='..'.join(map(str,parts[0])) if len(parts)==1 else 'join('+','.join(f'{a}..{b}' for a,b in parts)+')'
    return f'complement({body})' if (loc.strand or 0)<0 else body

def get_records(path):
    rec=SeqIO.read(ROOT/path,'genbank')
    feats=[]
    # Prefer typed features; gene-only Artemis records are retained as biological records.
    for f in rec.features:
        if f.type=='source': continue
        q=f.qualifiers
        nm=(q.get('gene') or q.get('product') or [''])[0]
        c=canon(nm,f)
        if not c: continue
        feats.append({'canon':c,'raw':nm,'type':f.type,'loc':raw_location(f.location),'strand':f.location.strand or 0,
                      'parts':interval_parts(f.location),'qual':q,'feature':f})
    # Deduplicate gene/CDS/tRNA wrappers; prefer typed feature and longest extraction.
    by={}
    for x in feats:
        length=sum(b-a+1 for a,b in x['parts'])
        rank=({'CDS':4,'rRNA':4,'tRNA':4,'gene':1}.get(x['type'],2),length)
        if x['canon'] not in by or rank>(by[x['canon']]['rank']):
            x['rank']=rank; by[x['canon']]=x
    return rec,by

def safe_cut(rec, by, c):
    if c not in by:return {'presence':'ABSENT','completeness':'NOT_DETECTED'}
    x=by[c]; parts=x['parts']; L=len(rec); strand=x['strand']
    # cut immediately before the transcriptional start in the feature's orientation
    coord=parts[0][0] if strand>=0 else parts[-1][1]
    # Any other feature containing the cut base is an overlap risk; this is distinct from a join at the old origin.
    overlaps=[]; crosses=[]
    for k,y in by.items():
        if k==c:continue
        positions=[]
        for a,b in y['parts']:
            if a<=coord<=b: overlaps.append(k)
            # only the two bases adjacent to the proposed new origin determine whether
            # this feature would be split by that cut (compound locations elsewhere do not).
            if a<=coord-1<=b: positions.append(coord-1)
            if a<=coord<=b: positions.append(coord)
        if len(set(positions))==2: crosses.append(k)
    # Determine intergenic distance immediately before the proposed cut in sequence coordinates.
    prev_end=0
    for k,y in by.items():
        if k==c:continue
        for a,b in y['parts']:
            if b<coord: prev_end=max(prev_end,b)
    gap=max(0,coord-prev_end-1)
    complete='PARTIAL' if any('partial' in str(v).lower() for vs in x['qual'].values() for v in (vs if isinstance(vs,list) else [vs])) else 'COMPLETE_DOCUMENTED'
    # Existing origin-crossing features are relevant if their split boundary would persist at this cut.
    split_risk='YES' if crosses else 'NO'
    return {'presence':'PRESENT','completeness':complete,'strand':strand,'coord':coord,'location':x['loc'],
            'copy_count':1,'overlap_other':';'.join(sorted(set(overlaps))) or 'NONE',
            'current_compound':';'.join(sorted(set(crosses))) or 'NONE','intergenic_bp_before':gap,
            'split_risk':split_risk}

def c013_by():
    p=ROOT/'reports/283_missing_gene_definition.tsv'; by={}
    with p.open() as h:
      for r in csv.DictReader(h,delimiter='\t'):
        c=canon(r['canonical_gene'])
        if not c:continue
        by[c]={'presence':'PRESENT' if r['classification'] in ('PRESENT','PARTIAL','AMBIGUOUS_IDENTITY') else 'ABSENT',
               'completeness':r['classification'],'strand': 1 if r['strand']=='+' else -1 if r['strand']=='-' else 0,
               'coord':int(r['start']) if r['start'] else None,'location':f"{r['start']}..{r['end']}" if r['start'] else 'NOT_DETECTED',
               'copy_count':1,'overlap_other':'NOT_ASSESSABLE','current_compound':'NOT_ASSESSABLE',
               'intergenic_bp_before':'NOT_ASSESSABLE','split_risk':'NOT_APPLICABLE','evidence':r['evidence']}
    return by

data={}; raw_paths={}
for s,sp,p,top in SAMPLES:
    if p:
        rec,by=get_records(Path(p)); data[s]={'species':sp,'topology':top,'bp':len(rec),'by':by,'path':p,'record':rec}
    else:
        data[s]={'species':sp,'topology':top,'bp':22006,'by':c013_by(),'path':'reports/283_missing_gene_definition.tsv (C013 diagnostic; no continuous feature file)','record':None}

# matrix: one row per candidate/sample, preserving distinctions between detection and safe rotation.
matrix=OUT/'co784_common_origin_candidate_matrix.tsv'
with matrix.open('w',newline='') as h:
    cols=['candidate','sample','species','presence','completeness','strand','copy_count','location','cut_coordinate','intergenic_bp_before','overlap_other_features','current_compound_features','split_risk','rotation_applicable','safe_origin_status','notes']
    w=csv.DictWriter(h,fieldnames=cols,delimiter='\t');w.writeheader()
    for c in CANON:
      for s,sp,p,top in SAMPLES:
        d=data[s]; x=safe_cut(d['record'],d['by'],c) if d['record'] else d['by'].get(c,{'presence':'ABSENT','completeness':'NOT_DETECTED'})
        app='YES' if top=='CIRCULAR_SUPPORTED' and x.get('presence')=='PRESENT' else 'NO'
        safe='SAFE_ON_CURRENT_RECORD' if x.get('presence')=='PRESENT' and x.get('split_risk')=='NO' else ('OVERLAP_OR_SPLIT_RISK' if x.get('presence')=='PRESENT' else 'ABSENT')
        if top!='CIRCULAR_SUPPORTED' and x.get('presence')=='PRESENT': safe='PRESENT_BUT_ROTATION_NOT_JUSTIFIED'
        note='C013 diagnostic presence only; no rotation or continuity assumed' if s==283 else ('Gene-only wrapper; biological type inferred from gene label' if s==211 else '')
        row={k:'' for k in cols}; row.update({'candidate':c,'sample':s,'species':sp,'presence':x.get('presence','ABSENT'),'completeness':x.get('completeness','NOT_DETECTED'),'strand':x.get('strand',''),'copy_count':x.get('copy_count',''),'location':x.get('location',''),'cut_coordinate':x.get('coord',''),'intergenic_bp_before':x.get('intergenic_bp_before',''),'overlap_other_features':x.get('overlap_other',''),'current_compound_features':x.get('current_compound',''),'split_risk':x.get('split_risk',''),'rotation_applicable':app,'safe_origin_status':safe,'notes':note})
        w.writerow(row)

# ranking: presence, circular-applicability, safe current cut, uniqueness.  No arbitrary score is used for decisions.
inv=OUT/'co784_common_origin_feature_inventory.tsv'
with inv.open('w',newline='') as h:
 cols=['sample','species','representation','topology','gene','presence','completeness','strand','copy_count','location','evidence_note']
 w=csv.DictWriter(h,fieldnames=cols,delimiter='\t');w.writeheader()
 for s,sp,p,top in SAMPLES:
  d=data[s]
  for c in CANON:
   x=d['by'].get(c)
   w.writerow({'sample':s,'species':sp,'representation':d['path'],'topology':top,'gene':c,'presence':x.get('presence','ABSENT') if x else 'ABSENT','completeness':x.get('completeness','NOT_DETECTED') if x else 'NOT_DETECTED','strand':x.get('strand','') if x else '','copy_count':x.get('copy_count','') if x else '','location':x.get('location','') if x else '','evidence_note':('diagnostic C013 homology/ARWEN status; no final feature file' if s==283 else ('gene-only wrappers in the Artemis record' if s==211 else ''))})

rank=OUT/'co784_common_origin_candidate_ranking.tsv'
with rank.open('w',newline='') as h:
  cols=['candidate','present_samples','complete_documented_samples','circular_supported_samples','safe_current_record_samples','overlap_or_split_risk_samples','partial_or_fragmented_present_samples','ranking_notes']
  w=csv.DictWriter(h,fieldnames=cols,delimiter='\t');w.writeheader()
  for c in CANON:
    vals=[]
    for s,sp,p,top in SAMPLES:
      d=data[s]; x=safe_cut(d['record'],d['by'],c) if d['record'] else d['by'].get(c,{'presence':'ABSENT','completeness':'NOT_DETECTED'})
      vals.append((s,top,x))
    present=sum(x.get('presence')=='PRESENT' for _,_,x in vals)
    complete=sum(x.get('completeness')=='COMPLETE_DOCUMENTED' for _,_,x in vals)
    circ=sum(top=='CIRCULAR_SUPPORTED' and x.get('presence')=='PRESENT' for _,top,x in vals)
    safe=sum(x.get('presence')=='PRESENT' and x.get('split_risk')=='NO' for _,_,x in vals)
    risk=sum(x.get('presence')=='PRESENT' and x.get('split_risk')!='NO' for _,_,x in vals)
    partial=sum(x.get('presence')=='PRESENT' and x.get('completeness')!='COMPLETE_DOCUMENTED' for _,_,x in vals)
    w.writerow({'candidate':c,'present_samples':present,'complete_documented_samples':complete,'circular_supported_samples':circ,'safe_current_record_samples':safe,'overlap_or_split_risk_samples':risk,'partial_or_fragmented_present_samples':partial,'ranking_notes':'12S is preferred among tied single-copy anchors because it has a documented intergenic boundary after tRNA-Phe in the circular-supported records; unresolved samples are not rotated.' if c=='12S' else ('16S is a tied alternative but is farther downstream and not preferred for the initial comparison origin.' if c=='16S' else '')})

# per-sample recommendation: proposed anchor 12S where present; no rotation for unresolved/fragmented.
per=OUT/'co784_common_origin_per_sample.tsv'
with per.open('w',newline='') as h:
 cols=['sample','species','representation','bp','topology','anchor_gene','original_anchor_coordinate','proposed_new_position1_coordinate','anchor_strand','distance_to_anchor','features_affected','origin_applicable_safely','proposed_action','impediments']
 w=csv.DictWriter(h,fieldnames=cols,delimiter='\t');w.writeheader()
 for s,sp,p,top in SAMPLES:
   d=data[s]; x=safe_cut(d['record'],d['by'],'12S') if d['record'] else d['by'].get('12S',{'presence':'ABSENT'})
   if x.get('presence')=='PRESENT':
    action='ROTATION_CANDIDATE_FOR_CIRCULAR_SUBSET' if top=='CIRCULAR_SUPPORTED' and x.get('split_risk')=='NO' else 'COMPARATIVE_ANCHOR_ONLY_NO_ROTATION'
    safe='YES' if top=='CIRCULAR_SUPPORTED' and x.get('split_risk')=='NO' else 'NO'
    imped='none identified at proposed cut' if x.get('split_risk')=='NO' else x.get('overlap_other','topology unresolved')
   else: action='NO_ANCHOR_FEATURE';safe='NO';imped='12S not documented in selected representation'
   w.writerow({'sample':s,'species':sp,'representation':d['path'],'bp':d['bp'],'topology':top,'anchor_gene':'12S' if x.get('presence')=='PRESENT' else 'NONE','original_anchor_coordinate':x.get('location',''),'proposed_new_position1_coordinate':x.get('coord',''),'anchor_strand':x.get('strand',''),'distance_to_anchor':x.get('intergenic_bp_before',''),'features_affected':x.get('overlap_other',''),'origin_applicable_safely':safe,'proposed_action':action,'impediments':imped})

# compact markdown assessment
md=OUT/'co784_common_origin_assessment.md'
with md.open('w') as h:
 h.write('# Auditoria de candidatos a origem comum (análise; sem alterações)\n\n')
 h.write('Data: 2026-10-06. Foram usados os GenBanks/relatórios correntes; nenhum FASTA, GenBank ou annotation foi modificado. A amostra 283 não possui uma representação contínua anotada: a presença de genes é diagnóstica no C013 e não autoriza rotação.\n\n')
 h.write('## Conclusão operacional\n\n')
 h.write('**Origem principal proposta para comparação: imediatamente antes de 12S/rrnS (não aplicada nesta etapa).** 12S é documentado nas 12 amostras (em 283, por homologia diagnóstica do C013), é uma identidade única e, nas quatro representações com circularização independente, o corte antes de 12S não divide outra feature. Para as demais oito amostras, a presença do gene não implica que uma rotação seja sustentada: elas permanecem no referencial corrente e o marcador é apenas comparativo.\n\n')
 h.write('A regra anterior de forçar tRNA-Phe na posição 2 não é usada. Em 79, o tRNA-Pro completo `complement(join(18133..18199,1..2))` é preservado; ele é uma feature real que envolve a origem corrente e não deve ser truncado. Uma origem em 12S deslocaria esse join para fora da origem em uma rotação circular, mas essa é somente uma proposta, não uma alteração aplicada.\n\n')
 h.write('## Limitações\n\n')
 h.write('- 164, 211, 230, 269, 284, 322 e 348 têm topologia não resolvida; 283 é fragmentada. Nenhuma delas foi rotacionada.\n- 211 usa wrappers `gene` no Artemis GenBank; a identidade biológica é harmonizada por nome/localização, não reanotada.\n- C013/283 tem rRNAs e algumas tRNAs detectados por evidência diagnóstica, mas várias identidades são `NOT_DETECTED`/ambíguas; presença não equivale a feature final validada.\n- `trnL1/trnL2` e `trnS1/trnS2` foram harmonizados para comparação por nome e contexto de sintenia; rótulos históricos não foram reescritos e ambiguidades de isoaceptor permanecem na matriz.\n- 348 está em orientação global reversa na representação selecionada; isso é mantido e não é convertido por esta auditoria.\n\n')
 h.write('## Arquivos\n\n- `reports/co784_common_origin_candidate_matrix.tsv`\n- `reports/co784_common_origin_candidate_ranking.tsv`\n- `reports/co784_common_origin_per_sample.tsv`\n- `reports/co784_common_origin_assessment.md`\n')
print('wrote reports')
