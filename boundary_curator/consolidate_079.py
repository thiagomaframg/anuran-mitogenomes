"""Consolidate frozen 079 evidence and four directed 5-prime searches; never apply."""
import argparse
import copy
import csv
import json
import shutil
import re
from pathlib import Path
from Bio import SeqIO
from . import cli as c, discovery as d, evidence as e

BASE=Path('boundary_curator/runs/079_v2')
MANUAL=Path('boundary_curator/reviews/079_manual_options_20261106_final')
GENES=['ATP6','COX1','ND1','ND3']

def read_table(path):
    with Path(path).open() as h:return list(csv.DictReader(h,delimiter='\t'))

def validate_review(out,decisions):
    """Validate immutable choices and indivisible RNA models; produces no annotation."""
    manifest=c.read_json(out/'consolidated_manifest.json')
    for path,sha in manifest['protected_sources'].items():
        if c.filehash(path)!=sha:raise ValueError('Arquivo de origem alterado: '+path)
    if c.filehash(out/'review.tsv')!=manifest['review_sha256']:raise ValueError('Tabela canônica alterada')
    canonical={r['unit_id']:r for r in read_table(out/'review.tsv')}
    rows=read_table(decisions)
    if len(rows)!=len(canonical) or len({r['unit_id'] for r in rows})!=len(rows):raise ValueError('Unidades ausentes/duplicadas')
    edits={};models={};groups={}
    for r in rows:
        if r['unit_id'] not in canonical:raise ValueError('Unidade desconhecida')
        expected=canonical[r['unit_id']]
        for k,v in expected.items():
            if k not in ('decision','comment') and r.get(k)!=v:raise ValueError('Definição da unidade alterada: '+k)
        if r['decision'] not in ('pending','accept','reject'):raise ValueError('Decisão inválida')
        if r['decision']!='accept':continue
        if r['selectable']!='yes':raise ValueError('Modelo sem estrutura avaliada ou evidência insuficiente não selecionável')
        group=r['exclusive_group']
        if group and group in groups:raise ValueError('Alternativas mutuamente exclusivas: '+group)
        if group:groups[group]=r['unit_id']
        for op in json.loads(r['operations']):
            if op['type']=='tRNA_model':
                allowed=manifest['rna_models'][op['gene']]
                if op['location'] not in allowed:raise ValueError('Modelo tRNA híbrido não avaliado')
                if op['gene'] in models and models[op['gene']]!=op['location']:raise ValueError('Modelos completos de tRNA incompatíveis')
                models[op['gene']]=op['location']
            else:
                key=(op['gene'],op['end'])
                if key in edits and edits[key]!=op['coordinate']:raise ValueError('Limites aprovados conflitantes')
                edits[key]=op['coordinate']
    return sum(r['decision']=='accept' for r in rows)

def build(out):
    baseline=c.read_json(BASE/'manifest.json');record=SeqIO.read(baseline['sources']['genbank'],'genbank')
    out.mkdir(parents=True,exist_ok=True)
    if not (out/'protected_before.json').exists():
        protected=[Path(baseline['sources'][k]) for k in ('fasta','genbank')]
        protected += [directory/name for directory in (BASE,BASE.parent/'079') for name in ('approvals.tsv','cases.json','manifest.json')]
        protected += [MANUAL/name for name in ('options_by_endpoint.tsv','decision_sets.tsv')]
        c.write_json(out/'protected_before.json',{str(p.resolve()):c.filehash(p) for p in protected})
    old=c.read_json(BASE/'cases.json');features={x['feature_id']:record.features[int(x['feature_id'][1:4])] for x in old}
    windows={}
    for fid,f in features.items():
        seq,pos=c.window(record,f,150);windows[fid]={'sequence':seq,'positions':pos,'type':f.type,'code':c.metrics(record,f).get('code')}
    for path,sha in c.read_json(out/'protected_before.json').items():
        if c.filehash(path)!=sha:raise ValueError('Origem alterada: '+path)
    queries=d.start_gap_windows(windows,features,GENES)
    if not (out/'discovery.json').exists():
        core=c.database_info(baseline['config']['core_nt']['prefix'],'nucl')
        d.discover_full(out,queries,core,{'blastn':c.tool_info('blastn')},8)
    search=c.read_json(out/'discovery.json')
    if search['status']!='complete':raise ValueError('Busca dirigida ainda incompleta; não usar HSPs parciais')
    c.write_json(out/'cache_origin.json',{'source':str((BASE/'cache').resolve())})
    accs=d.plan_annotations(out,queries,search['taxonomy']['taxid_list'],48)
    retrieved=d.annotation_stage(out,accs,fetch=True)
    prov=c.read_json(BASE/'cache/reference_evidence_v2/references.json')
    paths=list(dict.fromkeys([x['source'] for x in prov]+retrieved['paths']))
    subset={fid:f for fid,f in features.items() if c.name(f) in GENES}
    reference_status=e.reference_stage(out,record,subset,{fid:windows[fid] for fid in subset},list(map(Path,paths)),'Sphaenorhynchus palustris')
    stage=Path(reference_status['directory'])
    rows=c.read_json(stage/'rows.json')
    fresh=e.evaluate_cases(record,subset,{fid:windows[fid] for fid in subset},rows,[],[],'Sphaenorhynchus palustris')
    fresh={x['gene']:x for x in fresh};cases=copy.deepcopy(old)
    for case in cases:
        if case['gene'] in fresh:
            n=fresh[case['gene']]
            for key in ('evidence_5','start_alternatives'):case[key]=n[key]
            case['new_5prime_selected_references']=n['selected_references']
    c.write_json(out/'cases_consolidated.json',cases)
    c.write_json(out/'reference_retrieval_status.json',retrieved)
    c.write_json(out/'new_5prime_cases.json',list(fresh.values()))
    print('Directed reference annotations:',retrieved['retrieved'],'/',retrieved['requested'],flush=True)
    export(out,baseline,record,cases,fresh,stage,search,retrieved)

def export(out,baseline,record,cases,fresh,stage,search,retrieved):
    by_gene={x['gene']:x for x in cases};manual=read_table(MANUAL/'options_by_endpoint.tsv')
    protected=c.read_json(out/'protected_before.json')
    for path,sha in protected.items():
        if c.filehash(path)!=sha:raise ValueError('Arquivo preservado mudou: '+path)
    analysis_id=c.digest({'baseline':baseline['analysis_id'],'search':c.filehash(out/'discovery.json'),
        'cases':c.filehash(out/'cases_consolidated.json'),'sources':protected,'generator':c.filehash(__file__)})
    align=out/'alignments';align.mkdir(exist_ok=True)
    units=[]
    raw_alignments={}
    for path in (BASE/'cache/reference_evidence_v2/alignments.txt',stage/'alignments.txt'):
        raw_alignments[str(path)]=re.split(r'(?=^F[0-9]{3}-[a-z0-9]+ )',path.read_text(),flags=re.MULTILINE)
    def endpoint(gene,end,coordinate):return {'type':'endpoint','gene':gene,'end':end,'coordinate':int(coordinate)}
    def rna(gene,loc):return {'type':'tRNA_model','gene':gene,'location':loc}
    def add(uid,genes,scope,current,candidate,grade,why,ops,group='',selectable=True):
        links=[]
        for gene in genes:
            case=by_gene[gene];refs=fresh.get(gene,case)['selected_references'] if scope=='5prime' and gene in fresh else case['selected_references']
            dest=align/(gene.replace('/','_')+'_'+scope+'.txt')
            if not dest.exists():
                text=[f'{gene}: coordenadas 1-based inclusivas; fita {case["strand"]}',
                      'Alinhamento local não define sozinho uma extremidade. Projeções referem-se à anotação GenBank examinada.',
                      'Origem: '+str(stage if scope=='5prime' and gene in fresh else BASE/'cache/reference_evidence_v2')]
                feature=record.features[int(case['feature_id'][1:4])]
                seq,pos=c.window(record,feature,75)
                for label,part,pp in [('5prime',seq[:150],pos[:150]),('3prime',seq[-150:],pos[-150:])]:
                    text += ['Contexto genômico orientado '+label+' '+c.location_text(c.from_positions(pp,feature.location.strand,len(record)))+':',part]
                if gene=='ATP6':
                    contrary=next((r for r in by_gene[gene]['selected_references'] if r['accession']=='OR398489.1'),None)
                    if contrary and not any(r['accession']=='OR398489.1' for r in refs):refs=refs+[contrary]
                for end in ('5','3'):
                    text += ['Evidência '+end+"′: "+json.dumps(case['evidence_'+end],ensure_ascii=False)]
                for ref in refs:
                    text += ['',ref['accession']+' '+ref['organism']+' '+json.dumps(ref['taxonomic'],ensure_ascii=False),
                             'Localização anotada: '+str(ref['reference_location'])+'; origem editorial '+ref['source_group'],
                             'Coberturas consulta/referência: '+str(ref['query_coverage'])+'/'+str(ref['reference_coverage']),
                             'Projeções '+str(ref['end_deltas'])+'; qualidade '+json.dumps(ref['quality'],ensure_ascii=False)]
                    for end in ('5','3'):
                        text += [end+"′ proteína consulta: "+str(ref.get('protein_query_'+end,'')),
                                 end+"′ proteína referência: "+str(ref.get('protein_reference_'+end,''))]
                text += ['','ALTERNATIVAS DE INÍCIO (códons/tradução/escores por origem):',json.dumps(fresh.get(gene,case)['start_alternatives'],ensure_ascii=False,indent=2),
                         'ALTERNATIVAS DE TÉRMINO:',json.dumps(case['terminal_alternatives'],ensure_ascii=False,indent=2)]
                origin=stage/'alignments.txt' if scope=='5prime' and gene in fresh else BASE/'cache/reference_evidence_v2/alignments.txt'
                selected_acc={r['accession'] for r in refs}
                text += ['','ALINHAMENTOS NUCLEOTÍDICOS LOCAL E SEMIGLOBAL:']
                text += [block for block in raw_alignments[str(origin)] if block.startswith(case['feature_id']+' ') and block.split(' / ',1)[-1].split()[0] in selected_acc]
                if gene=='ATP6' and scope=='5prime':text += [block for block in raw_alignments[str(BASE/'cache/reference_evidence_v2/alignments.txt')] if block.startswith(case['feature_id']+' ') and ' / OR398489.1 ' in block.splitlines()[0]]
                dest.write_text('\n'.join(text)+'\n')
            links.append(str(dest.relative_to(out)))
        units.append({'analysis_id':analysis_id,'unit_id':'079.'+uid,'genes':';'.join(genes),'scope':scope,'strands':';'.join(g+':'+by_gene[g]['strand'] for g in genes),
            'current':current,'candidate':candidate,'assessment':grade,'reason':why,'alignments':';'.join(links),
            'operations':json.dumps(ops,ensure_ascii=False,sort_keys=True),'exclusive_group':group,
            'selectable':'yes' if selectable else 'no','decision':'pending','comment':''})
    # Fixed per-end evidence reused verbatim; RNA models are whole decisions.
    skip={'ATP6','COX1','COX3','ND3','tRNA-Gly','tRNA-Arg'}
    for row in manual:
        gene=row['gene']
        if gene in skip:continue
        end=row['endpoint'][0];coord=int(row['candidate_coordinate'])
        grade='recomendar_alterar_provisoriamente' if gene not in ('ND2',) else 'alternativa_plausivel_sem_recomendacao'
        ops=[endpoint(gene,end,coord)];genes=[gene]
        if gene=='rrnL' and end=='3':ops.append(rna('tRNA-Leu2','2602..2674'));genes.append('tRNA-Leu2')
        add(gene+'.'+end+'.'+str(coord),genes,row['endpoint'],row['current_location'],row['candidate_location'],grade,
            row['support']+' '+row['counterevidence_or_limit']+' '+row['translation_effect']+' '+row['neighbor_effect'],ops,'ND2.3' if gene=='ND2' else 'rrnL.Leu2' if gene=='rrnL' and end=='3' else '')
    add('G1.T_Gly', ['COX3','tRNA-Gly'],'joint','8552..9334;9336..9404','8552..9335;9336..9404','recomendar_alterar_provisoriamente',
        'Adicionar T9335 após 261 aa conservados; Gly completo 69 nt apoiado por tRNAscan-SE e homologia. Proteína inalterada; hipótese de poliadenilação, sem RNA observado. Não se baseia só na adjacência.',
        [endpoint('COX3','3',9335),rna('tRNA-Gly','9336..9404')],'COX3.Gly')
    add('G1.TA_Gly',['COX3','tRNA-Gly'],'joint','8552..9334;9336..9404','8552..9336;9336..9404','alternativa_plausivel_sem_recomendacao',
        'TA9335..9336 preserva proteína; compartilha 9336 com Gly. Proteína não distingue T/TA; falta processamento de RNA.',[endpoint('COX3','3',9336),rna('tRNA-Gly','9336..9404')],'COX3.Gly')
    add('G1.ARWEN',['COX3','tRNA-Gly'],'joint','8552..9334;9336..9404','8552..9334;9335..9405','alternativa_plausivel_sem_recomendacao',
        'Modelo ARWEN inteiro de Gly, 71 nt; conflita com tRNAscan/homologia, mantém COX3 sem stop e compartilha 9405 com ND3. Não combinar suas bordas com tRNAscan.',[endpoint('COX3','3',9334),rna('tRNA-Gly','9335..9405')],'COX3.Gly')
    add('G2.T_Arg',['ND3','tRNA-Arg'],'joint','9405..9743;9745..9813','9405..9744;9745..9813','recomendar_alterar_provisoriamente',
        'T9744 após WAE, 113 aa preservados; término incompleto homólogo em origens distintas. Arg inteiro 9745..9813 apoiado pelos dois preditores. Início de ND3 permanece independente.',[endpoint('ND3','3',9744),rna('tRNA-Arg','9745..9813')],'ND3.Arg')
    add('G2.Arg9741',['ND3','tRNA-Arg'],'joint','9405..9743;9745..9813','9405..9744;9741..9813','evidencia_insuficiente',
        'Projeção por homologia 9741 não tem estrutura completa avaliada. Sobreposição 4 nt com ND3+T; preditores apoiam 9745. Não selecionável antes de avaliar estrutura.',[], 'ND3.Arg',False)
    add('R2.Leu2_ARWEN',['rrnL','tRNA-Leu2'],'joint','1050..2551;2602..2674','1050..2601;2601..2675','alternativa_plausivel_sem_recomendacao',
        'Modelo ARWEN completo de Leu2, 75 nt; compartilha 2601 com rrnL e 16 nt com ND1. tRNAscan e homologia apoiam Leu2 2602..2674; não preferido. Início de rrnL independente.',[endpoint('rrnL','3',2601),rna('tRNA-Leu2','2601..2675')],'rrnL.Leu2')
    add('ND2.3.current',['ND2'],'3prime','3857..4891','3857..4891','alternativa_plausivel_sem_recomendacao',
        'Manter TAG completo é biologicamente válido e concorda com Hyla/Dryophytes. T4889, TA4890 e TAG4891 traduzem 344 aa idênticos; sem RNA não há preferência firme. Sobreposição de 2 nt com Trp, isoladamente, não invalida TAG.',[endpoint('ND2','3',4891)],'ND2.3')
    for gene in GENES:
        n=fresh[gene];ev=n['evidence_5'];loc=n['current_location'];start=int(loc.split('..')[0])
        candidates=[a for a in n['start_alternatives'] if a.get('source_scores') and a['independent_source_count']>=2]
        known={'ATP6':7869,'COX1':5265}.get(gene)
        choices={start}
        if known:choices.add(known)
        if ev['status']=='support_change':choices.add(int(ev['candidate_location'].split('..')[0]))
        for coord in sorted(choices):
            a=next((a for a in candidates if int(a['location'].split('..')[0])==coord),None)
            supported=ev['status'] in ('support_keep','support_change') and ev.get('delta')==coord-start
            grade=('recomendar_manter' if coord==start else 'recomendar_alterar_provisoriamente') if supported else ('alternativa_plausivel_sem_recomendacao' if a else 'evidencia_insuficiente')
            why=ev['reason']+'; busca dirigida nos 75 volumes. '+('Manter provisoriamente não equivale a suporte positivo.' if not supported and coord==start else '')
            if a:why+=' Códon '+a['start_codon']+'; '+str(a['metrics']['length_aa'])+' aa; escores por origem '+json.dumps(a['source_scores'])
            if gene=='ATP6':why+=' Contraevidência preservada: Hyla chinensis OR398489.1 apresenta início longo ATC, compatível com 7860; foi excluída do novo conjunto primário pelo teto/diversidade, não invalidada. As novas Dryophytes concordam com o modelo curto junto com Trachycephalus e Osteocephalus; não são votos taxonomicamente independentes. ATC7860 e ATG7869 são ambos permitidos; 230→227 aa, ATP8 sobreposto 19→10 nt é consequência, não justificativa. Recomendação moderada, para inspeção manual.'
            if gene=='COX1':why+=' GTG5265 acrescenta uma metionina inicial (514 aa), ATA5268 mantém 513 aa; Tyr termina em 5263: intervalo 1 ou 4 nt. Osteocephalus favorece 5265; Dryophytes e Hyla favorecem 5268; barcodes de Sphaenorhynchus não cobrem 5′.'
            if gene in ('ND1','ND3'):why+=' Não impede decidir a extensão 3′ em outra unidade; o início atual será preservado.'
            candidate=str(coord)+'..'+loc.split('..')[1]
            add(gene+'.5.'+str(coord),[gene],'5prime',loc,candidate,grade,why,[endpoint(gene,'5',coord)],gene+'.5',bool(a) or supported)
    # Remaining genes keep their automatic per-end assessment without inventing corrections.
    covered={g for row in units for g in row['genes'].split(';')}
    for case in cases:
        if case['gene'] in covered:continue
        support=case['category']=='supported_current'
        add(case['gene']+'.current',[case['gene']],'both',case['current_location'],case['current_location'],
            'recomendar_manter' if support else 'evidencia_insuficiente',
            '5′: '+case['evidence_5']['status']+' — '+case['evidence_5']['reason']+'; 3′: '+case['evidence_3']['status']+' — '+case['evidence_3']['reason'],[],selectable=support)
    assert {g for row in units for g in row['genes'].split(';')}==set(by_gene)
    c.table(out/'review.tsv',units);c.table(out/'decisions.tsv',units)
    rna_models={g:sorted(set([case['current_location']]+[h['location'] for h in case['structure_hits'] if h.get('identity_compatible')])) for g,case in by_gene.items() if case['type']=='tRNA'}
    manifest={'analysis_id':analysis_id,'baseline_analysis_id':baseline['analysis_id'],'protected_sources':protected,
        'rna_models':rna_models,'decision_format':'independent endpoint edits; indivisible whole tRNA models; pending/accept/reject',
        'search':search,'retrieval':retrieved,'protein':{'status':'pending','database_accessed':False},
        'reused_scope':'all 3-prime, structural and other-gene evidence from 079_v2; only four 5-prime cases recomputed',
        'reference_evidence_directory':str(stage),'corrections_applied':False,
        'implementation':{str(Path(p).resolve()):c.filehash(p) for p in (__file__,c.__file__,d.__file__,e.__file__)},
        'core_nt':baseline['config']['core_nt'],'tools':baseline['config']['tools'],
        'search_checkpoint':str(out/'cache/discovery_full_taxonomic/done.json'),'review_sha256':c.filehash(out/'review.tsv')}
    c.write_json(out/'consolidated_manifest.json',manifest)
    text=['# 079 — revisão consolidada','',f'Análise `{analysis_id}`. Coordenadas 1-based inclusivas; fitas explícitas. Código genético mitocondrial 2 nas CDS. Todas as decisões estão pending; nenhuma correção aplicada.',
      'Recomendações são comparativas e provisórias. Alternativa plausível não é recomendação. Evidência insuficiente não é suporte para manter. Cada edição modifica apenas a extremidade indicada; modelos completos de tRNA são indivisíveis.',
      '',f'Busca dirigida: todos os {search["available_volume_count"]} volumes do alias core_nt; {search["taxonomy"]["descendants_including_root"]} taxids incluindo descendentes de Amphibia 8292, expandidos por SQLite somente leitura e passados a -taxidlist. BLASTn palavra 11, e-value 1e-8, 200 sujeitos/consulta, 3 HSPs/sujeito, oito threads, um processo, sem timeout. Não é busca exaustiva: teto de hits, sensibilidade e versão da base limitam descoberta. Apenas ATP6/COX1/ND1/ND3 5′ foram pesquisados novamente.',
      f'Anotações recuperadas/verificadas: {retrieved["retrieved"]}/{retrieved["requested"]}. Seleção por gene: cobertura e qualidade por extremidade, taxonomia e origens editoriais; duplicatas da mesma origem não são votos independentes. Parciais permanecem evidência local e não sustentam bordas ausentes. Ver annotation_plan.json, reference_retrieval.tsv e cache/reference_evidence_v2/coverage.tsv.',
      'Na recuperação: identidade ≥65%, HSP ≥min(50 nt, um terço da consulta), registro ≤100 kb; prioridade a sequências ≥8 kb, depois bitscore/identidade; até seis taxids distintos e um parcial próximo por gene, seleção intercalada até 48 acessos. Após ler as anotações: seleção por proximidade taxonômica, qualidade e cobertura, até seis primárias, duas auxiliares por extremidade e duas locais; teto por gênero/origem, deduplicação por sequência e taxon. Esse orçamento pode deixar referências úteis de fora, por isso a contraevidência anterior de Hyla foi retida explicitamente. Não foi identificada referência congenérica com início completo que resolvesse ND1/ND3 entre as selecionadas; isso não prova sua inexistência na base.',
      '', '| Unidade / genes | Extremo / fita | Atual → opção | Avaliação | Justificativa e alinhamentos |','|---|---|---|---|---|']
    for r in units:
        links=' '.join('['+Path(p).stem+']('+p+')' for p in r['alignments'].split(';'))
        grade={'recomendar_manter':'Manter: suporte positivo','recomendar_alterar_provisoriamente':'Alterar: recomendação moderada','alternativa_plausivel_sem_recomendacao':'Alternativa plausível, sem preferência firme','evidencia_insuficiente':'Evidência insuficiente'}[r['assessment']]
        text.append('| `'+r['unit_id']+'` '+r['genes'].replace(';',' + ')+' | '+r['scope']+' / '+r['strands']+' | '+r['current']+' → '+r['candidate']+' | '+grade+' | '+r['reason'].replace('|','/')+' '+links+' |')
    text += ['', 'A clustered_nr não foi acessada. A etapa proteica BLAST permanece pendente; as comparações de proteína apresentadas são traduções das referências nucleotídicas anotadas, não uma busca nessa base. A etapa poderá ser acrescentada sem repetir a busca core_nt concluída.',
       'Inspeção manual ainda necessária: conflitos N-terminais persistentes; processamento de T/TA (COX3, ND3, ND1, ND2); atribuição de bases e modelos inteiros Gly/Arg/Leu2; rrnL comparativo sem RNA maduro; ND4 com sobreposição homóloga de 7 nt; COX2 com R7160 sinônimo em CCR, sem corrigir a sequência.',
       'O novo decisions.tsv é vinculado a esta consolidação e não é entrada do apply antigo. Validar com python3 -m boundary_curator validate-approvals --analysis '+str(out)+' --approvals '+str(out/'decisions.tsv')+'. Não oferece aplicação nesta rodada. Colunas estruturais são imutáveis: edite apenas decision/comment; alternativas de tRNA sem modelo avaliado não podem ser aceitas.']
    (out/'report.md').write_text('\n'.join(text)+'\n')
    assert validate_review(out,out/'decisions.tsv')==0
    c.write_json(out/'preservation.json',{'protected_files':protected,'changed_files':[], 'all_decisions_pending':True,'corrections_applied':False,'clustered_nr_accessed':False})
    print(out/'report.md',flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=['build','validate']);p.add_argument('--out',default='boundary_curator/runs/079_consolidated');p.add_argument('--decisions')
    a=p.parse_args();out=Path(a.out).resolve()
    if a.command=='build':
        if (out/'decisions.tsv').exists():raise ValueError('Decisões existentes: use outro diretório para não sobrescrever')
        build(out)
    else:print('Válido; unidades aceitas:',validate_review(out,Path(a.decisions)))
if __name__=='__main__':main()
