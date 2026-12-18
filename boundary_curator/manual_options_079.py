"""079-specific practical review exporter. Reads frozen caches; no searches or application."""
import argparse
import copy
import csv
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from . import cli as c


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--analysis',default='boundary_curator/runs/079_v2')
    parser.add_argument('--out',default='boundary_curator/reviews/079_manual_options_20261106')
    args=parser.parse_args();run=Path(args.analysis).resolve();out=Path(args.out).resolve()
    if out.is_relative_to(run):raise ValueError('Saída deve ficar fora da análise preservada')
    if out.exists():raise ValueError('Use outro diretório; não sobrescrever opções já revisadas')
    manifest=c.read_json(run/'manifest.json');record=SeqIO.read(manifest['sources']['genbank'],'genbank')
    for key in ('fasta','genbank'):
        assert c.filehash(manifest['sources'][key])==manifest['sources'][key+'_sha256'], 'Entrada diverge da análise em cache'
    cases={x['gene']:x for x in c.read_json(run/'cases.json')}
    features={c.name(f):f for f in record.features if f.type in ('CDS','rRNA','tRNA')}
    protected=[Path(manifest['sources'][k]) for k in ('fasta','genbank')]
    for directory in (run,run.parent/'079'):
        protected.extend(directory/f for f in ('approvals.tsv','manifest.json','cases.json','report.md') if (directory/f).exists())
    before={str(p):c.filehash(p) for p in protected}
    out.mkdir(parents=True)
    options=[]
    def option(gene,end,coordinate,assessment,favor,against,reason,group,accessions):
        feature=features[gene];assert feature.location.strand==1
        lo,hi=int(feature.location.start)+1,int(feature.location.end)
        a,b=(coordinate,hi) if end=='5' else (lo,coordinate)
        loc=c.parse_location(f'{a}..{b}',len(record),True,1)
        old=c.metrics(record,feature);new=c.metrics(record,feature,loc)
        # Each row changes one endpoint only. No whole-gene completeness gate.
        assert (int(loc.end)==int(feature.location.end)) if end=='5' else (int(loc.start)==int(feature.location.start))
        neighbors=[]
        for name,neighbor in features.items():
            if neighbor is feature:continue
            old_overlap=c.intersection(feature.location,neighbor.location);new_overlap=c.intersection(loc,neighbor.location)
            if old_overlap or new_overlap:neighbors.append(f'{name}: {old_overlap}→{new_overlap} nt')
        target={'ATP6':'ATP8','ND1':'tRNA-Ile','COX3':'tRNA-Gly','ND3':'tRNA-Arg','tRNA-Arg':'ND3',
                'ND4':'ND4L','COX2':'tRNA-Lys','COX1':'tRNA-Tyr','ND2':'tRNA-Trp'}.get(gene)
        if gene=='rrnL':target='tRNA-Val' if end=='5' else 'tRNA-Leu2'
        if gene=='tRNA-Gly':target='COX3' if end=='5' else 'ND3'
        nf=features[target]
        old_gap=(lo-int(nf.location.end)-1) if end=='5' else (int(nf.location.start)-hi)
        new_gap=(a-int(nf.location.end)-1) if end=='5' else (int(nf.location.start)-b)
        neighbors.append(f'{target}: intervalo {old_gap}→{new_gap} nt (negativo=sobreposição), com o vizinho atual')
        if feature.type=='CDS':
            translation=f'{old["length_aa"]}→{new["length_aa"]} aa; tradução '+('igual' if old['translation']==new['translation'] else 'alterada')+f'; término {old["stop_status"]}→{new["stop_status"]}'
            assert new['internal_stops']==0
        else:translation=f'Não traduzido; {old["length_nt"]}→{new["length_nt"]} nt'
        row={'option_id':f'079.{gene}.{end}p.{coordinate}','gene':gene,'endpoint':end+'prime','strand':'+',
             'current_coordinate':lo if end=='5' else hi,'candidate_coordinate':coordinate,
             'current_location':c.location_text(feature.location),'candidate_location':c.location_text(loc),
             'other_endpoint_preserved':hi if end=='5' else lo,'assessment':assessment,
             'support':favor,'counterevidence_or_limit':against,'translation_effect':translation,
             'neighbor_effect':'; '.join(neighbors) or 'nenhuma sobreposição criada',
             'target_neighbor':target,'target_interval_before_nt':old_gap,'target_interval_after_nt':new_gap,
             'exact_pending_reason':reason,'decision_set':group,'reference_accessions':accessions,'decision':'pending'}
        options.append(row);return row['option_id']

    option('ATP6','5',7869,'candidato_plausivel_com_conflito',
      'ATG em 7869 e motivo N-terminal favorecidos por OP572192.1, JX564881.1 e KY419887.1; três origens conhecidas.',
      'ATC em 7860 também é permitido. Hyla OR398489.1 tem N-terminal longo e favorece o atual no modelo N-terminal; ausência de ATP6 congenérica completa.',
      'Conflito comparativo entre inícios válidos; não é falta geral de hits. Reduzir sobreposição com ATP8 não decide.',
      'A','OP572192.1;JX564881.1;KY419887.1;OR398489.1')
    option('ND1','3',3635,'sugestao_provisoria_por_extremidade',
      'T em 3635; preserva 325 aa. Sphaenorhynchus botocudo MK266701.1 cobre 3′ e apoia +1; OP572180.1/MW002715.1 concordam. Ile começa em 3636.',
      'Sem observação de RNA. Hyla apresenta projeção divergente; início de ND1 permanece incerto, mas não é pré-requisito para esta edição 3′. Alternativa 3632 removeria Ser; 3641 invade Ile.',
      'v2 bloqueou proposta inteira porque 5′ ficou inconclusivo. Aqui a sugestão altera só 3′, preservando 2660.',
      'N1','MK266701.1;OP572180.1;MW002715.1;OR398489.1')
    option('COX3','3',9335,'sugestao_condicional_a_conjunto',
      'T em 9335 após TCT 9332..9334; 261 aa preservados. Quatro origens no modelo C-terminal apoiam término incompleto; fica adjacente a Gly atual 9336.',
      'ARWEN começa Gly em 9335, disputando esse T. T e TA não se distinguem pela proteína. O processamento de RNA não foi medido.',
      'Pendência real de atribuição da base 9335 entre CDS e tRNA; decidir junto com Gly, não com o início de COX3.',
      'G1','OP572169.1;OP572176.1;JX564881.1;OR398489.1;KY419887.1')
    option('COX3','3',9336,'alternativa_secundaria_sem_preferencia',
      '9335..9336 é TA; preserva 261 aa e corresponde ao tipo de término anotado em Hyla/Dryophytes.',
      'Compartilha 9336 com Gly atual e duas bases com o início Gly de ARWEN; não há predição apoiando deslocar Gly para 9337.',
      'Empate proteico com T não resolve a base de corte. Contexto favorece testar 9335 antes desta alternativa.',
      'G1','OR398489.1;KY419887.1')
    option('tRNA-Gly','5',9335,'componente_ARWEN_nao_validado_isoladamente',
      'Borda 5′ da predição ARWEN 9335..9405; mesmo anticódon TCC.',
      'tRNAscan-SE 95,3 e quatro origens de homologia apoiam 9336..9404. O híbrido 9335..9404 não foi predito como estrutura completa.',
      'Não adotar expansão só por uma borda de preditor. ARWEN completo exige avaliar também 3′ e sua sobreposição com ND3.',
      'G1','OP572191.1;NC_063648.1;OR398489.1;MN339501.1')
    option('tRNA-Gly','3',9405,'componente_ARWEN_nao_validado_isoladamente',
      'Borda 3′ da predição ARWEN 9335..9405.',
      '9405 é a primeira base do ATG de ND3. tRNAscan e homologia favorecem 9404; o híbrido 9336..9405 não foi estruturalmente validado.',
      'Conflito de uma base com ND3; manter 9404 é a opção mais apoiada no cache.',
      'G1','OP572191.1;NC_063648.1;OR398489.1;MN339501.1')
    option('ND3','3',9744,'sugestao_provisoria_por_extremidade',
      'T em 9744 após WAE; 113 aa preservados. NC_063648.1, OR398489.1 e OP572181.1 anotam término incompleto. Arg atual começa em 9745.',
      'Sem medição de RNA; projeções de início são inconclusivas. Arg em 9741 criaria conflito, mas tem suporte mais fraco que os limites atuais.',
      'v2 exigiu início resolvido para formalizar a CDS inteira. A edição 9743→9744 preserva o início 9405; essa incerteza não a impede.',
      'G2','NC_063648.1;OR398489.1;OP572181.1')
    option('tRNA-Arg','5',9741,'alternativa_fraca_por_homologia',
      'OP572174.1/OP572173.1 projetam -4; representam uma origem editorial. PQ490414.1 também projeta -4, com origem desconhecida.',
      'tRNAscan e ARWEN mantêm 9745..9813; Hyla e outras referências apoiam 9745. Não há estrutura validando a expansão.',
      'Não expandir só para reproduzir referências. ND3 atual sobreporia 3 nt; ND3+T sobreporia 4 nt.',
      'G2','OP572174.1;OP572173.1;OR398489.1;JF703228.1;NC_016059.1')
    option('rrnL','5',1001,'sugestao_provisoria_por_extremidade',
      'Quatro origens projetam -49, incluindo Sphaenorhynchus botocudo MK266724.1. Val termina em 1000; a extensão ocupa o intervalo atual de 49 bases.',
      'Limites são comparativos, sem RNA maduro observado. PQ490414.1 sugere -47, mas sua origem editorial não foi estabelecida.',
      'O impedimento global veio de 3′/Leu2. Não deve bloquear a extensão independente de 5′, mantendo 2551.',
      'R1','MK266724.1;KY419887.1;OP572172.1;OR398489.1;PQ490414.1')
    option('rrnL','3',2601,'sugestao_condicional_a_conjunto',
      'Três origens conhecidas projetam +50; termina imediatamente antes de Leu2 atual 2602.',
      'Leu2 ARWEN começa em 2601, gerando sobreposição de uma base. PQ490414.1 projeta +51, não um limite consensual universal.',
      'Depende da atribuição de 2601 a rrnL versus Leu2; a escolha do início de rrnL é independente.',
      'R2','KY419887.1;OP572172.1;OP572181.1;OR398489.1;PQ490414.1')
    option('ND4','5',10112,'sugestao_provisoria_com_sobreposicao_sustentada',
      'ATG em 10112; +12 aa, alinhamento N-terminal favorecido em quatro origens. Referências selecionadas também têm ND4L/ND4 sobrepostos em 7 nt.',
      'ATT atual é permitido e não há validação experimental de iniciação. A extensão deve ser avaliada como região codificante homóloga, não só para igualar comprimento.',
      'v2 bloqueou aumento de sobreposição. Aqui 7 nt têm suporte nos próprios homólogos; manter ND4L, sem encurtá-lo automaticamente.',
      'D4','OP572174.1;KY419887.1;OR398489.1;OR778686.1')
    option('COX2','3',7641,'sugestao_provisoria_com_bloqueio_tecnico',
      'T incompleto em 7641; 231→229 aa, removendo SL adicionais. Três origens projetam -8 e não alinham esses dois resíduos finais; Lys começa em 7642.',
      'Parada AGA atual é válida; região terminal varia entre espécies. JX564881.1 projeta 7643, mas TCA não seria parada no 079.',
      'O filtro de v2 rejeitou todas as alternativas por R em 7160. O códon CCR dá Pro tanto com A como G; não muda a tradução. Validadores atuais ainda recusariam esse IUPAC.',
      'C2','OP572192.1;KY419887.1;OR398489.1;JX564881.1')
    option('COX1','5',5265,'candidato_plausivel_com_conflito',
      'GTG permitido em 5265; +1 aa. Osteocephalus e Microhyla favorecem o início anterior.',
      'ATA atual também é permitido; Dryophytes/Hyla favorecem 5268. Fragmentos congenéricos de COX1 não cobrem o início.',
      'Conflito entre dois inícios válidos, sem critério seguro para escolher. Sem sobreposição nova; Tyr termina em 5263.',
      'C1','OP572177.1;OP572179.1;MT559308.1;MW002715.1;OR398489.1')
    option('ND2','3',4889,'candidato_plausivel_sem_recomendacao_firme',
      'T em 4889 preserva 344 aa; fica antes de Trp 4890. Modelos OP/JX têm término incompleto e favorecem a categoria T/TA.',
      'TAG atual é uma parada completa; Hyla/Dryophytes também anotam paradas completas. A preferência de score inclui bônus de tipo de stop, não medição de processamento.',
      'T/TA empatam na proteína; escolha depende do corte junto a Trp, não só de reduzir sobreposição de 2→0 nt.',
      'N2','OP572192.1;JX564881.1;KY419887.1;OR398489.1')
    option('ND2','3',4890,'candidato_plausivel_sem_recomendacao_firme',
      'TA em 4889..4890 preserva os mesmos 344 aa e tem apoio do tipo de término em referências.',
      'Compartilha 4890 com o início de Trp, apoiado pelos dois preditores. Proteína não distingue T, TA e TAG.',
      'Alternativa ao T em 4889, sem preferência firme; RNA de processamento é mais discriminante que outra busca ampla.',
      'N2','OP572192.1;JX564881.1;KY419887.1;OR398489.1')
    c.table(out/'options_by_endpoint.tsv',options)

    # Check reference context directly from already cached GenBank records.
    provenance=c.read_json(Path(manifest['stages']['references']['directory'])/'references.json');loaded={};overlaps=[]
    for row in cases['ND4']['selected_references']:
        source=next(p['source'] for p in provenance if p['accession']==row['accession'])
        if source not in loaded:
            assert c.filehash(source)==next(p['sha256'] for p in provenance if p['source']==source)
            loaded[source]={r.id:r for r in SeqIO.parse(source,'genbank')}
        rr=loaded[source][row['accession']]
        a=next((f for f in rr.features if f.type=='CDS' and c.normalize(c.name(f))=='ND4L'),None)
        b=next((f for f in rr.features if f.type=='CDS' and c.normalize(c.name(f))=='ND4'),None)
        if a is not None and b is not None:overlaps.append({'accession':row['accession'],'organism':row['organism'],
            'ND4L':c.location_text(a.location),'ND4':c.location_text(b.location),'overlap_nt':c.intersection(a.location,b.location),
            'editorial_group':row['source_group'],'source':source})
    assert overlaps and all(x['overlap_nt']==7 for x in overlaps)
    c.table(out/'ND4L_ND4_reference_overlaps.tsv',overlaps)
    ambiguity=str(record.seq[7157:7160]);aaA=str(Seq(ambiguity.replace('R','A')).translate(table=2));aaG=str(Seq(ambiguity.replace('R','G')).translate(table=2))
    assert ambiguity=='CCR' and aaA==aaG=='P'
    c.write_json(out/'COX2_IUPAC_check.json',{'position':7160,'symbol':'R','codon_coordinates':'7158..7160',
        'codon':ambiguity,'translation_if_A':aaA,'translation_if_G':aaG,'sequence_change_performed':False})

    sets=[
      ('G1-A','preferência provisória',{'COX3.3':9335,'tRNA-Gly.5':9336,'tRNA-Gly.3':9404,'ND3.5':9405},
       'COX3 com T; Gly 69 nt; ambos adjacentes, sem alterar ND3.5. Apoio homólogo e tRNAscan. Não resolve RNA experimentalmente.'),
      ('G1-B','alternativa secundária',{'COX3.3':9336,'tRNA-Gly.5':9336,'tRNA-Gly.3':9404,'ND3.5':9405},
       'COX3 com TA compartilha 9336 com Gly; não há apoio para mover Gly a 9337. Não preferida.'),
      ('G1-C','modelo ARWEN a confrontar',{'COX3.3':9334,'tRNA-Gly.5':9335,'tRNA-Gly.3':9405,'ND3.5':9405},
       'Gly ARWEN completo 71 nt. COX3 fica sem stop representado e Gly compartilha 9405 com ND3. Não preferido.'),
      ('G1-D','combinação conflitante',{'COX3.3':9335,'tRNA-Gly.5':9335,'tRNA-Gly.3':9405,'ND3.5':9405},
       'Combinar COX3+T com Gly ARWEN compartilha 9335 e 9405. Não aceitar ambos mecanicamente.'),
      ('G2-A','preferência provisória',{'ND3.3':9744,'tRNA-Arg.5':9745,'tRNA-Arg.3':9813},
       'ND3 com T antes de Arg atual. O início de ND3 não é decidido por este conjunto e fica em 9405.'),
      ('G2-B','alternativa fraca conflitante',{'ND3.3':9744,'tRNA-Arg.5':9741,'tRNA-Arg.3':9813},
       'Sobreposição de 4 nt; a expansão de Arg vem de homologia, sem predição estrutural correspondente.'),
      ('R2-A','preferência provisória condicional',{'rrnL.3':2601,'tRNA-Leu2.5':2602,'tRNA-Leu2.3':2674},
       'rrnL adjacente a Leu2 atual. Independente de escolher rrnL.5=1001 ou manter 1050.'),
      ('R2-B','alternativa conflitante',{'rrnL.3':2601,'tRNA-Leu2.5':2601,'tRNA-Leu2.3':2675},
       'Com Leu2 ARWEN, compartilha 2601 e aumenta a sobreposição de Leu2 com ND1 para 16 bases.'),
      ('D4-A','sobreposição sustentada',{'ND4.5':10112,'ND4L.5':9816,'ND4L.3':10118},
       'Manter ND4L e estender ND4: 7 nt compartilhados, iguais aos contextos anotados das referências. Não encurtar ND4L para eliminar a sobreposição.'),
      ('C2-A','sugestão provisória',{'COX2.3':7641,'tRNA-Lys.5':7642,'tRNA-Lys.3':7713},
       'COX2 com T, 229 aa, adjacente a Lys atual. R7160 permanece no DNA e traduz Pro em ambas as possibilidades.'),
      ('N2-A','candidato contextual',{'ND2.3':4889,'tRNA-Trp.5':4890},'ND2 com T termina antes de Trp; mesma proteína. Não é prova do corte de RNA.'),
      ('N2-B','candidato contextual',{'ND2.3':4890,'tRNA-Trp.5':4890},'ND2 com TA compartilha uma base com Trp; mesma proteína.')]
    c.table(out/'decision_sets.tsv',[{'set_id':sid,'assessment':grade,'endpoint_constraints':__import__('json').dumps(values,ensure_ascii=False),
        'interpretation':why,'decision':'pending'} for sid,grade,values,why in sets])

    text=['# 079 — opções práticas por extremidade, somente com cache','',
      f'Origem: análise `{manifest["analysis_id"]}`. Coordenadas 1-based inclusivas, fita + para todos os casos listados; tabela 2. Nenhuma busca ou aplicação foi executada.',
      'A classificação global de um gene não é uma decisão sobre as duas extremidades. Aqui uma sugestão 3′ pode ser examinada mantendo 5′, mesmo que o início continue incerto. Esta é uma fila de revisão separada: não reclassifica silenciosamente as análises anteriores.',
      '**Sugestão provisória** = há suporte específico para a edição daquele limite, com confiança moderada. **Condicional** = exige decidir a atribuição de bases ao vizinho. **Candidato plausível** = alternativa concreta com conflito ou apoio insuficiente para preferência firme. Nenhuma dessas etiquetas é aprovação.', '',
      '## Tabela curta de revisão','', '| Gene / extremo | Atual → candidato; outro limite preservado | A favor | Contra / limitação | Tradução / vizinhos | Decisão e motivo da pendência |','|---|---|---|---|---|---|']
    by_key={(x['gene'],x['endpoint'],x['candidate_coordinate']):x for x in options}
    order=[('ATP6','5prime',7869),('ND1','3prime',3635),('COX3','3prime',9335),('ND3','3prime',9744),
           ('rrnL','5prime',1001),('rrnL','3prime',2601),('ND4','5prime',10112),('COX2','3prime',7641),
           ('COX1','5prime',5265),('ND2','3prime',4889)]
    for key in order:
        x=by_key[key]
        text.append(f'| {x["gene"]} / {x["endpoint"]} | {x["current_coordinate"]}→{x["candidate_coordinate"]}; `{x["candidate_location"]}` | {x["support"]} | {x["counterevidence_or_limit"]} | {x["translation_effect"]}; {x["neighbor_effect"]} | **{x["assessment"]}**. {x["exact_pending_reason"]} |')
    text += ['', '## Conjuntos para decisão','',
      'G1-A e G2-A são compatíveis: o primeiro conserva o início de ND3 em 9405, e o segundo altera somente seu término. As opções isoladas de Gly no TSV são decomposições das bordas de ARWEN; seus híbridos de 70 nt não têm predição estrutural validada. Para avaliar ARWEN como modelo, usar o conjunto completo de 71 nt.',
      'Cada linha de options_by_endpoint.tsv conserva o outro limite **original**. Se duas edições independentes do mesmo gene forem escolhidas, elas devem ser combinadas e validadas: rrnL.5=1001 mais rrnL.3=2601 resulta em 1001..2601, 1601 nt. Não exigir resolver ambos antes de revisar um deles.', '',
      '| Conjunto | Avaliação | Extremos considerados | Consequência |','|---|---|---|---|']
    for sid,grade,values,why in sets:text.append(f'| {sid} | {grade} | '+ '; '.join(f'{k}={v}' for k,v in values.items())+f' | {why} |')
    text += ['', '## Lacuna de evidência versus conflito','',
      '- **ND1 5′:** falta referência próxima com começo completo. MK266701.1 é congenérica e útil em 3′, mas declara 5′ parcial; não define um novo início. ATC 2660 é permitido. Mover para 2675 daria TTG, não início permitido na tabela usada. Manter provisoriamente 2660 não é confirmar esse limite; a falta não bloqueia 3635 em 3′.',
      '- **ND3 5′:** projeções brutas divergentes não se converteram em alternativas proteicas corroboradas. Não há sugestão de novo início. Preservar ATG 9405 ao examinar 9744 em 3′.',
      '- **ATP6 e COX1 5′:** conflito entre alternativas válidas, não simples falta de alinhamento. Mais hits semelhantes não resolvem esse conflito.',
      '- **COX3/Gly, rrnL/Leu2:** a dúvida é a atribuição de uma base e o processamento/estrutura, não o número total de genes nem a presença da proteína.',
      '- **ND4 5′:** bloqueio técnico de sobreposição nova, apesar de contexto homólogo específico sustentando os 7 nt. A sobreposição não é contraevidência automática.',
      '- **COX2 3′:** bloqueio técnico por IUPAC e discrepância de limites. R7160 está em CCR 7158..7160: CCA/CCG traduzem Pro, sem X; não é necessário mudar a montagem para considerar 7641. O aplicador atual ainda recusaria essa ambiguidade: resolver sua política antes de aplicar, sem converter R em base arbitrária.',
      '- **ND2 3′:** T4889, TA4890 e TAG4891 traduzem os mesmos 344 aa. O bônus de tipo de stop do modelo não é evidência direta de processamento; permanece opção de menor prioridade.', '',
      '## Sobreposição ND4L/ND4 nas referências já disponíveis','', '| Acesso | Organismo | ND4L | ND4 | Bases compartilhadas |','|---|---|---|---|---:|']
    for row in overlaps:text.append(f'| {row["accession"]} | {row["organism"]} | {row["ND4L"]} | {row["ND4"]} | {row["overlap_nt"]} |')
    discovery=manifest['stages']['core_nt'];volumes=discovery['volumes']
    text += ['', '## Amostragem da core_nt','',
      f'A versão da base usada pelo piloto anuncia **{discovery["available_volume_count"]} volumes ativos, 00..74**. Os oito selecionados foram **'+', '.join(Path(v['volume']).name for v in volumes)+'**.',
      'Critério determinístico: índices round(i × 74 / 7), i=0..7, isto é, espaçamento aproximadamente uniforme na lista de volumes do alias. Não foi amostragem aleatória, por família, por conteúdo mitocondrial ou por proximidade de Sphaenorhynchus.',
      '**00 excedeu 150 s e não contribuiu resultados; os outros sete concluíram**. Portanto, há resultados de sete volumes, não de oito. Os 67 não selecionados e o selecionado não concluído não fornecem evidência nesta rodada.',
      '**Filtro taxonômico:** não houve taxidlist ou painel de acessos no comando BLAST de descoberta. Depois dos HSPs, o planejamento de recuperação reteve taxids de Amphibia, usando a lista de 17.444 IDs incluindo descendentes de 8292. A anotação GenBank também precisava indicar Amphibia. O painel local foi complemento, não restrição à descoberta.',
      'Parâmetros em cache: megablast, palavra 20, e-value 1e-8, até 80 sujeitos e dois HSPs por sujeito/consulta, janelas de gene com ±150 nt, duas buscas simultâneas com quatro threads cada. Até 48 acessos anotados eram permitidos; 44 foram recuperados.',
      'Limitações: volumes não representam cotas de espécies ou nucleotídeos; parentes próximos podem estar nos 68 volumes sem resultado. Há teto de hits e anotações, e megablast/palavra 20 pode perder homólogos divergentes. Filtrar Amphibia só depois dos hits não garante que os 80 melhores incluam todos os anfíbios relevantes. Ausência no resultado não prova inexistência na base, nem inexistência de mitogenoma congenérico completo.', '',
      '## Quais lacunas realmente pedem dados adicionais','',
      '| Questão | Nova busca agora? | Complemento que discrimina |','|---|---|---|',
      '| ATP6 5′ / COX1 5′ | Não foi executada; provavelmente será útil uma busca dirigida | Anotações com começo completo em Sphaenorhynchus/Dendropsophini e fontes independentes, não só mais registros do mesmo grupo |',
      '| ND1 / ND3 5′ | Só é necessária se quisermos corrigir esses inícios | Referências próximas com 5′ completo e validado. Não é pré-requisito para examinar as sugestões 3′ |',
      '| COX3/Gly e rrnL/Leu2 | Outra busca ampla não é o primeiro passo | Rever estruturas/bordas com modelos mitocondriais e contexto anotado próximo; RNA maduro seria evidência direta de corte |',
      '| ND3/Arg | Cache já permite comparar o conjunto G2-A | Validar estrutura da alternativa 9741 apenas se ela for considerada; mais votos de homologia não justificam expansão |',
      '| ND4 5′ | Não para apresentar a opção atual | Os homólogos em cache já sustentam a extensão e a sobreposição de 7 bases |',
      '| rrnL 5′ / COX2 3′ | Não para apresentar estas opções | Há alternativas concretas no cache. Em COX2, separar limitação do validador IUPAC de incerteza de tradução |',
      '| ND2 3′ | Não como prioridade | Anotação do contexto e processamento junto a Trp; proteína é idêntica nas três opções |', '',
      'Os outros casos classificados globalmente como inconclusivos não foram transformados em uma fila de mudanças: diferenças marginais entre preditores ou evidência local insuficiente, sem candidato específico convincente, não justificam ampliar esta rodada.', '',
      'Este TSV é uma **lista nova de opções por extremidade**, não um arquivo já aceito pelo comando apply. Nenhuma decisão anterior foi modificada; nenhum conjunto foi aprovado; não houve acesso à clustered_nr.']
    (out/'manual_review.md').write_text('\n'.join(text)+'\n')
    assert all(c.filehash(path)==sha for path,sha in before.items())
    c.write_json(out/'preservation.json',{'protected_files':before,'changed_files':[],
        'corrections_applied':False,'searches_executed':False,'clustered_nr_accessed':False,
        'source_analysis_id':manifest['analysis_id'],'option_count':len(options),'generator_sha256':c.filehash(__file__)})
    print(out/'manual_review.md');print('Opções por extremidade:',len(options),'arquivos relevantes preservados:',len(before))


if __name__=='__main__':main()
