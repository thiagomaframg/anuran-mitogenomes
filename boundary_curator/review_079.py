"""Read-only scientific review of the frozen 079 pilot. Writes a separate review."""
import argparse
import csv
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from Bio.SeqFeature import BeforePosition, AfterPosition

from boundary_curator.cli import (filehash, read_json, write_json, table, name, normalize,
                                 local_references, metrics, parse_location, location_text)


def fmt(loc):
    def pos(p,start=False):
        prefix='<' if isinstance(p,BeforePosition) else '>' if isinstance(p,AfterPosition) else ''
        return prefix+str(int(p)+(1 if start else 0))
    parts=[pos(p.start,True)+'..'+pos(p.end) for p in loc.parts]
    if loc.strand==-1: parts.reverse()
    result=parts[0] if len(parts)==1 else 'join('+','.join(parts)+')'
    return 'complement('+result+')' if loc.strand==-1 else result


def codons(record,feature):
    nt=str(feature.extract(record.seq)).upper()
    offset=int(feature.qualifiers.get('codon_start',['1'])[0])-1
    m=metrics(record,feature); aa=m['translation']; coding=nt[offset:offset+len(aa)*3]
    return [coding[i:i+3] for i in range(0,len(coding),3)],nt[offset+len(aa)*3:],aa


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--analysis',default='boundary_curator/runs/079')
    parser.add_argument('--out',default='boundary_curator/reviews/079_detailed_20261106')
    args=parser.parse_args(); run=Path(args.analysis).resolve(); out=Path(args.out).resolve()
    if out==run or out.is_relative_to(run): raise ValueError('A revisão deve ficar fora da análise original')
    manifest=read_json(run/'manifest.json')
    protected={str(p):filehash(p) for p in run.rglob('*') if p.is_file()}
    for key in ('fasta','genbank'):
        p=Path(manifest['sources'][key]); protected[str(p)]=filehash(p)
        assert protected[str(p)]==manifest['sources'][key+'_sha256']
    record=SeqIO.read(manifest['sources']['genbank'],'genbank')
    cases=read_json(run/'cases.json'); by_gene={c['gene']:c for c in cases}
    features={name(f):f for f in record.features if f.type in ('CDS','rRNA','tRNA')}
    refs=local_references([Path(p) for p in manifest['config']['reference_genbanks']])
    panel=set(Path(manifest['config']['core_accession_list']).read_text().split())
    actual={r['accession'] for r in csv.DictReader((run/'core_hits.tsv').open(),delimiter='\t')}
    all_alns=read_json(run/'cache/reference_alignments/alignments.json')
    out.mkdir(parents=True,exist_ok=False); (out/'alignments').mkdir()

    def ref_feature(acc,gene):
        ref=refs[acc][0]
        return ref,next(f for f in ref.features if f.type=='CDS' and normalize(name(f))==normalize(gene))

    panel_rows=[]
    for acc in sorted(panel):
        ref,path=refs[acc]; tax=ref.annotations.get('taxonomy',[])
        primary=next((r for r in ref.annotations.get('references',[]) if r.title!='Direct Submission'),None)
        panel_rows.append({'accession':acc,'core_nt_retrieved':acc in actual,'organism':ref.annotations['organism'],
            'length_nt':len(ref),'genus':ref.annotations['organism'].split()[0],
            'tribe_from_genbank':next((x for x in tax if x.endswith('ini')),''),
            'record_description':ref.description,'cds_count':sum(f.type=='CDS' for f in ref.features),
            'rrna_count':sum(f.type=='rRNA' for f in ref.features),'trna_count':sum(f.type=='tRNA' for f in ref.features),
            'source':str(path),'source_sha256':filehash(path),
            'primary_publication':primary.title if primary else 'not available'})
    table(out/'reference_panel_audit.tsv',panel_rows)

    positive={
      'tRNA-Val':'Ambos os preditores coincidem com os limites atuais e há projeções homólogas concordantes nos dois extremos.',
      'tRNA-Ile':'Dois preditores e seis projeções de cada extremidade sustentam os limites atuais; sobreposição com Gln não invalida isso.',
      'tRNA-Asn':'Dois preditores e seis projeções por extremidade concordam com a anotação atual.',
      'tRNA-Tyr':'Dois preditores coincidem; seis projeções 5′ e cinco 3′ sustentam os limites atuais.',
      'tRNA-Lys':'Ambos os preditores sustentam 7642..7713; seis projeções sustentam 5′. A sobreposição de oito bases deve ser investigada pelo lado de COX2.',
      'ATP8':'Seis projeções dos dois extremos, início ATG, término TAA e conservação proteica sustentam 7714..7878.',
      'tRNA-His':'Ambos os preditores coincidem e seis projeções sustentam 3′; suporte 5′ é estrutural, não ausência de hits.',
      'tRNA-Ser2':'Dois preditores concordam em 11545..11611/anticódon GCT. Suporte estrutural; homologia de limites insuficiente.',
      'ND5':'Seis projeções nucleotídicas coincidem nos dois extremos e a CDS tem início/término válidos; sobreposição de 17 bases com ND6 é preservada como observação.',
      'CYTB':'5′ tem seis projeções concordantes; 3′ tem uma projeção nt e quatro referências completas com extremidade proteica alinhada, mesmo comprimento e parada válida. JX564881.1 é curta para este gene e não sustenta 3′.',
      'tRNA-Leu':'Dois preditores e seis projeções por extremidade concordam com 17918..17989/anticódon TAG.',
      'tRNA-Pro':'Dois preditores sustentam 18062..18130 na fita reversa; seis projeções concordam em 3′. Não há evidência nesta análise para encurtar/estender este tRNA.'}
    reasons={
      'rrnS':'Referência congenérica tem 5′ parcial e o HSP não inclui seu último nucleotídeo; homologia interna não fecha os dois limites.',
      'rrnL':'Uma espécie congenérica projeta 5′ 49 bases antes (1001); seu 3′ é parcial. Extensão 1050→1001 é hipótese, não proposta aprovada.',
      'tRNA-Leu2':'Homologia favorece limites atuais, mas ARWEN 2601..2675 difere de tRNAscan/atual 2602..2674; revisar junto a ND1.',
      'ND1':'Inícios das referências são imprecisos; atual ATC é permitido. T em 3635 é plausível para término incompleto, mas início/integração com Leu2 permanecem incertos.',
      'tRNA-Gln':'5′ reverso sem projeção exata; ARWEN expande ambas as pontas em uma base e muda a sobreposição com Ile.',
      'tRNA-Met':'Homologia favorece atuais, mas ARWEN expande ambas as pontas em uma base e invade ND2.',
      'ND2':'5′ sustentado; 3′ não fecha no alinhamento e sobrepõe tRNA-Trp por duas bases. Parada válida não basta para confirmar limite.',
      'tRNA-Trp':'Homologia favorece atuais; ARWEN acrescenta uma base em 3′ e cria interação com Ala. Revisão conjunta com ND2.',
      'tRNA-Ala':'Sem projeções exatas de limite no subconjunto selecionado; preditores discordam uma base em 3′ biológico.',
      'tRNA-Cys':'Preditores discordam uma base em 3′ reverso; projeções incluem deslocamento de +1 e atual.',
      'COX1':'Cinco referências projetam início três bases antes; início atual ATA e proteína quase completa são compatíveis, mas a extensão precisa de validação de início, não aplicação automática.',
      'tRNA-Ser':'Projeções sustentam atuais; ARWEN encurta uma base de cada lado em relação a tRNAscan/atual.',
      'tRNA-Asp':'Dois preditores sustentam atual, mas projeções 3′ divergem entre atual e -2 bases; inconclusivo na resolução exata.',
      'COX2':'5′ sustentado; C-terminal possui resíduos adicionais/variáveis e sobreposição de oito bases com Lys. Alternativa de término T em 7641 precisa de investigação conjunta.',
      'tRNA-Gly':'Atual 9336..9404 é preferido por homologia e tRNAscan; ARWEN 9335..9405 conflita com COX3+1 e ND3. Preferência não equivale a fechamento definitivo.',
      'ND3':'ATG e proteína terminal WAE são sustentados; T em 9744 e fronteira de Arg favorecem a hipótese +1, que o critério local anterior não propôs. Continua pendente no TSV.',
      'tRNA-Arg':'Preditores concordam com atuais, mas duas projeções de 5′ deslocam -4 bases; revisar em conjunto com ND3.',
      'ND4L':'3′ tem suporte concordante; 5′ tem apenas uma projeção exata e diferenças proteicas iniciais. Não há evidência suficiente para confirmar ambos os limites.',
      'ND4':'Cinco projeções sugerem início 36 bases antes; local proteico omite 13 aa iniciais das referências. Não propor extensão sem validar fase/início/vizinhos.',
      'ND6':'3′ reverso sustentado; 5′ não fecha no alinhamento, com três aa iniciais fora do HSP. Sobreposição com ND5 não decide o limite.',
      'tRNA-Glu':'5′ tem projeções atuais; ARWEN expande ambas as pontas uma base. 3′ continua incerto.',
      'tRNA-Thr':'3′ favorece atual em homologia, ARWEN acrescenta uma base e aumenta sobreposição com Pro; 5′ sem projeção exata.',
      'tRNA-Phe':'Homologia favorece atuais, mas ARWEN expande ambas as pontas uma base; interação com Pro e circularidade exigem revisão.'}
    summaries=[]
    for c in cases:
        gene=c['gene']; group='1_sustentado_operacionalmente' if gene in positive else '2_proposta_existente' if c['proposed_location'] else '3_inconclusivo_ou_pendente'
        reason=positive.get(gene,reasons.get(gene,c['reason']))
        if gene=='ATP6': reason='7869 favorecido pelo painel Lophiohylini; ATC atual é permitido e Hyla tem N-terminal longo. Confiança heurística anterior não resolve definitivamente 7860 vs 7869.'
        if gene=='COX3': reason='9335 acrescenta T incompleto, com 261 aa inalterados; apoio de anotação terminal e contexto, condicionado à resolução conjunta de Gly.'
        summaries.append({'genome':record.id,'gene':gene,'current_location':c['current_location'],'category':group,
            'review_reason':reason,'existing_proposal':c['proposed_location'],
            'five_prime_votes':json.dumps(c['evidence_5']['reference_delta_votes']),
            'three_prime_votes':json.dumps(c['evidence_3']['reference_delta_votes']),
            'structural_predictions':'; '.join(h['predictor']+':'+h['location'] for h in c['structure_hits']),
            'decision_file_untouched':True})
    assert len(summaries)==37 and len({r['gene'] for r in summaries})==37
    table(out/'all_37_genes_review.tsv',summaries)

    pa=Align.PairwiseAligner(mode='global'); pa.substitution_matrix=substitution_matrices.load('BLOSUM62')
    pa.open_gap_score=-11; pa.extend_gap_score=-1
    representatives=['OP572192.1','OP572169.1','OP572176.1','OR398489.1']
    variants={
      'ATP6': [('atual','7860..8552'),('proposta_existente','7869..8552')],
      'COX3': [('atual','8552..9334'),('proposta_existente','8552..9335')],
      'ND1': [('atual','2660..3634'),('hipotese_T_mais1','2660..3635'),('hipotese_T_menos2','2660..3632')],
      'ND3': [('atual','9405..9743'),('hipotese_T_mais1','9405..9744'),('hipotese_T_menos8','9405..9735')]}
    comparison_rows=[]; detail={}
    for gene,vs in variants.items():
        for variant,loc in vs:
            import copy
            qf=copy.deepcopy(features[gene]); qf.location=parse_location(loc,len(record),True,1)
            qc,qt,qa=codons(record,qf)
            for acc in representatives:
                ref,rf=ref_feature(acc,gene); rc,rt,ra=codons(ref,rf)
                aln=pa.align(qa,ra)[0]; aq,ar=str(aln[0]),str(aln[1]); qi=ri=0; nq=[]; nr=[]
                for x,y in zip(aq,ar):
                    nq.append('---' if x=='-' else qc[qi]); nr.append('---' if y=='-' else rc[ri])
                    qi+=x!='-'; ri+=y!='-'
                text=[f'079 {gene}: {loc}, variante {variant}; fita +; tabela 2',
                      f'{acc} {ref.annotations["organism"]}: {fmt(rf.location)}; codon_start={rf.qualifiers.get("codon_start",["1"])[0]}; tabela {rf.qualifiers.get("transl_table")}',
                      'Global protein alignment BLOSUM62; gap open -11; extension -1. One optimal alignment, not phylogenetic proof.',
                      f'Query stop/tail={qt!r}; reference stop/tail={rt!r}; reference qualifiers='+json.dumps(rf.qualifiers,ensure_ascii=False),str(aln),
                      'Codon alignment projected from the protein alignment. Stop/tail is displayed separately, not inferred from this alignment.']
                for i in range(0,len(nq),20):
                    text += [f'079 codons {i+1:4d} '+ ' '.join(nq[i:i+20]),f'REF codons {i+1:4d} '+ ' '.join(nr[i:i+20]),'']
                fn=f'{gene}_{variant}_{acc}.txt'; (out/'alignments'/fn).write_text('\n'.join(text)+'\n')
                row={'gene':gene,'variant':variant,'current_or_hypothetical_location':loc,'accession':acc,
                    'reference_organism':ref.annotations['organism'],'reference_location':fmt(rf.location),
                    'reference_5_known':not isinstance(rf.location.start,(BeforePosition,AfterPosition)),
                    'query_start_codon':str(qf.extract(record.seq))[:3],
                    'reference_start_codon':str(rf.extract(ref.seq))[:3],
                    'query_protein_length':len(qa),'reference_protein_length':len(ra),'global_score':float(aln.score),
                    'query_5_aligned':aq[:40],'reference_5_aligned':ar[:40],
                    'query_3_aligned':aq[-35:],'reference_3_aligned':ar[-35:],
                    'query_5_codons':' '.join(nq[:12]),'reference_5_codons':' '.join(nr[:12]),
                    'query_3_codons':' '.join(nq[-8:]),'reference_3_codons':' '.join(nr[-8:]),
                    'query_terminal_stop_or_tail':qt,'reference_terminal_stop_or_tail':rt,
                    'reference_note':' | '.join(rf.qualifiers.get('note',[])),
                    'reference_transl_except':' | '.join(rf.qualifiers.get('transl_except',[])),
                    'alignment_file':'alignments/'+fn}
                comparison_rows.append(row); detail[(gene,variant,acc)]=row
    table(out/'focused_terminal_comparisons.tsv',comparison_rows)

    L=[]
    def add(*lines): L.extend(lines)
    def seq(a,b): return str(record.seq[a-1:b])
    def simple_block(a,b):
        add('```text')
        for start in range(a,b+1,30):
            end=min(start+29,b); add(f'{start:5d}..{end:<5d} {seq(start,end)}')
        add('```','')
    def aa_block(gene,variant,end):
        for acc in representatives:
            row=detail[(gene,variant,acc)]; index='5' if end=='5' else '3'
            add('```text',f'079 {row["current_or_hypothetical_location"]:<18} {row["query_"+index+"_aligned"]}',
                f'{acc:<24} {row["reference_"+index+"_aligned"]}','```')
        add('')
    def nt_block(gene,variant,end):
        for acc in representatives:
            row=detail[(gene,variant,acc)]; index='5' if end=='5' else '3'
            add('```text',f'079 {row["current_or_hypothetical_location"]:<18} {row["query_"+index+"_codons"]}',
                f'{acc:<24} {row["reference_"+index+"_codons"]}')
            if end=='3': add(f'Cauda/parada 079={row["query_terminal_stop_or_tail"] or "ausente"}; REF={row["reference_terminal_stop_or_tail"] or "ausente"}')
            add('```')
        add('')
    def ref_coordinates(gene):
        add('| Acesso | CDS anotada na referência (1-based) | Primeiro códon | Cauda/parada |',
            '|---|---|---|---|')
        for acc in representatives:
            rr,rf=ref_feature(acc,gene); cc,tail,aa=codons(rr,rf)
            add(f'| {acc} | {fmt(rf.location)} | {str(rf.extract(rr.seq))[:3]} | {tail or "ausente"} |')
        add('')

    add('# Revisão detalhada do piloto 079 — sem aplicação','',
        f'Gerada em {datetime.now(timezone.utc).isoformat()}. Análise original: `{manifest["analysis_id"]}`.',
        f'Genoma {record.id}, {len(record)} bases; coordenadas **1-based inclusivas**, todas as quatro CDS discutidas na fita **+**; código mitocondrial **2**.',
        'Esta revisão é separada do relatório automático. Não executa analyze/apply, não reescreve o TSV e não consulta clustered_nr. As hipóteses adicionais abaixo não se tornam sugestões aceitas nem alteram as sugestões originais.', '',
        '## Conclusões da revisão','',
        '- **ATP6:** 7869 é favorecido pelos inícios anotados do painel Lophiohylini e remove uma extensão de três resíduos sem homólogo nesse grupo. **7860 também é um início permitido (ATC)**; Hyla possui um N-terminal mais longo e o alinhamento global favorece mais o atual que o encurtado contra essa referência. A escolha não está resolvida fora do painel enviesado. A confiança moderada automática era heurística, não validação independente.',
        '- **COX3:** 9335 é T, imediatamente após o códon de Ser 9332..9334. Sua inclusão representa um possível stop T incompleto, mantendo 261 aa. A interpretação tem apoio das anotações de referências e favorece Gly 9336..9404; a alternativa ARWEN 9335..9405 cria conflito de uma base com COX3 e outra com ND3.',
        '- **ND1:** referências não definem o início, pois ele é anotado como impreciso. O começo atual ATC é permitido; deslocá-lo para 2675 daria TTG, fora dos inícios da tabela 2 utilizada. T em 3635 é hipótese plausível de término incompleto, ainda pendente.',
        '- **ND3:** o limite atual inclui toda a proteína terminal WAE, mas não inclui uma parada. T em 9744 preserva WAE e corresponde ao padrão de término incompleto anotado nas referências. A pendência automática refletia falta de uma projeção nucleotídica local exata, não evidência contra +1 nem suporte positivo ao término atual.', '',
        '## O que significam os alinhamentos','',
        'Os alinhamentos locais do piloto são preservados em cache/reference_alignments da análise original. Nesta revisão também foram calculados alinhamentos **globais de proteínas** (BLOSUM62; abertura de gap -11, extensão -1), projetados em códons para visualizar as extremidades. Scores só são comparáveis entre alternativas contra a mesma referência; não são probabilidades ou distâncias filogenéticas. Uma solução ótima foi exibida. Regiões forçadas a alinhar, sobretudo inícios parciais de ND1, não passam a ser evidência de limite.',
        'A tradução da primeira posição de um início permitido é representada por M; ATC continua sendo o códon observado no DNA. TGA codifica W na tabela 2. As caudas T/TA são mostradas separadamente e não traduzidas como aminoácidos nem completadas na montagem.', '',
        'Referências representativas nos blocos abaixo (outras referências que geraram votos constam do piloto):', '',
        '| Acesso | Organismo | Distância taxonômica documentada | Origem editorial |','|---|---|---|---|')
    for acc in representatives:
        ref,path=refs[acc]; tribe=next(x for x in ref.annotations['taxonomy'] if x.endswith('ini'))
        publication=next(x.title for x in ref.annotations['references'] if x.title!='Direct Submission')
        add(f'| {acc} | {ref.annotations["organism"]} | Hylidae/Hylinae; outro gênero, {tribe}, versus Dendropsophini no GenBank congenérico | {"estudo de 2022 compartilhado" if acc.startswith("OP") else "publicação de 2024, distinta"} |')
    add('', 'As categorias taxonômicas são as dos GenBank locais, sem revalidação nomenclatural. Não foi inferida árvore nem distância em milhões de anos/substituições. Identidade de alinhamento é divergência observada de sequência, não distância taxonômica numérica. O mesmo gênero no painel é Sphaenorhynchus botocudo, mas seus registros só contêm rRNAs/Val: não fornecem ATP6/COX3/ND1/ND3.', '',
        '## ATP6: 7860 versus 7869','',
        'Atual `7860..8552` (693 nt, 230 aa); proposta original `7869..8552` (684 nt, 227 aa). O término 8552 e a fase são mantidos.', '')
    simple_block(7854,7907)
    add('```text','7860..7862 ATC  início atual, permitido na tabela 2','7863..7865 TTG  Leu interno','7866..7868 ACC  Thr interno','7869..7871 ATG  início proposto, permitido na tabela 2','7872..7874 ACC  Thr','7875..7877 TTA  Leu','7878..7880 AAT  Asn; 7878 é também a última base de ATP8','```','',
        'As localizações das referências e seus códons observados são:','')
    ref_coordinates('ATP6')
    add('N-terminal da tradução atual versus referências (gaps são do alinhamento global):','')
    aa_block('ATP6','atual','5')
    add('Alinhamento dos códons iniciais, projetado a partir desse alinhamento proteico:','')
    nt_block('ATP6','atual','5')
    add('| Referência | Score atual | Score com 7869 | Diferença proposta − atual |','|---|---:|---:|---:|')
    for acc in representatives:
        old=detail[('ATP6','atual',acc)]['global_score']; new=detail[('ATP6','proposta_existente',acc)]['global_score']
        add(f'| {acc} | {old} | {new} | {new-old:+g} |')
    add('', 'Os três resíduos `MLT` iniciais do atual aparecem como extensão frente às referências Lophiohylini. O ATG em 7869 coincide com o M inicial desses homólogos e o motivo seguinte TLNLFSQFAS… é conservado; isso é evidência de sequência que vai além da sobreposição. Contudo, a extensão maior de Hyla e o início ATC válido contradizem uma regra de escolher automaticamente o primeiro ATG conservado em Lophiohylini.',
        'Os cinco votos exatos que geraram a proposta vieram de OP572192.1, OP425862.1, OP572180.1, OP572171.1 e OP572181.1: dois gêneros, mas uma publicação compartilhada de 2022. O sexto organismo selecionado, OR398489.1, não teve a extremidade 5′ projetada pelo alinhamento local. Portanto, 5/6 não são cinco validações independentes nem um teste imparcial do início em Hylidae.',
        'ATP8 permanece `7714..7878`, 165 nt: sobreposição 19→10 bases. Sua sequência, tradução e limite não mudam. ATP6/COX3 continuam compartilhando a base 8552. As duas propostas originais são compatíveis entre si, sem ampliar essa sobreposição. Esses efeitos são consequências, não a justificativa primária. Não é necessário alterar ATP8 para testar a hipótese ATP6, e aprovar ATP6 não autoriza outra alteração.',
        '**Reavaliação:** 7869 é uma hipótese comparativamente favorecida por esse painel, mas a evidência disponível não exclui uma extensão N-terminal específica da linhagem iniciada em 7860. Complemento necessário: ATP6 anotadas de Sphaenorhynchus ou outros Dendropsophini, fontes de anotação independentes e alinhamento filogeneticamente mais equilibrado; clustered_nr pode fornecer homólogos adicionais, sem provar por si só o sítio de iniciação.', '',
        '## COX3 e tRNA-Gly: revisão conjunta','',
        'Atual `8552..9334`: 783 nt = 261 códons, sem parada terminal. Proposta `8552..9335`: 784 nt = 261 códons + T; a proteína não muda. O início 8552 (ATG) e a extremidade proteica N-terminal têm suporte concordante; a discussão é a representação de 3′.', '')
    simple_block(9317,9364)
    add('```text','9317..9319 ATC  I','9320..9322 TAT  Y','9323..9325 TGA  W (tabela 2)','9326..9328 TGA  W (tabela 2)','9329..9331 GGC  G','9332..9334 TCT  S  ← término atual','9335       T      ← base adicional proposta, não um códon completo','9336..     ATTTTCTTAG… início atual de tRNA-Gly','```','',
        'O triplete genômico 9335..9337 é TAT, não TAA. O modelo é **corte do RNA após 9335 e complementação por adenilação**, tal como anotado em referências; não se está encontrando um stop completo na montagem. Não há evidência direta de RNA desse processamento no 079.', '',
        'Localizações anotadas nas referências:','')
    ref_coordinates('COX3')
    add('C-terminal proteico (idêntico no atual e na proposta):','')
    aa_block('COX3','atual','3')
    add('Códons terminais e caudas anotadas:','')
    nt_block('COX3','proposta_existente','3')
    add('As seis referências que projetaram exatamente +1 (OP572169.1, OP572168.1, OP572189.1, OP572176.1, OP572177.1, OP572179.1) anotam 784 nt e T incompleto com nota de adenilação/transl_except. Elas vêm do mesmo estudo de 2022. Hyla OR398489.1, de publicação distinta, anota 785 nt e TA: apoia a interpretação de parada incompleta, embora não seja uma projeção exata da base 9335 do 079.', '',
        '| Configuração dos limites | Relação COX3/Gly | Relação Gly/ND3 atual |','|---|---|---|',
        '| COX3 atual 9334 + Gly atual 9336..9404 | base 9335 fica fora das duas features | adjacentes a ND3 9405 |',
        '| COX3 proposto 9335 + Gly atual 9336..9404 | adjacentes; T pertence a COX3 | adjacentes |',
        '| COX3 atual 9334 + Gly ARWEN 9335..9405 | adjacentes; T pertence a Gly | compartilham 9405 |',
        '| COX3 proposto 9335 + Gly ARWEN 9335..9405 | compartilham 9335 | compartilham 9405 |','',
        'tRNAscan-SE mito vertebrado prediz Gly **9336..9404**, 69 nt, anticódon TCC em 9366..9368, score 95,3. ARWEN prediz **9335..9405**, 71 nt, mesmo anticódon. Seis projeções homólogas selecionadas apoiam ambos os limites atuais, portanto o limite atual de Gly tem suporte positivo, não mera ausência de proposta.',
        'Estrutura tRNAscan-SE (o score não é comparável a um score de ARWEN):','```text',
        seq(9336,9404),
        '>>>>>>>..>>>>.....<<<<.>>>>>.......<<<<<....>>>>>.......<<<<<<<<<<<<.',
        '```','',
        'A expansão ARWEN acrescenta um T em 5′ e um A em 3′; esse A é a primeira base do ATG de ND3. Em um modelo de corte por excisão do tRNA, a hipótese COX3-T requer cortar após 9335, enquanto o início ARWEN de Gly implica outro corte. Isso é um conflito entre modelos de processamento; a simples presença de uma sobreposição não prova erro biológico.',
        '**Reavaliação:** COX3+1 tem suporte mais específico que simplesmente procurar uma parada. Deve ser discutido junto com a preferência por Gly 9336..9404, sem converter automaticamente essa preferência em alteração de tRNA. Falta confirmar as extremidades de RNA/estrutura com evidência independente; comparar Gly/COX3 anotados em parentes mais próximos e outros modelos mitocondriais ajuda, mas não substitui RNA quando a resolução de uma base é decisiva.', '',
        '## ND1: início e término não devem ser confundidos','',
        'Atual `2660..3634`, 975 nt, 325 aa. Não existe proposta formal no TSV. As alternativas abaixo são hipóteses de revisão.', '')
    simple_block(2645,2725)
    add('```text','2660..2662 ATC  início atual permitido','2663..2665 CTC  L','2666..2668 TCG  S','2669..2671 TTA  L','2672..2674 ACT  T  ← 2674 é o fim atual de tRNA-Leu2','2675..2677 TTG  L  ← não é início permitido na tabela 2 usada','```','',
        'tRNA-Leu2 atual/tRNAscan é 2602..2674 (73 nt); ARWEN é 2601..2675 (75 nt), mesmo anticódon TAA. A sobreposição atual com ND1 é de 15 bases (2660..2674); com ARWEN passaria a 16. Não há base para simplesmente mover ND1 para depois do tRNA.', '',
        'Localizações anotadas nas referências:','')
    ref_coordinates('ND1')
    add('N-terminal global:','')
    aa_block('ND1','atual','5')
    add('Todas as referências selecionadas de ND1, inclusive Hyla, começam com coordenada `<`: elas declaram início incompleto/impreciso e começam por TTG. Os cinco resíduos iniciais do 079 alinhados contra gaps não demonstram uma extensão errada: a referência já declara que seu 5′ falta. O comprimento 320 aa das referências também não é um comprimento completo esperado de ND1.', '',
        'Contexto 3′:','')
    simple_block(3617,3664)
    add('```text','3617..3619 TTT  F','3620..3622 ATC  I','3623..3625 CCA  P','3626..3628 CCA  P','3629..3631 ATT  I','3632..3634 TCC  S  ← término atual','3635       T      ← alternativa de T incompleto','3636..     GGAAATGTGC… início atual de tRNA-Ile','```','',
        'C-terminal proteico atual:','')
    aa_block('ND1','atual','3')
    add('Códons C-terminais contra referências que anotam T incompleto:','')
    nt_block('ND1','hipotese_T_mais1','3')
    add('| Hipótese 3′ | Proteína | Relação com Ile 3636..3706 | Interpretação |','|---|---|---|---|',
        '| Manter 3634 | 325 aa, termina …FIPPIS | uma base T entre as features | não representa parada completa nem T/TA incompleto |',
        '| 3635 (+1) | mesmos 325 aa + T | adjacentes | preserva Ser e usa o T imediatamente anterior a Ile; hipótese de processamento coerente |',
        '| 3632 (-2) | 324 aa + T | três bases entre as features | remove a Ser final; não favorecida apenas pela presença de T |',
        '| 3641 (+7) | adiciona dois aa e T | invade seis bases de Ile | requer evidência adicional e conflita com limites sustentados de Ile |','',
        'A região terminal do 079 é homóloga, mas os últimos resíduos variam (IS versus AT/IT/TA nas referências); o alinhamento local cortou os últimos resíduos e não projetou a base terminal. Isso é **ausência de uma projeção exata**, não suporte a manter 3634. T em 3635 é sugestivo pela anotação das referências e pelo contexto de Ile, mas não resolve o início nem prova o corte de RNA.',
        '**Complemento necessário:** ND1 completos de parentes próximos com início explicitamente definido e curado; alinhamento com flancos e comparação dos modelos Leu2/ND1/Ile, avaliando cada extremidade separadamente. Não usar o início parcial TTG das referências para impor um novo start no 079.', '',
        '## ND3: por que o caso ficou pendente e o que o contexto acrescenta','',
        'Atual `9405..9743`, 339 nt, 113 aa. ATG 9405..9407 é permitido e o alinhamento proteico global mantém a extremidade inicial. O primeiro HSP local não alcançar esse começo não é evidência de que o início esteja errado.', '')
    simple_block(9390,9458)
    ref_coordinates('ND3')
    add('N-terminal global:','')
    aa_block('ND3','atual','5')
    simple_block(9726,9773)
    add('```text','9726..9728 GGC  G','9729..9731 CTA  L','9732..9734 GAA  E','9735..9737 TGA  W (tabela 2)','9738..9740 GCA  A','9741..9743 GAG  E  ← término atual','9744       T      ← alternativa +1, não proposta no TSV','9745..     GAGATGATAG… início atual de tRNA-Arg','```','',
        'C-terminal global:','')
    aa_block('ND3','atual','3')
    add('Códons terminais e cauda T da hipótese +1:','')
    nt_block('ND3','hipotese_T_mais1','3')
    add('As referências representativas anotam **340 nt = 113 aa + T**, com transl_except e nota de adenilação. O 079 conserva o motivo terminal WAE; a hipótese 9744 mantém essa proteína e o T fica imediatamente antes de Arg 9745..9813, previsto pelos dois programas. A alternativa -8, terminando em 9735, removeria WAE (ficariam 110 aa + T), sendo pior sustentada pela conservação terminal. O triplete genômico 9744..9746 é TGA, que é Trp, não stop, na tabela 2.',
        'Os alinhamentos nucleotídicos locais selecionados deixaram dois nucleotídeos finais da referência fora do HSP. O filtro exigia projetar a última base real e por isso não produziu coordenadas. A comparação agora exposta, que combina anotação de parada parcial, proteína terminal e vizinhança, dá suporte contextual específico a +1. A proteína por si só não distingue 9743 de 9744: ambas traduzem 113 aa.',
        'Arg merece atenção adicional: os dois preditores mantêm 9745..9813, mas duas projeções homólogas de 5′ indicam -4 bases. Se Arg começasse em 9741, haveria sobreposição de três bases com ND3 atual e quatro com a hipótese +1. Uma hipótese de expansão de Arg não pode ser combinada automaticamente com a de término de ND3.',
        '**Reavaliação:** não há suporte terminal positivo para interpretar 9743 como parada; há suporte contextual a T em 9744. O caso permanece pendente no TSV, sem nova proposta formal. Para fechar a decisão, revisar alinhamento terminal com parada incompleta modelada, referências independentes/próximas e os limites de Arg; mapear extremidades de RNA seria a evidência direta de processamento.', '',
        '## Auditoria da seleção das referências','',
        'O painel **não foi o conjunto dos 28 melhores hits de uma busca exaustiva**. Foi um painel de conveniência, formado antes da busca dirigida: todos os registros Amphibia existentes em ncbi_lophiohylini_and_seeds.gb, o GenBank local Hyla OR398489.1 e dois registros de Sphaenorhynchus botocudo recuperados a partir dos resultados históricos de rrnL. Registros duplicados pelo mesmo accession foram removidos. O arquivo pilot extra de OP572192.1 não acrescentou um organismo.',
        'Havia **29 acessos solicitados**. A core_nt forneceu 28; OR398489.1 não foi recuperado, mas permaneceu no painel de alinhamento anotado local. Portanto, referências usadas nos alinhamentos de genes não se limitam aos 28 sujeitos do BLAST dirigido.',
        'Os 28 recuperados são: **21 Osteocephalus (75%), 2 Trachycephalus, 2 Sphaenorhynchus, 1 Nyctimantis, 1 Dryaderces e 1 Tepuihyla**. Existem 24 registros longos com 13 CDS e quatro registros curtos (AY843718.1, KU494340.1, MK266722.1, MK266724.1). Os 24 longos incluem registros descritos como genoma parcial: não se exigiu genoma circular completo, o que não garante completude de cada CDS. Nenhum registro congenérico contém as quatro CDS em discussão.',
        'Inclusão inicial: taxonomia Amphibia explícita nos GenBank locais, não uma amostragem equilibrada das tribos de Hylinae. Qualidade/completude não foram filtros rigorosos do painel global. A predominância de Lophiohylini e Osteocephalus limita a transferência de limites para Sphaenorhynchus.',
        'Depois, por gene, o programa exigiu mesmo tipo/nome normalizado, cobertura **da referência** ≥80%, identidade nt ≥60%, identidade até dez pontos percentuais abaixo do melhor e até seis valores distintos de organism, ordenados por identidade/cobertura/score. Não há filtro mínimo equivalente de cobertura de toda a CDS do 079 nesse passo. Nomes organism distintos, inclusive aff., não garantem espécies/táxons ou origens editoriais independentes.',
        'Para propor CDS automaticamente, o critério adicional exigia ≥3 organismos de ≥2 gêneros, ≥80% do subconjunto selecionado concordando nos dois limites, identidade ≥75%, cobertura ref. ≥95%, início/término possíveis, ausência de paradas internas e nenhuma sobreposição nova/aumentada. Esses limiares são heurísticos, sem calibração de erro, e não corrigem viés de amostragem.',
        '**As anotações foram examinadas:** o programa leu FEATURES, extraiu sequências orientadas dos genes, consultou gene/product, codon_start/transl_table e posições imprecisas por extremidade. Não alinhou somente genomas brutos. Porém, a primeira seleção não incorporou adequadamente o significado de note/transl_except e não verificou manualmente cada referência. Nesta revisão foram lidos os qualificadores terminais das referências e as citações para expor a dependência editorial.',
        'Falhas de controle que limitam as conclusões: KU494340.1 é um fragmento de COX1 (648 nt), mas passa por alta cobertura da referência curta; JX564881.1 possui CYTB de 969 nt e não sustenta o término da CDS do 079 (1149 nt). Coordenadas exatas de uma feature não são, isoladamente, prova de completude. As anotações locais não foram recuperadas novamente e comparadas byte a byte com o NCBI nesta revisão; a verificação anterior contra core_nt confirmou sequências, não a qualidade nem independência das FEATURES.', '',
        '| Acesso | Organismo | Comprimento | CDS | Na core_nt dirigida? |','|---|---|---:|---:|---|')
    for x in panel_rows:
        add(f'| {x["accession"]} | {x["organism"]} | {x["length_nt"]} | {x["cds_count"]} | {"sim" if x["core_nt_retrieved"] else "não; só GenBank local"} |')
    add('', 'Painel completo com fontes, checksums, descrições e publicação em reference_panel_audit.tsv. Os 909 HSPs cobrem consultas dos 37 genes, mas vários incluem o mesmo mitogenoma/estudo; não são 909 evidências independentes de limite. A tentativa anterior com o taxid ancestral isolado 8292 retornou zero hits e não é interpretada como ausência de homólogos. Não foi feita nova busca na core_nt nem na clustered_nr nesta revisão.', '',
        '## Resumo dos 37 genes','',
        '1 = **limites atuais com suporte positivo operacional**, limitado aos modelos/dados disponíveis. Não significa validação experimental nem que todas as relações com vizinhos estejam resolvidas. Há suporte estrutural específico para tRNAs e suporte comparativo/de tradução para CDS.',
        '2 = **propostas originais**, sem aceitação; ATP6 sob maior cautela após auditar representatividade, COX3 condicionado à análise conjunta de Gly.',
        '3 = **inconclusivo/pendente em pelo menos uma extremidade**. Isso não significa gene errado nem evidência para mantê-lo. Uma extremidade pode estar bem sustentada e a outra não.', '',
        'Esta classificação é uma revisão manual da evidência armazenada. O rótulo automático anterior insufficient era atribuído genericamente aos casos sem proposta de mudança; não distinguia suporte positivo para manter de evidência ausente/conflitante. O relatório automático e seu TSV permanecem preservados, sem reclassificação retroativa silenciosa.', '',
        '| Grupo | Gene | Localização atual | Evidência/limitação principal |','|---|---|---|---|')
    for x in summaries:
        add(f'| {x["category"][0]} | {x["gene"]} | {x["current_location"]} | {x["review_reason"]} |')
    counts=Counter(x['category'] for x in summaries)
    add('',f'Totais: **{counts["1_sustentado_operacionalmente"]} com suporte positivo operacional, {counts["2_proposta_existente"]} propostas originais, {counts["3_inconclusivo_ou_pendente"]} inconclusivos/pendentes**. Soma = 37. A etapa de busca na base proteica está pendente para as 13 CDS; as traduções/alinhamentos com proteínas de GenBank locais foram avaliados.', '',
        '## Complementos que responderiam às incertezas','',
        '- Amostrar referências com parentesco mais próximo e fontes independentes, recuperando suas FEATURES e verificando início/parada/fuzzy positions e cobertura das duas sequências. Homólogo de proteína isolado não define processamento terminal.',
        '- Reanalisar terminais de CDS com alinhamento que modele a região codificante e a cauda T/TA separadamente, sem forçar o último nucleotídeo a um HSP local e sem prolongar até a primeira parada completa.',
        '- Avaliar os pares Leu2/ND1, COX2/Lys, COX3/Gly/ND3 e ND3/Arg em conjunto. tRNAscan/ARWEN são predições, não observações independentes de moléculas maduras; MiTFi/modelos adicionais ou extremidades de RNA poderiam discriminar alternativas.',
        '- Complementar clustered_nr quando estiver pronta em etapa separada. Nesta revisão não houve leitura, escrita, chamada de ferramenta ou inspeção dos arquivos dessa base.', '',
        'A anotação e a sequência originais, o relatório do piloto e o TSV de decisões foram mantidos byte a byte. Nenhuma alteração foi aplicada. Verificação em preservation_check.json; alinhamentos globais completos e projeções de códons em alignments/.', '')
    (out/'review.md').write_text('\n'.join(L)+'\n')
    changed=[p for p,h in protected.items() if filehash(p)!=h]
    assert not changed,changed
    write_json(out/'preservation_check.json',{'analysis_id':manifest['analysis_id'],'protected_files':protected,
        'changed_files':changed,'approval_sha256_before':protected[str(run/'approvals.tsv')],
        'approval_sha256_after':filehash(run/'approvals.tsv'),'clustered_nr_accessed':False,'corrections_applied':False,
        'summary_counts':dict(counts),'script_sha256':filehash(__file__)})
    print(out/'review.md'); print(dict(counts)); print('Protected files unchanged:',len(protected))


if __name__=='__main__': main()
