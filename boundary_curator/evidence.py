"""Endpoint-specific evidence, reference quality/diversity, and explicit stop models."""
import copy
import csv
import re
import statistics
import inspect
from collections import Counter,defaultdict
from pathlib import Path
import Bio
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.SeqFeature import ExactPosition
from . import cli as c

VERSION='2.0'


def publication_group(record):
    refs=record.annotations.get('references',[])
    published=[r for r in refs if r.title and r.title.lower() not in ('direct submission','unpublished')]
    if published:
        primary=published[0]
        title=re.sub(r'\W+',' ',primary.title.lower()).strip()
        return c.digest(title)[:12],primary.title
    # Unknown provenance is not converted into one independent source per accession.
    return 'unknown_annotation_origin','Origem editorial independente não estabelecida'


def reference_quality(record,feature):
    first,last=feature.location.parts[0],feature.location.parts[-1]
    known5=isinstance(first.start if feature.location.strand==1 else first.end,ExactPosition)
    known3=isinstance(last.end if feature.location.strand==1 else last.start,ExactPosition)
    flags=[]
    if 'partial' in feature.qualifiers: known5=known3=False;flags.append('partial_qualifier')
    if 'pseudo' in feature.qualifiers or 'pseudogene' in feature.qualifiers:
        known5=known3=False;flags.append('pseudogene_reference_local_only')
    if feature.type=='CDS' and not feature.qualifiers.get('transl_table'):
        return {'known_5':False,'known_3':False,'metrics':{'length_nt':len(feature),'translation':'','stop_status':'unknown'},
                'flags':['reference_genetic_code_not_recorded'],'stop_note':'','transl_except':[]}
    m=c.metrics(record,feature)
    if feature.type=='CDS':
        if not m['valid_start'] or m['codon_start']!=1: known5=False;flags.append('undefined_or_invalid_start')
        if m['stop_status']=='absent': known3=False;flags.append('no_complete_or_T_TA_stop')
        if m['internal_stops']: known5=known3=False;flags.append('internal_stop_in_reference')
        if m['ambiguous_bases']: flags.append('ambiguous_bases')
    return {'known_5':known5,'known_3':known3,'metrics':m,'flags':flags,
            'stop_note':' | '.join(feature.qualifiers.get('note',[])),
            'transl_except':feature.qualifiers.get('transl_except',[])}


def taxonomy(record,target_taxon,target_lineage):
    organism=record.annotations.get('organism','unknown');genus=organism.split()[0]
    lineage=record.annotations.get('taxonomy',[])
    if target_taxon and genus==target_taxon.split()[0]: level=0;label='mesmo gênero'
    else:
        common=[x for x in lineage if x in target_lineage]
        deepest=common[-1] if common else None
        if deepest and deepest.endswith('ini'):level=1;label='mesma tribo, outro gênero'
        elif deepest and deepest.endswith('inae'):level=2;label='mesma subfamília, outra tribo/gênero'
        elif deepest and deepest.endswith('idae'):level=3;label='mesma família, outro grupo'
        elif deepest:level=4;label='ancestral compartilhado: '+deepest
        else:level=5;label='proximidade além do gênero não estabelecida'
    return {'genus':genus,'organism':organism,'taxonomy':lineage,'distance_level':level,'taxonomic_distance':label}


def coverage_gate(query_coverage,reference_coverage,reference_length,typical_length,known5,known3):
    """Do not confuse a fully covered amplicon with an end-to-end homolog.

    The annotated query may be too long: completeness/typical reference length,
    not a requirement to cover 100% of the old annotation, admits corrected trims.
    """
    if reference_coverage<0.80: return False,'local_reference_coverage_below_80pct'
    if typical_length and reference_length<0.65*typical_length: return False,'short_fragment_relative_to_complete_homologs'
    if query_coverage>=0.60: return True,'reciprocal_coverage_pass'
    if known5 and known3 and typical_length and reference_length>=0.80*typical_length:
        return True,'complete_homolog_can_reveal_excess_query_extension'
    return False,'short_query_coverage_local_evidence_only'


def select_diverse(rows,limit=10):
    # A gene-wide shortlist must not let a useful partial 3-prime reference
    # suppress all complete 5-prime references (or vice versa).
    def quality(r):
        return (r['taxonomic']['distance_level'],not r['boundary_eligible'],
                -(r['quality']['known_5']+r['quality']['known_3']),-r['reference_coverage'],
                -r['identity_pct'],-r['query_coverage'])
    candidates=sorted(rows,key=quality)
    selected=[];sequences=set();taxa=set();genera=Counter();sources=Counter()
    def add(row,role):
        tax=row['taxon_id'] or row['organism'];genus=row['taxonomic']['genus'];source=row['source_group']
        if row['reference_sequence_sha256'] in sequences or tax in taxa:return False
        if genera[genus]>=2 or sources[source]>=2:return False
        selected.append(dict(row,selection_role=role));sequences.add(row['reference_sequence_sha256']);taxa.add(tax)
        genera[genus]+=1;sources[source]+=1
        return True
    for r in candidates:
        if r['boundary_eligible']:add(r,'primary')
        if len(selected)>=min(6,limit):break
    for side in ('5','3'):
        existing={r['source_group'] for r in selected if r['boundary_eligible'] and r['quality']['known_'+side] and r['source_group']!='unknown_annotation_origin'}
        for r in candidates:
            if len(existing)>=2 or len(selected)>=limit-2:break
            if not r['boundary_eligible'] or not r['quality']['known_'+side] or r['source_group'] in existing or r['source_group']=='unknown_annotation_origin':continue
            if add(r,'endpoint_'+side):existing.add(r['source_group'])
    local_count=0
    for r in candidates:
        if not r['boundary_eligible'] and local_count<2 and len(selected)<limit:
            if add(r,'local_only'):local_count+=1
    return selected


def endpoint_consensus(observations):
    """Within-source duplicates never create extra independent support."""
    grouped=defaultdict(set);accessions=defaultdict(list)
    for o in observations:
        if not o.get('eligible',False): continue
        if o['source_group']=='unknown_annotation_origin':continue
        grouped[o['source_group']].add(int(o['delta']));accessions[int(o['delta'])].append(o['accession'])
    supports=defaultdict(list);mixed=[]
    for source,values in grouped.items():
        if len(values)==1:supports[next(iter(values))].append(source)
        else:mixed.append(source)
    counts={str(k):len(v) for k,v in supports.items()}
    if not supports:return {'status':'insufficient','delta':None,'source_counts':counts,'mixed_sources':mixed,'reason':'Sem suporte de extremidade elegível; ausência de suporte não confirma o atual'}
    nonzero=[k for k in supports if k!=0]
    if len(supports)>1 or mixed:
        return {'status':'insufficient','delta':None,'source_counts':counts,'mixed_sources':mixed,'reason':'Referências independentes ou a mesma origem editorial discordam sobre o limite'}
    delta=next(iter(supports));n=len(supports[delta])
    if n<2:
        return {'status':'insufficient','delta':None,'source_counts':counts,'mixed_sources':mixed,'reason':'Somente uma origem editorial independente; registros semelhantes não são votos extras'}
    return {'status':'support_keep' if delta==0 else 'support_change','delta':delta,'source_counts':counts,'mixed_sources':mixed,
            'reason':f'{n} origens editoriais concordantes; suporte '+('ao limite atual' if delta==0 else f'ao deslocamento {delta:+d} nt'),
            'accessions':accessions[delta]}


def usable_for_end(row,side):
    # A more distant auxiliary model added to resolve one missing extremity
    # must not override better represented proximal evidence at the other end.
    role=row.get('selection_role','primary')
    return (row['boundary_eligible'] and row['quality']['known_'+side] and
            (not role.startswith('endpoint_') or role=='endpoint_'+side))


def add_structure(endpoint,observations,genome_length):
    current=[x for x in observations if x['delta']==0 and x['identity_compatible']]
    alternatives=[x for x in observations if x['delta']!=0 and x['identity_compatible']]
    endpoint['structure']=observations
    methods={x['predictor'] for x in current}
    if endpoint['status']=='support_change':
        values={x['delta'] for x in observations if x['identity_compatible']}
        if not values or values!={endpoint['delta']}:
            endpoint.update(status='insufficient',delta=None,
                reason='Mudança por homologia sem corroboração estrutural única; não expandir tRNA só para reproduzir referência')
        else:
            endpoint['reason']+='; predição estrutural concordante com a mudança'
        return endpoint
    if len(methods)>=2 and not alternatives:
        conflicting=sum(int(count)>=2 and int(delta)!=0 for delta,count in endpoint['source_counts'].items())>0
        if endpoint['status']=='support_change' or conflicting:
            endpoint.update(status='insufficient',delta=None,reason='Homologia e dois preditores estruturais discordam; não expandir para reproduzir referência')
        elif endpoint['status']=='insufficient':
            endpoint.update(status='support_keep',delta=0,reason='Dois métodos estruturais concordam com o atual; homologia não resolveu/contradiz; suporte estrutural operacional')
    elif alternatives:
        endpoint['structural_alternatives_unresolved']=True
        if endpoint['status']!='support_change':
            endpoint.update(status='insufficient',delta=None,reason='Predições estruturais alternativas não resolvidas; projeções homólogas não substituem a estrutura')
    return endpoint


def union_length(intervals,lo=None,hi=None):
    pairs=[]
    for a,b in intervals:
        if lo is not None:a=max(a,lo);b=min(b,hi)
        if b>a:pairs.append((a,b))
    merged=[]
    for a,b in sorted(pairs):
        if merged and a<=merged[-1][1]:merged[-1][1]=max(b,merged[-1][1])
        else:merged.append([a,b])
    return sum(b-a for a,b in merged)


def terminal_similarity(alignment,side,count=12):
    a,b=str(alignment[0]),str(alignment[1])
    # Count the actual reference terminal residues, including query gaps.
    indices=[i for i,x in enumerate(b) if x!='-']
    chosen=indices[:count] if side=='5' else indices[-count:]
    if not chosen:return 0.0
    return sum(a[i]==b[i] and a[i]!='-' for i in chosen)/len(chosen)


def projected_ends(alignment,ref_length):
    mapping={}
    for t0,t1,q0,q1 in zip(alignment.coordinates[0][:-1],alignment.coordinates[0][1:],alignment.coordinates[1][:-1],alignment.coordinates[1][1:]):
        if t1>t0 and q1>q0:
            for q in [0,ref_length-1]:
                if q0<=q<q1:mapping[q]=int(t0+q-q0)
    return mapping.get(0),mapping.get(ref_length-1)


def expected_anticodons(record,features,stages):
    hits=[]
    if 'structure' in stages:hits+=c.structure_hits(stages['structure'],record)
    if 'arwen' in stages:hits+=c.arwen_hits(stages['arwen'],record)
    expected={}
    for fid,f in features.items():
        if f.type!='tRNA':continue
        anticodons=set()
        for h in hits:
            if c.normalize('tRNA-'+h['aa'])!=c.normalize(c.name(f)):continue
            hl=c.parse_location(h['location'],len(record),record.annotations.get('topology')=='circular')
            if hl.strand==f.location.strand and c.intersection(hl,f.location)>=min(len(hl),len(f))*.6:
                anticodons.add(h['anticodon'].upper().replace('U','T'))
        if len(anticodons)==1:expected[fid]=next(iter(anticodons))
    return expected


def reference_stage(out,record,features,windows,paths,target_taxon='',expected_trna=None):
    expected_trna=expected_trna or {}
    inputs={'windows':windows,'ordered_reference_content_sha256':[c.filehash(p) for p in paths],'target_taxon':target_taxon,
            'version':VERSION,'implementation':c.filehash(__file__),'biopython':Bio.__version__,
            'normalizer_sha256':c.digest(inspect.getsource(c.normalize)),'expected_anticodons':expected_trna,
            'local_nt_scores':[2,-3,-8,-1],'semiglobal_nt_scores':[2,-3,-8,-1],
            'protein_scores':'BLOSUM62, open -11, extend -1'}
    def execute(d):
        refs=c.local_references(paths)
        target_lineage=[]
        if target_taxon:
            target_lineage=next((r.annotations.get('taxonomy',[]) for r,p in refs.values() if r.annotations.get('organism','').split()[0]==target_taxon.split()[0]),[])
        nt=Align.PairwiseAligner(mode='local',match_score=2,mismatch_score=-3,open_gap_score=-8,extend_gap_score=-1)
        sg=Align.PairwiseAligner(mode='global',match_score=2,mismatch_score=-3,open_gap_score=-8,extend_gap_score=-1)
        sg.query_left_gap_score=0;sg.query_right_gap_score=0
        pa=Align.PairwiseAligner(mode='global');pa.substitution_matrix=substitution_matrices.load('BLOSUM62');pa.open_gap_score=-11;pa.extend_gap_score=-1
        ref_features=[];provenance=[]
        for acc,(ref,path) in refs.items():
            source,title=publication_group(ref);tax=taxonomy(ref,target_taxon,target_lineage)
            taxid=next((x.split(':',1)[1] for f in ref.features if f.type=='source' for x in f.qualifiers.get('db_xref',[]) if x.startswith('taxon:')),'')
            provenance.append({'accession':acc,'source':path,'sha256':c.filehash(path),'organism':tax['organism'],
                               'source_group':source,'publication':title,'taxonomic':tax,
                               'retrieval':c.read_json(Path(path).with_suffix('.provenance.json')) if Path(path).with_suffix('.provenance.json').exists() else 'pre-existing local reference; retrieval date not established'})
            for rf in ref.features:
                if rf.type not in ('CDS','rRNA','tRNA'):continue
                try:q=reference_quality(ref,rf)
                except (ValueError,KeyError):continue
                ref_features.append((acc,ref,rf,q,source,title,tax,taxid))
        lengths=defaultdict(list)
        for acc,ref,rf,q,*_ in ref_features:
            if q['known_5'] and q['known_3']:lengths[(rf.type,c.normalize(c.name(rf)))].append(len(rf))
        typical={key:statistics.median(values) for key,values in lengths.items()}
        rows=[];texts=[]
        for fid,f in features.items():
            w=windows[fid];positions=list(f.location)
            left=w['positions'].index(positions[0]);right=w['positions'].index(positions[-1])+1
            cm=c.metrics(record,f)
            for acc,ref,rf,q,source,title,tax,taxid in ref_features:
                if f.type!=rf.type or c.normalize(c.name(f))!=c.normalize(c.name(rf)):continue
                rs=str(rf.extract(ref.seq)).upper()
                if not rs or len(rs)>len(w['sequence'])*2:continue
                local=next(iter(nt.align(w['sequence'],rs)),None)
                if local is None:continue
                a,b=local.aligned
                rcov=union_length(b)/len(rs);qcov=union_length(a,left,right)/len(f)
                compared=sum(int(y-x) for x,y in b)
                identical=sum(w['sequence'][int(x)+j]==rs[int(u)+j] for (x,y),(u,v) in zip(a,b) for j in range(int(y-x)))
                eligible,why=coverage_gate(qcov,rcov,len(rs),typical.get((f.type,c.normalize(c.name(f)))),q['known_5'],q['known_3'])
                if not(q['known_5'] or q['known_3']):eligible=False;why='annotation_does_not_define_either_end_local_only'
                if f.type=='CDS' and q['metrics'].get('code') not in (None,cm['code']):
                    eligible=False;why='reference_code_disagrees_with_query_local_only'
                anti=re.search(r'seq:([ACGTU]{3})',' '.join(rf.qualifiers.get('anticodon',[])),re.IGNORECASE)
                reference_anticodon=anti.group(1).upper().replace('U','T') if anti else None
                if f.type=='tRNA' and reference_anticodon and expected_trna.get(fid) and reference_anticodon!=expected_trna[fid]:
                    eligible=False;why='anticodon_disagrees_with_structural_identity_local_only'
                semi=sg.align(w['sequence'],rs)[0];p5,p3=projected_ends(semi,len(rs))
                s5=terminal_similarity(semi,'5',min(30,len(rs)));s3=terminal_similarity(semi,'3',min(30,len(rs)))
                deltas={}
                if p5 is not None and q['known_5'] and s5>=0.55:deltas['5']=p5-left
                if p3 is not None and q['known_3'] and s3>=0.55:deltas['3']=p3+1-right
                row={'feature_id':fid,'gene':c.name(f),'accession':acc,'organism':tax['organism'],'taxonomic':tax,
                     'taxon_id':taxid,'source_group':source,'publication':title,'quality':q,
                     'reference_location':str(rf.location),'reference_length':len(rs),'reference_sequence_sha256':c.digest(rs.encode()),
                     'reference_sequence':rs,'query_coverage':qcov,'reference_coverage':rcov,'identity_pct':100*identical/compared,
                     'boundary_eligible':eligible,'coverage_reason':why,'end_deltas':deltas,
                     'reference_anticodon':reference_anticodon,'query_expected_anticodon':expected_trna.get(fid),
                     'terminal_nt_identity_5':s5,'terminal_nt_identity_3':s3,'local_reference_unaligned_5':int(b[0][0]),
                     'local_reference_unaligned_3':len(rs)-int(b[-1][1]),
                     'query_window_start':p5,'query_window_end_exclusive':p3+1 if p3 is not None else None}
                if f.type=='CDS' and cm['translation'] and q['metrics']['translation']:
                    protein=pa.align(cm['translation'],q['metrics']['translation'])[0]
                    row['reference_protein']=q['metrics']['translation'];row['protein_score']=float(protein.score)
                    row['protein_terminal_identity_5']=terminal_similarity(protein,'5',12)
                    row['protein_terminal_identity_3']=terminal_similarity(protein,'3',12)
                    row['protein_query_5']=str(protein[0])[:30];row['protein_reference_5']=str(protein[1])[:30]
                    row['protein_query_3']=str(protein[0])[-30:];row['protein_reference_3']=str(protein[1])[-30:]
                if eligible and float(row['identity_pct'])<60:
                    row['boundary_eligible']=False;row['coverage_reason']='low_similarity_local_only'
                rows.append(row)
                texts.append(f'{fid} {c.name(f)} / {acc} {tax["organism"]}\nLOCAL (not an endpoint call):\n{local}\nSEMIGLOBAL (annotated endpoint projection; gated by quality/terminal identity):\n{semi}\n')
        c.write_json(d/'rows.json',rows);c.write_json(d/'references.json',provenance)
        (d/'alignments.txt').write_text('\n'.join(texts))
        c.table(d/'coverage.tsv',[{k:r.get(k,'') for k in ('feature_id','gene','accession','organism','query_coverage','reference_coverage','identity_pct','boundary_eligible','coverage_reason','reference_length','local_reference_unaligned_5','local_reference_unaligned_3')} for r in rows],
            ['feature_id','gene','accession','organism','query_coverage','reference_coverage','identity_pct','boundary_eligible','coverage_reason','reference_length','local_reference_unaligned_5','local_reference_unaligned_3'])
        return ['rows.json','references.json','alignments.txt','coverage.tsv']
    d,reused=c.cached(out,'reference_evidence_v2',inputs,execute)
    return {'status':'complete','directory':str(d),'reused':reused}


def candidate_effects(record,feature,loc,features):
    old=c.metrics(record,feature);new=c.metrics(record,feature,loc)
    effects=[]
    for fid,neighbor in features.items():
        if neighbor is feature:continue
        before=c.intersection(feature.location,neighbor.location);after=c.intersection(loc,neighbor.location)
        if before or after:effects.append({'neighbor':c.name(neighbor),'current_overlap_nt':before,'candidate_overlap_nt':after})
    return {'metrics':new,'length_delta_nt':len(loc)-len(feature),'translation_changed':old.get('translation')!=new.get('translation'),
            'neighbor_effects':effects,'increased_overlap':any(x['candidate_overlap_nt']>x['current_overlap_nt'] for x in effects)}


def terminal_candidates(record,feature,w,features,rows):
    if feature.type!='CDS':return []
    original=list(feature.location);left=w['positions'].index(original[0]);right=w['positions'].index(original[-1])+1
    end_deltas=set(range(-12,13))
    end_deltas.update(r['end_deltas']['3'] for r in rows if r['boundary_eligible'] and '3' in r['end_deltas'] and abs(r['end_deltas']['3'])<=60)
    pa=Align.PairwiseAligner(mode='global');pa.substitution_matrix=substitution_matrices.load('BLOSUM62');pa.open_gap_score=-11;pa.extend_gap_score=-1
    candidates=[]
    for delta in sorted(end_deltas):
        end=right+delta
        if not left<end<=len(w['positions']):continue
        loc=c.from_positions(w['positions'][left:end],feature.location.strand,len(record));effect=candidate_effects(record,feature,loc,features)
        m=effect['metrics']
        if m['internal_stops'] or m['ambiguous_bases'] or m['stop_status']=='absent':continue
        groups=defaultdict(list);source_accessions=defaultdict(list)
        for row in rows:
            quality=row['quality'];rp=row.get('reference_protein','')
            if not usable_for_end(row,'3') or not rp:continue
            # Evaluate coding C-terminus separately from the terminal T/TA/complete stop.
            alignment=pa.align(m['translation'][-30:],rp[-30:])[0]
            sim=terminal_similarity(alignment,'3',12)
            if sim<0.65:continue
            same_kind=(m['stop_status']==quality['metrics']['stop_status'])
            groups[row['source_group']].append(float(alignment.score)+(4 if same_kind else 0))
            source_accessions[row['source_group']].append(row['accession'])
        scores={g:statistics.mean(v) for g,v in groups.items()}
        candidates.append(dict(effect,location=c.location_text(loc),delta_3_nt=delta,
            stop_kind=m['stop_status'],source_scores=scores,source_accessions=dict(source_accessions),
            independent_source_count=len([g for g in scores if g!='unknown_annotation_origin']),tail=w['sequence'][end-(m['coding_length']%3):end] if m['coding_length']%3 else '',
            status='candidate_not_approval'))
    return candidates


def choose_terminal(candidates,current_stop):
    # Each editorial group ranks candidates once; equal-scoring alternatives stay ambiguous.
    sources=set(g for x in candidates for g in x['source_scores'] if g!='unknown_annotation_origin');winners=defaultdict(set)
    for source in sources:
        scored=[x for x in candidates if source in x['source_scores']]
        best=max((x['source_scores'][source] for x in scored),default=float('-inf'))
        for x in scored:
            if abs(x['source_scores'][source]-best)<1e-6:winners[x['location']].add(source)
    eligible=[x for x in candidates if len(winners[x['location']])>=2 and not x['increased_overlap']]
    if not eligible:return None,'T/TA/stop e conservação não resolvem uma alternativa com duas origens editoriais e contexto compatível'
    # Do not pick an arbitrary T over TA with identical protein and independent support.
    if len(eligible)!=1:return None,'Múltiplos términos completos/T/TA empatam entre origens; permanece inconclusivo'
    selected=eligible[0]
    opposing=[g for g in sources if selected['location'] not in {loc for loc,gs in winners.items() if g in gs}]
    if opposing:return None,'Fontes editoriais discordam sobre a melhor alternativa terminal'
    return selected,'Conservação C-terminal, modelo de stop explícito e duas origens editoriais concordam; não é busca da próxima parada'


def start_candidates(record,feature,w,features,rows):
    if feature.type!='CDS':return []
    original=list(feature.location);left=w['positions'].index(original[0]);right=w['positions'].index(original[-1])+1
    deltas=set(range(-60,61))
    deltas.update(r['end_deltas']['5'] for r in rows if r['boundary_eligible'] and '5' in r['end_deltas'])
    pa=Align.PairwiseAligner(mode='global');pa.substitution_matrix=substitution_matrices.load('BLOSUM62');pa.open_gap_score=-11;pa.extend_gap_score=-1
    candidates=[]
    for delta in sorted(deltas):
        start=left+delta
        if not 0<=start<right:continue
        loc=c.from_positions(w['positions'][start:right],feature.location.strand,len(record));effect=candidate_effects(record,feature,loc,features)
        m=effect['metrics']
        if not m['valid_start'] or m['internal_stops'] or m['ambiguous_bases']:continue
        groups=defaultdict(list)
        for row in rows:
            rp=row.get('reference_protein','')
            if not usable_for_end(row,'5') or not rp:continue
            alignment=pa.align(m['translation'][:30],rp[:30])[0]
            if terminal_similarity(alignment,'5',12)<0.55:continue
            groups[row['source_group']].append(float(alignment.score))
        scores={g:statistics.mean(v) for g,v in groups.items()}
        candidates.append(dict(effect,location=c.location_text(loc),delta_5_nt=delta,start_codon=m['start_codon'],
            source_scores=scores,independent_source_count=sum(g!='unknown_annotation_origin' for g in scores),
            status='candidate_not_approval'))
    return candidates


def evaluate_cases(record,features,windows,rows,structures,overlap_rows,target_taxon='',protein_hits=None):
    protein_hits=protein_hits or []
    cases=[]
    for fid,f in features.items():
        w=windows[fid];current=c.metrics(record,f);loc=c.location_text(f.location)
        allrows=[r for r in rows if r['feature_id']==fid];matches=select_diverse(allrows)
        endpoints={}
        for end in ('5','3'):
            obs=[{'accession':r['accession'],'source_group':r['source_group'],'genus':r['taxonomic']['genus'],
                  'delta':r['end_deltas'][end],'eligible':usable_for_end(r,end),
                  'query_coverage':r['query_coverage'],'reference_coverage':r['reference_coverage']}
                 for r in matches if end in r['end_deltas']]
            e=endpoint_consensus(obs);e['observations']=obs;e['reference_delta_votes']=dict(Counter(o['delta'] for o in obs if o['eligible']))
            e['accessions']=[o['accession'] for o in obs if o['eligible']]
            e['protein_hsps']=[h for h in protein_hits if h['feature_id']==fid and h['frame_consistent'] and
                              h['gene_title_compatible'] and h['reference_'+end+'_aligned']]
            endpoints[end]=e
        struct=[]
        original=list(f.location)
        if f.type=='tRNA':
            for hit in structures:
                hl=c.parse_location(hit['location'],len(record),record.annotations.get('topology')=='circular')
                if hl.strand==f.location.strand and c.intersection(hl,f.location)>=min(len(hl),len(f))*0.6:
                    h=dict(hit,identity_compatible=c.normalize('tRNA-'+hit['aa'])==c.normalize(c.name(f)));struct.append(h)
            for end,idx in [('5',0),('3',-1)]:
                sobs=[]
                for h in struct:
                    hp=list(c.parse_location(h['location'],len(record),record.annotations.get('topology')=='circular'))
                    delta=((hp[idx]-original[idx])*f.location.strand+len(record)//2)%len(record)-len(record)//2
                    sobs.append(dict(h,delta=delta))
                add_structure(endpoints[end],sobs,len(record))
        related=[x for x in overlap_rows if fid in (x['feature_a'],x['feature_b'])]
        flags=['overlap_requires_context'] if related else []
        candidates=terminal_candidates(record,f,w,features,matches)
        starts=start_candidates(record,f,w,features,matches)
        if f.type=='CDS':
            if current['stop_status']=='absent':flags.append('no_stop_represented_in_current_boundary')
            if current['internal_stops']:flags.append('internal_stop_outside_boundary_scope')
            if not current['valid_start']:flags.append('invalid_start')
            # Infer sequence support first; a new overlap is a joint-context question,
            # not evidence that the upstream homologous start does not exist.
            initial,initial_reason=choose_terminal([dict(a,increased_overlap=False) for a in starts],None)
            if initial:
                endpoints['5'].update(status='support_keep' if initial['delta_5_nt']==0 else 'support_change',delta=initial['delta_5_nt'],
                    reason='Início permitido e conservação N-terminal ranqueados em duas origens; ATG não recebe preferência automática sobre outros inícios permitidos',
                    model_source_groups=[g for g in initial['source_scores'] if g!='unknown_annotation_origin'],
                    candidate_location=initial['location'])
            elif endpoints['5']['status'] in ('support_change','support_keep'):
                endpoints['5'].update(status='insufficient',delta=None,
                    reason='Projeção de início, inclusive a atual, não corroborada de modo único pelo alinhamento proteico N-terminal: '+initial_reason)
            terminal,why=choose_terminal(candidates,current['stop_status'])
            if terminal:
                endpoints['3'].update(status='support_keep' if terminal['delta_3_nt']==0 else 'support_change',delta=terminal['delta_3_nt'],
                                      reason=why,terminal_model=terminal['stop_kind'],candidate_location=terminal['location'],
                                      model_source_groups=[g for g in terminal['source_scores'] if g!='unknown_annotation_origin'])
            elif endpoints['3']['status']=='support_change' or current['stop_status']=='absent':
                endpoints['3'].update(status='insufficient',delta=None,reason=why)
            # A proposed start requires annotation/coverage, translation and an independent source consensus.
            if endpoints['5']['status']=='support_change':
                delta=endpoints['5']['delta'];left=w['positions'].index(original[0]);right=w['positions'].index(original[-1])+1
                start=left+delta
                if not 0<=start<right:
                    endpoints['5'].update(status='insufficient',delta=None,reason='Início projetado fora da janela')
                else:
                    candidate=c.from_positions(w['positions'][start:right],f.location.strand,len(record));m=c.metrics(record,f,candidate)
                    if not m['valid_start'] or m['internal_stops']:
                        endpoints['5'].update(status='insufficient',delta=None,reason='Projeção por homologia falha em códon de início/quadro; não forçar extensão')
        case={'genome':record.id,'feature_id':fid,'gene':c.name(f),'type':f.type,'strand':'+' if f.location.strand==1 else '-',
              'current_location':loc,'metrics':current,'flags':flags,'evidence_5':endpoints['5'],'evidence_3':endpoints['3'],
              'selected_references':matches,'all_reference_count':len(allrows),'structure_hits':struct,'terminal_alternatives':candidates,
              'start_alternatives':starts,
              'protein_hit_count':sum(h['feature_id']==fid for h in protein_hits),
              'proposed_location':'','confidence':'insufficient','neighbors_overlapping':related,
              'reason':'Uma ou ambas as extremidades continuam inconclusivas','category':'inconclusive'}
        if all(e['status']=='support_keep' for e in endpoints.values()):
            case.update(category='supported_current',confidence='moderate',reason='Suporte positivo operacional a ambos os limites atuais; não validação experimental')
        elif all(e['status'] in ('support_keep','support_change') for e in endpoints.values()) and any(e['status']=='support_change' for e in endpoints.values()):
            left=w['positions'].index(original[0])+endpoints['5']['delta'];right=w['positions'].index(original[-1])+1+endpoints['3']['delta']
            if 0<=left<right<=len(w['positions']):
                proposed=c.from_positions(w['positions'][left:right],f.location.strand,len(record));effect=candidate_effects(record,f,proposed,features)
                valid=effect['metrics']
                biologically_valid=f.type!='CDS' or (valid['valid_start'] and not valid['internal_stops'] and
                    valid['stop_status']!='absent' and not valid['ambiguous_bases'])
                if not effect['increased_overlap'] and biologically_valid:
                    case.update(category='proposed_change',confidence='moderate',proposed_location=c.location_text(proposed),
                         proposed_metrics=effect['metrics'],proposal_effects=effect,delta_5_nt=endpoints['5']['delta'],delta_3_nt=endpoints['3']['delta'],
                         reason='Suporte por extremidade para mudança, com validação de sequência e vizinhança',
                         proposal_support=sorted({o['accession'] for e in endpoints.values() for o in e['observations'] if o['eligible']}))
                else:
                    case['supported_alternative']=c.location_text(proposed)
                    case['reason']='Alternativa por extremidade não formalizada: '+('cria/aumenta sobreposição; requer revisão conjunta' if effect['increased_overlap'] else 'falha na validação biológica da CDS combinada')
                    case['alternative_effects']=effect
        cases.append(case)
    # Couple CDS proposals to both current and structural alternatives of neighboring tRNAs.
    for case in cases:
        if not case['proposed_location']:continue
        f=features[case['feature_id']];proposed=c.parse_location(case['proposed_location'],len(record),record.annotations.get('topology')=='circular',f.location.strand)
        conflicts=[]
        for neighbor in cases:
            if neighbor['type']!='tRNA':continue
            nf=features[neighbor['feature_id']]
            neighbor_alternatives=list(neighbor['structure_hits'])
            nw=windows[neighbor['feature_id']];npos=list(nf.location)
            for end in ('5','3'):
                for value,count in neighbor['evidence_'+end]['source_counts'].items():
                    delta=int(value)
                    if delta==0 or count<2:continue
                    left=nw['positions'].index(npos[0])+(delta if end=='5' else 0)
                    right=nw['positions'].index(npos[-1])+1+(delta if end=='3' else 0)
                    if 0<=left<right<=len(nw['positions']):
                        hl=c.from_positions(nw['positions'][left:right],nf.location.strand,len(record))
                        neighbor_alternatives.append({'location':c.location_text(hl),'identity_compatible':True,
                            'predictor':f'homology {count} editorial groups; structural disagreement unresolved'})
            for h in neighbor_alternatives:
                if not h['identity_compatible']:continue
                hl=c.parse_location(h['location'],len(record),record.annotations.get('topology')=='circular',nf.location.strand)
                if c.intersection(proposed,hl)>c.intersection(f.location,hl) and neighbor['category']=='inconclusive':
                    conflicts.append({'neighbor':neighbor['gene'],'alternative':h['location'],'predictor':h['predictor']})
        if conflicts:
            case['supported_alternative']=case['proposed_location'];case['proposed_location']=''
            case.update(category='inconclusive',confidence='insufficient',joint_conflicts=conflicts,
                        reason='Mudança condicionada a limites de tRNA ainda ambíguos; não formalizada como proposta')
    return cases


def joint_alternatives(record,cases,features,windows):
    results=[]
    for case in cases:
        if case['type']!='CDS':continue
        f=features[case['feature_id']];last=list(f.location)[-1]
        alternatives=[{'location':case['current_location'],'origin':'current','source_count':0}]
        alternatives += [{'location':x['location'],'origin':x['stop_kind'],'source_count':x['independent_source_count']}
                         for x in sorted(case['terminal_alternatives'],key=lambda x:(-x['independent_source_count'],abs(x['delta_3_nt'])))[:6]]
        seen=set();alternatives=[a for a in alternatives if not(a['location'] in seen or seen.add(a['location']))]
        for neighbor in cases:
            if neighbor['type']!='tRNA':continue
            nf=features[neighbor['feature_id']]
            if nf.location.strand!=f.location.strand:continue
            distance=((list(nf.location)[0]-last)*f.location.strand+len(record)//2)%len(record)-len(record)//2
            if not -30<=distance<=30:continue
            rn=[{'location':neighbor['current_location'],'origin':'current'}]
            rn += [{'location':h['location'],'origin':h['predictor']} for h in neighbor['structure_hits'] if h['identity_compatible']]
            for ref in neighbor['selected_references']:
                if not ref['boundary_eligible'] or not ref['end_deltas']:continue
                nw=windows[neighbor['feature_id']];pos=list(nf.location)
                left=nw['positions'].index(pos[0])+ref['end_deltas'].get('5',0)
                right=nw['positions'].index(pos[-1])+1+ref['end_deltas'].get('3',0)
                if 0<=left<right<=len(nw['positions']):
                    hl=c.from_positions(nw['positions'][left:right],nf.location.strand,len(record))
                    rn.append({'location':c.location_text(hl),'origin':'homology '+ref['accession']+'; not a structural approval'})
            rseen=set();rn=[a for a in rn if not((a['location'],a['origin']) in rseen or rseen.add((a['location'],a['origin'])))]
            for a in alternatives:
                al=c.parse_location(a['location'],len(record),record.annotations.get('topology')=='circular',f.location.strand)
                for b in rn:
                    bl=c.parse_location(b['location'],len(record),record.annotations.get('topology')=='circular',nf.location.strand)
                    overlap=c.intersection(al,bl);gap=((list(bl)[0]-list(al)[-1])*f.location.strand-1)%len(record) if not overlap else -overlap
                    other=[]
                    for third in cases:
                        if third['feature_id'] in (case['feature_id'],neighbor['feature_id']):continue
                        n=c.intersection(bl,features[third['feature_id']].location)
                        if n:other.append(third['gene']+':'+str(n))
                    results.append({'cds':case['gene'],'cds_feature_id':case['feature_id'],
                        'trna_feature_id':neighbor['feature_id'],'cds_location':a['location'],'cds_model':a['origin'],
                        'cds_independent_source_count':a['source_count'],'trna':neighbor['gene'],'trna_location':b['location'],
                        'trna_model':b['origin'],'overlap_nt':overlap,'gap_nt':gap,'trna_overlaps_other_genes':';'.join(other),
                        'interpretation':'new/increased overlap requires review' if overlap>c.intersection(f.location,nf.location) else 'existing overlap; not automatically an error' if overlap else 'nonoverlapping',
                        'decision':'hypothesis_only_not_approval'})
    return results


def compare_previous(out,cases,previous):
    if not previous:return []
    previous=Path(previous).resolve()
    old={x['feature_id']:x for x in c.read_json(previous/'cases.json')};rows=[]
    for case in cases:
        prior=old.get(case['feature_id'],{});a=prior.get('proposed_location','');b=case['proposed_location']
        change='maintained' if a and a==b else 'withdrawn' if a and not b else 'added' if b and not a else 'revised' if a and b else 'no_coordinate_proposal'
        rows.append({'gene':case['gene'],'feature_id':case['feature_id'],'previous_proposal':a,'new_proposal':b,'comparison':change,
            'new_category':case['category'],'reason':case['reason'],
            'five_prime_reason':case['evidence_5']['reason'],'three_prime_reason':case['evidence_3']['reason']})
    c.table(out/'comparison_previous.tsv',rows)
    return rows


def write_report(out,manifest,cases,overlaps,dependencies,record,windows,features,previous=None):
    joints=joint_alternatives(record,cases,features,windows)
    c.table(out/'joint_alternatives.tsv',joints,['cds','cds_feature_id','cds_location','cds_model','cds_independent_source_count','trna','trna_feature_id','trna_location','trna_model','overlap_nt','gap_nt','trna_overlaps_other_genes','interpretation','decision'])
    changes=compare_previous(out,cases,previous)
    counts=Counter(x['category'] for x in cases)
    summary=[]
    for case in cases:
        summary.append({'genome':case['genome'],'feature_id':case['feature_id'],'gene':case['gene'],'strand':case['strand'],
            'current_location':case['current_location'],'category':case['category'],'proposed_location':case['proposed_location'],
            'status_5':case['evidence_5']['status'],'reason_5':case['evidence_5']['reason'],
            'status_3':case['evidence_3']['status'],'reason_3':case['evidence_3']['reason'],
            'confidence':case['confidence'],'reason':case['reason']})
    c.table(out/'classification.tsv',summary)
    selection=[]
    for case in cases:
        for r in case['selected_references']:
            selection.append({'feature_id':case['feature_id'],'gene':case['gene'],'accession':r['accession'],'organism':r['organism'],
                'taxonomic_distance':r['taxonomic']['taxonomic_distance'],'source_group':r['source_group'],'publication':r['publication'],
                'query_coverage':r['query_coverage'],'reference_coverage':r['reference_coverage'],
                'reference_5_known':r['quality']['known_5'],'reference_3_known':r['quality']['known_3'],
                'boundary_eligible':r['boundary_eligible'],'coverage_reason':r['coverage_reason'],
                'selection_role':r.get('selection_role','primary'),
                'eligible_5':usable_for_end(r,'5'),'eligible_3':usable_for_end(r,'3'),
                'flags':';'.join(r['quality']['flags']),'end_deltas':str(r['end_deltas'])})
    c.table(out/'selected_references.tsv',selection,['feature_id','gene','accession','organism','taxonomic_distance','source_group','publication','query_coverage','reference_coverage','reference_5_known','reference_3_known','boundary_eligible','coverage_reason','selection_role','eligible_5','eligible_3','flags','end_deltas'])
    text=['# Curadoria de limites — análise v2', '',
        f'Registro `{record.id}`, {len(record)} bases. Análise `{manifest["analysis_id"]}`. Originais preservados; nenhuma correção aplicada.',
        '**Coordenadas 1-based inclusivas**, fita explícita; join representa passagem pela origem. Todos os genes já anotados foram avaliados, com flancos. Todas as decisões começam pending.', '',
        '## Resultado automático e critérios','',
        f'{len(cases)} genes: {counts["supported_current"]} com suporte operacional aos limites atuais, {counts["proposed_change"]} com alteração proposta, {counts["inconclusive"]} inconclusivos em pelo menos uma extremidade.',
        '`support_keep` exige evidência positiva: concordância de duas origens editoriais nas projeções/terminais, ou concordância de dois preditores estruturais sem alternativa estrutural conflitante. `support_change` requer suporte específico ao deslocamento, não mera presença de homologia. `insufficient` não significa suporte para manter.',
        'Confiança moderada é operacional; não há confiança alta/validação experimental neste fluxo. Registros da mesma publicação são agrupados, não votos independentes. Origem editorial desconhecida é mantida como contexto, mas não acrescenta voto independente. Gênero/taxon e sequências idênticas também limitam redundância.', '',
        '## Descoberta e retomada','']
    for key,stage in manifest['stages'].items():
        text.append(f'- {key}: **{stage["status"]}**; reúso={stage.get("reused",False)}. {stage.get("scope","")} {stage.get("reason","")}')
    discovery=manifest['stages'].get('core_nt',{})
    if discovery.get('mode')=='full-taxonomic':
        text += ['',f'Busca dirigida no alias completo: {discovery.get("available_volume_count",len(discovery.get("volumes",[])))} volumes ativos solicitados; status {discovery["status"]}. Descendentes do grupo taxonômico foram enumerados explicitamente e filtrados durante a busca com -taxidlist. Parâmetros e restrições em discovery.json. Busca limitada por sensibilidade e teto de hits; não é exaustiva. Resultados interrompidos não são usados como completos.']
    elif 'sampled_volume_count' in discovery:
        text += ['',f'Amostragem estratificada: {discovery["sampled_volume_count"]} de {discovery["available_volume_count"]} volumes; {discovery["hit_count"]} HSPs brutos. Não é busca exaustiva. Sem lista prévia de acessos; Amphibia é filtrado após a busca. O limite por volume e os hits máximos limitam custo e sensibilidade. Volumes interrompidos ficam pendentes e seus resultados não entram como concluídos.',
                 'Parâmetros completos e volumes em discovery.json; cada volume tem comando, logs e cache próprio. Anotações recuperadas em reference_retrieval.tsv e referências em cache/reference_evidence_v2/references.json. Referências locais anteriores complementam a descoberta, sem restringi-la.']
    text += ['', 'Coberturas da consulta (apenas a feature atual, excluindo flancos) e referência são registradas separadamente. Fragmentos curtos relativos a homólogos completos ficam como evidência local. Uma referência completa de tamanho típico pode sustentar um candidato menor mesmo quando a cobertura da anotação atual é baixa; a própria anotação pode estar estendida.',
        'Projeções vêm de alinhamento semiglobal da referência anotada contra janela com flancos, controladas por qualidade do extremo e identidade terminal. O fim de um HSP local nunca define sozinho um limite. Posições imprecisas, início ausente e parada ausente bloqueiam suporte à respectiva extremidade, sem apagar a evidência local do restante.',
        'Para CDS, T/TA são avaliados explicitamente, sem acrescentar bases à montagem: quadro, códon inicial, paradas internas, conservação C-terminal e relação com vizinhos. Cada origem editorial ranqueia alternativas uma vez; os scores terminais usam BLOSUM62 (gap -11/-1), com bônus heurístico de 4 por tipo de parada compatível. Inícios permitidos nos flancos também são comparados por conservação N-terminal (sem preferência automática por ATG). Empates, oposição entre fontes e novos conflitos impedem proposta.', '',
        '## Comparação com o piloto anterior','', '| Gene | Proposta anterior | Proposta nova | Resultado | Razão |', '|---|---|---|---|---|']
    for row in changes:
        if row['comparison']!='no_coordinate_proposal':text.append(f'| {row["gene"]} | {row["previous_proposal"] or "—"} | {row["new_proposal"] or "—"} | {row["comparison"]} | {row["reason"]}; {row["five_prime_reason"]}; {row["three_prime_reason"]} |')
    text += ['', '## Classificação dos genes','', '| Gene | Atual | Categoria | Evidência 5′ | Evidência 3′ | Proposta |', '|---|---|---|---|---|---|']
    for case in cases:
        text.append(f'| {case["gene"]} | {case["current_location"]} | {case["category"]} | {case["evidence_5"]["status"]} | {case["evidence_3"]["status"]} | {case["proposed_location"] or "—"} |')
    text += ['', '## Sobreposições atuais','', '| Genes | Localizações | Bases |', '|---|---|---:|']
    for x in overlaps:text.append(f'| {x["gene_a"]} / {x["gene_b"]} | {x["location_a"]} / {x["location_b"]} | {x["overlap_nt"]} |')
    text += ['', 'Sobreposição não é erro por definição. Relações atuais estão em dependencies.tsv; combinações de limites de CDS/tRNA em joint_alternatives.tsv.', '', '## Evidência por gene','']
    for case in cases:
        fid=case['feature_id'];w=windows[fid];f=features[fid];pos=list(f.location)
        start=w['positions'].index(pos[0]);end=w['positions'].index(pos[-1])+1
        text += [f'### {case["gene"]} ({fid})','',
            f'Atual `{case["current_location"]}`, fita {case["strand"]}; categoria **{case["category"]}**; confiança {case["confidence"]}. {case["reason"]}.']
        for side in ('5','3'):
            e=case['evidence_'+side]
            text += [f'- {side}′: **{e["status"]}**. {e["reason"]}. Grupos editoriais por projeção nt: {e["source_counts"]}; origens internamente discordantes: {e["mixed_sources"]}; origens no modelo terminal/proteico: {e.get("model_source_groups",[])}.']
            if e['protein_hsps']:
                text += [f'- BLASTx suplementar {side}′: '+', '.join(h['accession'] for h in e['protein_hsps'])+
                         '. HSP local com gene/fase compatíveis e extremidade do sujeito alinhada; não prova processamento nem conta como novo voto editorial. Detalhes em protein_hits.tsv.']
        text += ['', 'Janela 5′ em orientação biológica (flanco | início atual):','```text',
                 w['sequence'][max(0,start-20):start]+' | '+w['sequence'][start:start+40],
                 '```', 'Janela 3′ em orientação biológica (fim atual | flanco):','```text',
                 w['sequence'][max(0,end-40):end]+' | '+w['sequence'][end:end+20],'```','',
                 '| Referência | Organismo / distância | Consulta coberta | Referência coberta | Extremos conhecidos 5′/3′ | Uso | Origem editorial |',
                 '|---|---|---:|---:|---|---|---|']
        for r in case['selected_references']:
            text.append(f'| {r["accession"]} | {r["organism"]}: {r["taxonomic"]["taxonomic_distance"]} | {100*r["query_coverage"]:.1f}% | {100*r["reference_coverage"]:.1f}% | {r["quality"]["known_5"]}/{r["quality"]["known_3"]} | {r.get("selection_role","primary")}: elegível 5′={usable_for_end(r,"5")}, 3′={usable_for_end(r,"3")}; {r["coverage_reason"]} | {r["source_group"]} |')
        if case['type']=='CDS':
            m=case['metrics']
            text += ['',f'Tradução atual: tabela {m["code"]}, início {m["start_codon"]}, {m["length_aa"]} aa, término {m["stop_status"]}, {m["internal_stops"]} paradas internas.',
                     '', '| Alternativa 5′ | Deslocamento | Início | aa | Origens com conservação N-terminal | Contexto |', '|---|---:|---|---:|---:|---|']
            for a in case['start_alternatives']:
                if a['independent_source_count']<2:continue
                text.append(f'| {a["location"]} | {a["delta_5_nt"]:+d} | {a["start_codon"]} | {a["metrics"]["length_aa"]} | {a["independent_source_count"]} | {"cria/aumenta sobreposição" if a["increased_overlap"] else "não aumenta sobreposição"} |')
            text += [
                     '', '| Alternativa 3′ | Deslocamento | Tipo | aa | Origens com conservação | Efeito nos vizinhos |', '|---|---:|---|---:|---:|---|']
            for a in case['terminal_alternatives']:
                effects='; '.join(f'{x["neighbor"]}: {x["current_overlap_nt"]}→{x["candidate_overlap_nt"]} bases' for x in a['neighbor_effects']) or 'sem sobreposição'
                text.append(f'| {a["location"]} | {a["delta_3_nt"]:+d} | {a["stop_kind"]} | {a["metrics"]["length_aa"]} | {a["independent_source_count"]} | {effects} |')
            for r in case['selected_references']:
                if 'reference_protein' in r:
                    text += ['',f'Proteína atual / {r["accession"]}: extremidades globais (projeção é hipótese controlada, não prova por alinhamento forçado).',
                        '```text','079 5′ '+r['protein_query_5'],'REF 5′ '+r['protein_reference_5'],
                        '079 3′ '+r['protein_query_3'],'REF 3′ '+r['protein_reference_3'],'```',
                        'Nota terminal: '+(r['quality']['stop_note'] or 'não disponível')+'.']
        if case['structure_hits']:
            text += ['', 'Estrutura/predição: '+('; '.join(f'{h["predictor"]} {h["location"]}, {h["aa"]}/{h["anticodon"]}, score {h["score"]}' for h in case['structure_hits']))+'. Métodos não são réplicas biológicas independentes.']
        if case.get('supported_alternative'):text += ['',f'Alternativa apoiada por extremidade, mas não formalizada: `{case["supported_alternative"]}`. {case.get("joint_conflicts",case.get("alternative_effects",{}))}']
        if case['proposed_location']:
            effect=case['proposal_effects'];m=effect['metrics']
            text += ['',f'**Proposta pendente:** `{case["proposed_location"]}`; Δ5′ {case["delta_5_nt"]:+d}, Δ3′ {case["delta_3_nt"]:+d} nt; Δcomprimento {effect["length_delta_nt"]:+d} nt; tradução alterada={effect["translation_changed"]}; {m.get("length_aa","—")} aa. Vizinhos: {effect["neighbor_effects"]}.']
        text.append('')
    text += ['## Combinações COX3/Gly e ND3/Arg','',
             '| CDS | Limite CDS | tRNA | Limite tRNA | Modelo tRNA | Sobreposição | Intervalo | Outros conflitos do tRNA |',
             '|---|---|---|---|---|---:|---:|---|']
    for row in joints:
        if row['cds'] in ('COX3','ND3'):
            text.append(f'| {row["cds"]} | {row["cds_location"]} | {row["trna"]} | {row["trna_location"]} | {row["trna_model"]} | {row["overlap_nt"]} | {row["gap_nt"]} | {row["trna_overlaps_other_genes"] or "—"} |')
    text += ['', '## Limitações e próximos passos','',
        'Nem a busca completa garante todos os homólogos mais próximos: teto de referências recuperadas, sensibilidade e limite de hits são restrições explícitas. O modo rápido amostra volumes e é incompleto. Um registro não recuperado não representa ausência de gene. Referências novas sem anotação recuperada permanecem apenas evidência de homologia local.',
        'Discordâncias de origem editorial, cobertura parcial, posições imprecisas, início não canônico e alternativas de tRNA mantêm casos inconclusivos. A etapa clustered_nr é separada/retomável e permanece pendente quando solicitada; não é inspecionada em modo --protein-pending.',
        'Antes de aplicar, revisar propostas/alternativas e validar o conjunto aprovado. O relatório, classification.tsv e approvals.tsv não autorizam alterações. Nenhuma montagem, gene ausente ou sequência foi procurada/reparada.']
    (out/'report.md').write_text('\n'.join(text)+'\n')
