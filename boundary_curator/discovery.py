"""Taxonomically directed discovery; sampling is an explicit incomplete quick mode."""
import concurrent.futures
import copy
import csv
import io
import re
import subprocess
import shutil
import time
from datetime import datetime,timezone
from pathlib import Path
from Bio import SeqIO
from . import cli as c

FIELDS='qseqid saccver staxids pident length qlen slen qstart qend sstart send evalue bitscore stitle qseq sseq'.split()


def sample_volumes(database,count):
    lines=database.get('info','').split('Volumes:')[-1].splitlines()
    volumes=[line.strip() for line in lines if line.strip()]
    if not volumes: volumes=[database['prefix']]
    count=min(count,len(volumes))
    return [volumes[round(i*(len(volumes)-1)/(count-1))] for i in range(count)] if count>1 else [volumes[len(volumes)//2]]


def discover_quick(out,windows,database,tools,threads,volume_count=8,timeout=150,workers=2,retry_pending=False):
    if database['status']!='ready': return {'status':'pending','reason':'core_nt indisponível'}
    volumes=sample_volumes(database,volume_count)
    common={'windows':windows,'database_identity':database['identity'],'tool':tools['blastn'],
            'task':'megablast','word_size':20,'evalue':'1e-8','max_target_seqs':80,'max_hsps':2,
            'dust':'no','soft_masking':'false','volume_timeout_seconds':timeout,'threads':max(1,threads//workers),
            'taxonomic_filter':'post-search, not a preselected accession panel','outfmt':FIELDS,'version':1}
    def one(volume):
        stage='discovery_'+Path(volume).name.replace('.','_')
        stage_dir=out/'cache'/stage
        pending=stage_dir/'pending.json';key=c.digest(dict(common,volume=volume))
        if pending.exists() and not retry_pending and c.read_json(pending).get('key')==key:
            return {'volume':volume,'status':'pending','reason':c.read_json(pending)['reason'],
                    'retry':'Use --discovery-retry-pending; completed volumes remain cached'}
        def execute(d):
            (d/'windows.fa').write_text(''.join(f'>{fid}\n{w["sequence"]}\n' for fid,w in windows.items()))
            cmd=['blastn','-task','megablast','-word_size','20','-query',str(d/'windows.fa'),'-db',volume,
                 '-evalue','1e-8','-max_target_seqs','80','-max_hsps','2','-dust','no','-soft_masking','false',
                 '-num_threads',str(common['threads']),'-outfmt','6 '+' '.join(FIELDS),'-out',str(d/'hits.tsv')]
            c.write_json(d/'blastn.command.json',cmd)
            with (d/'stderr.txt').open('w') as err,(d/'stdout.txt').open('w') as stdout:
                process=subprocess.Popen(cmd,stdout=stdout,stderr=err)
                try: code=process.wait(timeout=timeout)
                except subprocess.TimeoutExpired:
                    process.terminate()
                    try: process.wait(timeout=5)
                    except subprocess.TimeoutExpired: process.kill();process.wait()
                    raise TimeoutError(f'{volume}: excedeu {timeout}s; resultados incompletos não usados')
            if code: raise subprocess.CalledProcessError(code,cmd)
            return ['windows.fa','hits.tsv','blastn.command.json','stderr.txt','stdout.txt']
        try:
            d,reused=c.cached(out,stage,dict(common,volume=volume),execute)
            return {'volume':volume,'status':'complete','directory':str(d),'reused':reused}
        except (TimeoutError,OSError,subprocess.CalledProcessError) as exc:
            c.write_json(pending,{'key':key,'reason':str(exc)})
            return {'volume':volume,'status':'pending','reason':str(exc)}
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as executor:
        results=list(executor.map(one,volumes))
    rows=[]
    for result in results:
        if result['status']!='complete': continue
        with (Path(result['directory'])/'hits.tsv').open() as h:
            for values in csv.reader(h,delimiter='\t'):
                if len(values)!=len(FIELDS): continue
                row=dict(zip(FIELDS,values)); row['volume']=result['volume']; rows.append(row)
    c.table(out/'discovery_hits.tsv',rows,FIELDS+['volume'])
    def merge(d):
        with (d/'hits.tsv').open('w',newline='') as h:
            csv.writer(h,delimiter='\t').writerows([[r[f] for f in FIELDS] for r in rows])
        return ['hits.tsv']
    merged,reused=c.cached(out,'discovery_merged',{'parameters':common,'completed':[
        {'volume':r['volume'],'raw_sha256':c.filehash(Path(r['directory'])/'hits.tsv')} for r in results if r['status']=='complete']},merge)
    status={'status':'complete' if all(r['status']=='complete' for r in results) else 'partial',
            'scope':'Stratified sample of core_nt volumes; no accession panel; not exhaustive',
            'volumes':results,'parameters':{k:v for k,v in common.items() if k!='windows'},
            'query_sha256':c.digest(windows),'hit_count':len(rows),
            'sampled_volume_count':len(volumes),'available_volume_count':len(database['info'].split('Volumes:')[-1].split()),
            'directory':str(merged),'reused':reused}
    c.write_json(out/'discovery.json',status)
    return status


def plan_annotations(out,windows,taxid_list,max_records=48):
    allowed=set(Path(taxid_list).read_text().split()) if taxid_list else None
    hits=list(csv.DictReader((out/'discovery_hits.tsv').open(),delimiter='\t'))
    queues={}; retained=[]
    for fid,w in windows.items():
        relevant=[]
        for h in hits:
            if h['qseqid']!=fid: continue
            taxa=set(h['staxids'].split(';'))
            if allowed is not None and not taxa.intersection(allowed): continue
            if int(h['slen'])>100000: continue # do not fetch chromosomes/NUMTs as mitochondrial gene models
            if float(h['pident'])<65 or int(h['length'])<min(50,len(w['sequence'])//3): continue
            h=copy.deepcopy(h)
            lo,hi=sorted((int(h['qstart']),int(h['qend'])))
            h['query_window_span_coverage']=round((hi-lo+1)/len(w['sequence']),4)
            h['annotation_priority']=(int(h['slen'])>=8000, float(h['bitscore']),float(h['pident']))
            relevant.append(h)
        selected=[];tax_counts={};accs=set()
        for h in sorted(relevant,key=lambda h:h['annotation_priority'],reverse=True):
            tax=h['staxids'];acc=h['saccver']
            if acc in accs or tax_counts.get(tax,0)>=1: continue
            selected.append(h);accs.add(acc);tax_counts[tax]=tax_counts.get(tax,0)+1
            if len(selected)==6: break
        # Keep close partials as local evidence, rather than replacing all of them with whole genomes.
        partials=sorted([h for h in relevant if int(h['slen'])<8000],key=lambda h:(-float(h['pident']),-float(h['bitscore'])))
        if partials and partials[0]['saccver'] not in accs: selected.append(partials[0])
        queues[fid]=selected;retained.extend(relevant)
    selected_acc=[]
    for rank in range(7):
        for fid,queue in queues.items():
            if rank<len(queue) and queue[rank]['saccver'] not in selected_acc:
                selected_acc.append(queue[rank]['saccver'])
                if len(selected_acc)>=max_records: break
        if len(selected_acc)>=max_records: break
    c.write_json(out/'annotation_plan.json',{'accessions':selected_acc,'max_records':max_records,
        'per_gene_candidates':queues,'selection':'round-robin per existing gene; Amphibia; ≤100kb; diverse taxids; whole genomes plus close partials',
        'remaining_hits_local_only':True})
    return selected_acc


def annotation_stage(out,accessions,timeout=30,fetch=True):
    directory=out/'references_discovered';directory.mkdir(exist_ok=True)
    observed={}
    if (out/'discovery_hits.tsv').exists():
        with (out/'discovery_hits.tsv').open() as handle:
            for h in csv.DictReader(handle,delimiter='\t'):observed.setdefault(h['saccver'],[]).append(h)
    rows=[]
    for acc in accessions:
        if not re.fullmatch(r'[A-Z][A-Z_0-9]*\.[0-9]+',acc):
            raise ValueError('Accession com versão inválido: '+acc)
        path=directory/(acc+'.gb')
        if not path.exists() and (out/'cache_origin.json').exists():
            source=Path(c.read_json(out/'cache_origin.json')['source']).parent/'references_discovered'/(acc+'.gb')
            if source.exists():
                shutil.copyfile(source,path)
                if source.with_suffix('.provenance.json').exists():
                    shutil.copyfile(source.with_suffix('.provenance.json'),path.with_suffix('.provenance.json'))
        url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id='+acc+'&rettype=gbwithparts&retmode=text'
        valid=False
        if path.exists():
            try: valid=SeqIO.read(path,'genbank').id==acc
            except ValueError: pass
        if not valid and fetch:
            cmd=['curl','--fail','--silent','--show-error','--location','--max-time',str(timeout),url,'--output',str(path)+'.partial']
            c.write_json(directory/(acc+'.command.json'),cmd)
            try:
                started=time.monotonic()
                proc=subprocess.run(cmd,capture_output=True,text=True,timeout=timeout+5)
                time.sleep(max(0,.36-(time.monotonic()-started)))
                (directory/(acc+'.stderr')).write_text(proc.stderr)
                candidate=Path(str(path)+'.partial')
                if proc.returncode==0 and candidate.exists() and SeqIO.read(candidate,'genbank').id==acc:
                    candidate.replace(path);valid=True
                    c.write_json(path.with_suffix('.provenance.json'),{'url':url,'accession':acc,
                        'sha256':c.filehash(path),'retrieved_utc':datetime.now(timezone.utc).isoformat()})
            except (ValueError,OSError,subprocess.TimeoutExpired): pass
        verified=0;reason=''
        if valid:
            rec=SeqIO.read(path,'genbank')
            for hit in observed.get(acc,[]):
                a,b=int(hit['sstart']),int(hit['send']);seq=rec.seq[min(a,b)-1:max(a,b)]
                if a>b:seq=seq.reverse_complement()
                if str(seq).upper()!=hit['sseq'].replace('-','').upper():
                    valid=False;reason='annotation_sequence_disagrees_with_core_nt_HSP';break
                verified+=1
        rows.append({'accession':acc,'status':'complete' if valid else 'pending','path':str(path) if valid else '',
                     'url':url,'sha256':c.filehash(path) if valid else '',
                     'verified_hsp_regions':verified,'reason':reason})
    c.table(out/'reference_retrieval.tsv',rows,['accession','status','path','url','sha256','verified_hsp_regions','reason'])
    return {'status':'complete' if all(r['status']=='complete' for r in rows) else 'partial',
            'requested':len(accessions),'retrieved':sum(r['status']=='complete' for r in rows),
            'paths':[r['path'] for r in rows if r['status']=='complete'],'directory':str(directory)}


def expand_taxonomy(out,database,root_taxid=8292,sqlite_path=None):
    """Materialize ALL descendants; never assume a BLAST ancestral taxid expands."""
    import sqlite3
    path=Path(sqlite_path) if sqlite_path else Path(database['prefix']).parent/'taxonomy4blast.sqlite3'
    if not path.is_file():raise ValueError('Taxonomia SQLite necessária para verificar os descendentes: '+str(path))
    db=sqlite3.connect('file:'+str(path.resolve())+'?mode=ro&immutable=1',uri=True)
    try:
        if db.execute('SELECT 1 FROM TaxidInfo WHERE taxid=?',(root_taxid,)).fetchone() is None:
            raise ValueError('Taxid ancestral não existe nesta versão da taxonomia')
        values=[r[0] for r in db.execute('WITH RECURSIVE d(taxid) AS (SELECT ? UNION ALL SELECT t.taxid FROM TaxidInfo t JOIN d ON t.parent=d.taxid WHERE t.taxid!=t.parent) SELECT taxid FROM d ORDER BY taxid',(root_taxid,))]
    finally:db.close()
    directory=out/'taxonomy';directory.mkdir(parents=True,exist_ok=True)
    taxids=directory/f'descendants_{root_taxid}.txt';taxids.write_text('\n'.join(map(str,values))+'\n')
    meta={'root_taxid':root_taxid,'descendants_including_root':len(values),'taxid_list':str(taxids),
          'taxid_list_sha256':c.filehash(taxids),'taxonomy_source':str(path.resolve()),'taxonomy_sha256':c.filehash(path),
          'method':'recursive CTE in read-only immutable SQLite; explicit descendants passed to -taxidlist',
          'ancestral_taxid_alone_not_assumed_sufficient':True}
    c.write_json(directory/'taxonomy.json',meta)
    return meta


def start_gap_windows(windows,features,genes=None,coding_bases=300):
    chosen={};requested=set(genes or [])
    for fid,w in windows.items():
        if requested and c.name(features[fid]) not in requested:continue
        if features[fid].type!='CDS':continue
        first=list(features[fid].location)[0];index=w['positions'].index(first)
        end=min(len(w['sequence']),index+coding_bases)
        chosen[fid]=dict(w,sequence=w['sequence'][:end],positions=w['positions'][:end],
                         purpose='5prime_gene_boundary_gap',gene=c.name(features[fid]),boundary_index=index,
                         coding_bases_in_query=end-index)
    if requested-set(x['gene'] for x in chosen.values()):raise ValueError('Gene solicitado não encontrado entre CDS anotadas')
    return chosen


def discover_full(out,windows,database,tools,threads,taxon_root=8292,taxonomy_sqlite=None,timeout=0):
    """One taxonomically restricted search through the complete active DB alias."""
    if database['status']!='ready':return {'status':'pending','reason':'core_nt indisponível'}
    taxonomy=expand_taxonomy(out,database,taxon_root,taxonomy_sqlite)
    help_result=subprocess.run([tools['blastn']['path'],'-help'],capture_output=True,text=True,check=True)
    if '-taxidlist' not in help_result.stdout:
        raise ValueError('BLAST instalado não oferece filtro -taxidlist; não executar busca irrestrita silenciosamente')
    volumes=[v.strip() for v in database['info'].split('Volumes:')[-1].splitlines() if v.strip()]
    params={'program':'blastn','task':'blastn','word_size':11,'evalue':'1e-8','max_target_seqs':200,'max_hsps':3,
            'dust':'no','soft_masking':'false','mt_mode':0,'threads':threads,
            'effective_workers':1,'timeout_seconds':timeout or None,'scope':'all volumes in active core_nt alias',
            'taxonomic_filter':'during_search_-taxidlist_explicit_descendants','version':1}
    inputs={'windows':windows,'database_identity':database['identity'],'tool':tools['blastn'],
            'taxid_list_sha256':taxonomy['taxid_list_sha256'],'parameters':{k:v for k,v in params.items() if k!='timeout_seconds'}}
    stage='discovery_full_taxonomic';directory=out/'cache'/stage
    def execute(d):
        (d/'windows.fa').write_text(''.join(f'>{fid}\n{w["sequence"]}\n' for fid,w in windows.items()))
        cmd=[tools['blastn']['path'],'-task','blastn','-word_size','11','-query',str(d/'windows.fa'),
             '-db',database['prefix'],'-taxidlist',taxonomy['taxid_list'],'-evalue','1e-8',
             '-max_target_seqs','200','-max_hsps','3','-dust','no','-soft_masking','false',
             '-num_threads',str(threads),'-mt_mode','0','-outfmt','6 '+' '.join(FIELDS),'-out',str(d/'hits.tsv')]
        c.write_json(d/'blastn.command.json',cmd)
        c.write_json(d/'execution.json',dict(params,started_utc=datetime.now(timezone.utc).isoformat(),state='running'))
        with (d/'stderr.txt').open('w') as err,(d/'stdout.txt').open('w') as stdout:
            process=subprocess.Popen(cmd,stdout=stdout,stderr=err)
            try:code=process.wait(timeout=timeout or None)
            except (subprocess.TimeoutExpired,KeyboardInterrupt):
                process.terminate()
                try:process.wait(timeout=10)
                except subprocess.TimeoutExpired:process.kill();process.wait()
                c.write_json(d/'execution.json',dict(params,state='incomplete',reason='interrupted or explicit user time limit'))
                raise
        if code:
            c.write_json(d/'execution.json',dict(params,state='incomplete',returncode=code))
            raise subprocess.CalledProcessError(code,cmd)
        allowed=set(Path(taxonomy['taxid_list']).read_text().split());count=0
        with (d/'hits.tsv').open() as h:
            for row in csv.reader(h,delimiter='\t'):
                if len(row)!=len(FIELDS):raise ValueError('Resultado BLAST incompleto/malformado')
                if not set(row[2].split(';')).intersection(allowed):raise ValueError('Hit fora do filtro taxonômico declarado')
                count+=1
        c.write_json(d/'execution.json',dict(params,state='complete',hit_count=count,
            completed_utc=datetime.now(timezone.utc).isoformat(),filter_verified_on_returned_hits=True))
        return ['windows.fa','hits.tsv','blastn.command.json','stderr.txt','stdout.txt','execution.json']
    try:
        d,reused=c.cached(out,stage,inputs,execute)
        rows=[]
        with (d/'hits.tsv').open() as h:
            for values in csv.reader(h,delimiter='\t'):
                row=dict(zip(FIELDS,values));row['volume']='complete_alias';rows.append(row)
        c.table(out/'discovery_hits.tsv',rows,FIELDS+['volume'])
        status={'status':'complete','mode':'full-taxonomic','scope':'all active core_nt volumes; Amphibia/selected root during search',
                'directory':str(d),'reused':reused,'volumes':volumes,'available_volume_count':len(volumes),
                'searched_volume_count':len(volumes),'parameters':params,'taxonomy':taxonomy,
                'query_genes':[w.get('gene',fid) for fid,w in windows.items()],'query_sha256':c.digest(windows),'hit_count':len(rows)}
    except (subprocess.CalledProcessError,subprocess.TimeoutExpired,OSError) as exc:
        status={'status':'pending','mode':'full-taxonomic','scope':'complete alias requested; search incomplete, partial hits not used',
                'directory':str(directory),'reused':False,'volumes':volumes,'parameters':params,'taxonomy':taxonomy,'reason':str(exc)}
    c.write_json(out/'discovery.json',status)
    return status


def discover(out,windows,database,tools,threads,volume_count=8,timeout=0,workers=2,retry_pending=False,
             mode='full-taxonomic',taxon_root=8292,taxonomy_sqlite=None):
    if mode=='full-taxonomic':
        return discover_full(out,windows,database,tools,threads,taxon_root,taxonomy_sqlite,timeout)
    if mode!='quick-sample':raise ValueError('Modo de descoberta desconhecido')
    result=discover_quick(out,windows,database,tools,threads,volume_count,timeout or 150,workers,retry_pending)
    result.update(mode='quick-sample',discovery_complete=False)
    c.write_json(out/'discovery.json',result)
    return result
