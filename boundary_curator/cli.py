"""Reproducible, conservative boundary review using existing annotated genes only."""
import argparse
import copy
import csv
import hashlib
import io
import json
import re
import shutil
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import Bio
from Bio import Align, SeqIO
from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, ExactPosition, SimpleLocation, Location

from . import __version__


def digest(value):
    return hashlib.sha256(value if isinstance(value, bytes) else json.dumps(value, sort_keys=True).encode()).hexdigest()


def filehash(path):
    return digest(Path(path).read_bytes())


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False) + '\n')


def read_json(path):
    return json.loads(Path(path).read_text())


def table(path, rows, columns=None):
    rows = list(rows)
    with Path(path).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns or list(rows[0]), delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def name(feature):
    return feature.qualifiers.get('gene', feature.qualifiers.get('product', ['?']))[0]


def normalize(value):
    value = value.upper().replace('-', '').replace('_', '').replace(' ', '')
    roman={'I':'1','II':'2','III':'3','IV':'4','IVL':'4L','V':'5','VI':'6'}
    product=re.fullmatch(r'NADHDEHYDROGENASESUBUNIT(\dL?|I{1,3}|IVL?|VI?)',value)
    if product:return 'ND'+roman.get(product.group(1),product.group(1))
    product=re.fullmatch(r'(?:NADH|NAD|ND)([1-6]L?)',value)
    if product:return 'ND'+product.group(1)
    product=re.fullmatch(r'(?:ATPSYNTHASE(?:F0|FO)?|ATPASE)SUBUNIT([68])',value)
    if product:return 'ATP'+product.group(1)
    product=re.fullmatch(r'CYTOCHROMECOXIDASESUBUNIT(I{1,3}|[123])',value)
    if product:return 'COX'+{'I':'1','II':'2','III':'3'}.get(product.group(1),product.group(1))
    if value=='CYTOCHROMEB':return 'CYTB'
    if value.startswith('TRNA'):
        value=re.sub(r'\([^)]*\)','',value)
    aliases = {'COI': 'COX1', 'COII': 'COX2', 'COIII': 'COX3', 'COB': 'CYTB',
               '12SRRNA': 'RRNS', '16SRRNA': 'RRNL', '12SRIBOSOMALRNA':'RRNS', '16SRIBOSOMALRNA':'RRNL',
               'TRNL1': 'TRNALEU', 'TRNL2': 'TRNALEU', 'TRNALEU1':'TRNALEU',
               'TRNALEU2':'TRNALEU', 'TRNASER1':'TRNASER','TRNASER2':'TRNASER'}
    return aliases.get(value, value.replace('NAD', 'ND'))


def protein_title_matches_gene(title,gene):
    gene=normalize(gene); title=title.upper()
    if gene.startswith('ND'):
        number=gene[2:]
        pattern=rf'\b(?:ND|NAD){number}\b|\bNADH\b.{{0,60}}\b(?:SUBUNIT|CHAIN)\s*{number}\b'
    elif gene.startswith('COX') and gene[-1:] in ('1','2','3'):
        number=gene[-1]; roman={'1':'I','2':'II','3':'III'}[number]
        pattern=rf'\b(?:COX{number}|CO{number}|CO{roman})\b|\bCYTOCHROME C OXIDASE\b.{{0,20}}\bSUBUNIT\s*(?:{number}|{roman})\b'
    elif gene in ('ATP6','ATP8'):
        number=gene[-1]
        pattern=rf'\bATP{number}\b|\bATP(?:ASE| SYNTHASE)\b.{{0,40}}\b(?:SUBUNIT|CHAIN)\s*{number}\b'
    elif gene=='CYTB':
        pattern=r'\b(?:CYTB|COB|CYTOCHROME B)\b'
    else:
        return False
    return bool(re.search(pattern,title))


def location_text(loc):
    def part(p):
        if not isinstance(p.start, ExactPosition) or not isinstance(p.end, ExactPosition):
            raise ValueError('Limite impreciso requer revisão manual')
        return f'{int(p.start)+1}..{int(p.end)}'
    parts = list(loc.parts)
    # In complement(join(...)), Biopython stores parts in biological order.
    if loc.strand == -1:
        parts.reverse()
    value = ','.join(part(p) for p in parts)
    if len(parts) > 1:
        value = f'join({value})'
    return f'complement({value})' if loc.strand == -1 else value


def parse_location(text, length, circular, strand=None):
    if not re.fullmatch(r'(?:complement\()?((?:join\()?\d+\.\.\d+(?:,\d+\.\.\d+)*(?:\))?)(?:\))?', text):
        raise ValueError(f'Localização inválida: {text}')
    loc = Location.fromstring(text, length=length, circular=circular)
    if loc.strand not in (1, -1) or (strand is not None and loc.strand != strand):
        raise ValueError('Fita inválida ou mudança de fita não autorizada')
    if len(loc.parts) > 2 or any(not 0 <= int(p.start) < int(p.end) <= length for p in loc.parts):
        raise ValueError('Segmentos fora do genoma')
    if len(loc.parts) > 1:
        if not circular or len(loc.parts) != 2:
            raise ValueError('join exige genoma circular e dois segmentos pela origem')
        genomic = sorted((int(p.start), int(p.end)) for p in loc.parts)
        if genomic[0][0] != 0 or genomic[1][1] != length or genomic[0][1] >= genomic[1][0]:
            raise ValueError('join deve cruzar a origem uma única vez, sem repetição')
        expected = [genomic[1], genomic[0]] if loc.strand == 1 else genomic
        if [(int(p.start), int(p.end)) for p in loc.parts] != expected:
            raise ValueError('Ordem dos segmentos incompatível com a fita')
    if location_text(loc) != text:
        raise ValueError('Use a representação canônica documentada')
    return loc


def intersection(a, b):
    return sum(max(0, min(int(x.end), int(y.end))-max(int(x.start), int(y.start)))
               for x in a.parts for y in b.parts)


def from_positions(positions, strand, length):
    if len(set(positions)) != len(positions):
        raise ValueError('Feature dá mais de uma volta')
    groups = [[positions[0]]]
    for pos in positions[1:]:
        if pos == groups[-1][-1] + strand:
            groups[-1].append(pos)
        else:
            groups.append([pos])
    parts = [SimpleLocation(min(g), max(g)+1, strand=strand) for g in groups]
    return parts[0] if len(parts) == 1 else CompoundLocation(parts)


def window(record, feature, flank):
    strand = feature.location.strand
    positions = list(feature.location)
    length = len(record)
    if flank * 2 + len(positions) > length:
        raise ValueError('Janela maior que o genoma')
    before = [positions[0] - strand * k for k in range(flank, 0, -1)]
    after = [positions[-1] + strand * k for k in range(1, flank+1)]
    positions = before + positions + after
    if record.annotations.get('topology') == 'circular':
        positions = [p % length for p in positions]
    else:
        positions = [p for p in positions if 0 <= p < length]
    seq = ''.join(str(record.seq[p]) for p in positions)
    if strand == -1:
        seq = str(Seq(seq).complement())
    return seq.upper(), positions


def metrics(record, feature, loc=None):
    feature = copy.deepcopy(feature)
    if loc is not None:
        feature.location = loc
    nt = str(feature.extract(record.seq)).upper()
    if feature.type != 'CDS':
        return {'length_nt': len(nt)}
    code = int(feature.qualifiers.get('transl_table', ['0'])[0])
    if not code:
        raise ValueError(f'CDS {name(feature)} sem transl_table; forneça anotação explícita')
    offset = int(feature.qualifiers.get('codon_start', ['1'])[0])-1
    if offset not in (0, 1, 2):
        raise ValueError('codon_start inválido')
    nt = nt[offset:]
    codons = CodonTable.unambiguous_dna_by_id[code]
    remainder = len(nt) % 3
    tail = nt[-remainder:] if remainder else ''
    aa = str(Seq(nt[:len(nt)//3*3]).translate(table=code))
    complete = not remainder and len(nt) >= 3 and nt[-3:] in codons.stop_codons
    incomplete = tail in ('T', 'TA') and not aa.endswith('*')
    if aa and nt[:3] in codons.start_codons:
        aa = 'M' + aa[1:]
    internal = aa[:-1].count('*') if complete else aa.count('*')
    return {'length_nt': len(feature), 'coding_length': len(nt), 'length_aa': len(aa.rstrip('*')),
            'code': code, 'codon_start': offset+1, 'start_codon': nt[:3],
            'valid_start': nt[:3] in codons.start_codons, 'terminal_bases': nt[-min(6,len(nt)):],
            'stop_status': 'complete' if complete else 'incomplete_possible' if incomplete else 'absent',
            'internal_stops': internal, 'translation': aa[:-1] if complete else aa,
            'ambiguous_bases': sum(c not in 'ACGT' for c in nt)}


def feature_id(index, feature):
    return f'F{index:03d}-' + digest({'location': str(feature.location), 'type': feature.type,
                                  'qualifiers': feature.qualifiers})[:10]


def cached(out, stage, inputs, runner):
    directory = out / 'cache' / stage
    directory.mkdir(parents=True, exist_ok=True)
    key = digest(inputs)
    marker = directory / 'done.json'
    # Reuse only matching, relevant stages. Do not copy/hash thousands of old artifacts.
    origin=out/'cache_origin.json'
    if not marker.exists() and origin.exists():
        source=Path(read_json(origin)['source'])/stage
        if (source/'done.json').exists():
            previous=read_json(source/'done.json')
            if previous['key']==key:
                for filename in previous['artifacts']:
                    rel=Path(filename)
                    if rel.is_absolute() or '..' in rel.parts: raise ValueError('Cache com caminho inválido')
                    (directory/rel).parent.mkdir(parents=True,exist_ok=True)
                    shutil.copyfile(source/rel,directory/rel)
                shutil.copyfile(source/'done.json',marker)
    if marker.exists():
        old = read_json(marker)
        if old['key'] == key and all((directory / p).exists() and filehash(directory / p) == h
                                     for p, h in old['artifacts'].items()):
            return directory, True
    artifacts = runner(directory)
    write_json(marker, {'key': key, 'inputs': inputs,
                        'artifacts': {p: filehash(directory / p) for p in artifacts},
                        'completed_utc': datetime.now(timezone.utc).isoformat()})
    return directory, False


def tool_info(executable):
    path = shutil.which(executable)
    if not path:
        return {'path': None, 'version': 'unavailable'}
    args = ['-version'] if executable.startswith('blast') else ['--version'] if executable == 'tRNAscan-SE' else ['-h']
    result = subprocess.run([path] + args, capture_output=True, text=True)
    lines = (result.stdout + result.stderr).strip().splitlines()
    return {'path': path, 'version': '\n'.join(lines[:5])}


def database_info(prefix, kind):
    if not prefix:
        return {'status': 'pending', 'reason': 'Base não configurada'}
    result = subprocess.run(['blastdbcmd', '-db', prefix, '-dbtype', kind, '-info'], capture_output=True, text=True)
    files = sorted(Path(prefix).parent.glob(Path(prefix).name + '.*'))
    metadata = [(str(p), p.stat().st_size, p.stat().st_mtime_ns) for p in files if p.is_file()]
    return {'status': 'ready' if result.returncode == 0 else 'pending', 'prefix': prefix,
            'info': result.stdout, 'error': result.stderr, 'identity': digest(metadata), 'files': metadata}


def run_command(command, directory, label):
    write_json(directory / (label+'.command.json'), command)
    with (directory / (label+'.stderr')).open('w') as stderr, (directory / (label+'.stdout')).open('w') as stdout:
        subprocess.run(command, stderr=stderr, stdout=stdout, check=True)


def blast_inputs(windows,database,tools,threads,protein=False,accession_list=None,taxid_list=None):
    relevant=('blastx','blastdbcmd') if protein else ('blastn','blastdbcmd')
    inputs={'windows':windows,'database':database,'tools':{k:tools[k] for k in relevant},'threads':threads,
            'parameters_version':4,'program':'blastx' if protein else 'blastn',
            'evalue':'1e-6' if protein else '1e-8','max_target_seqs':30}
    if accession_list and not protein:
        inputs['accession_list']={'path':str(Path(accession_list).resolve()),'sha256':filehash(accession_list)}
        inputs['scope']='directed annotated reference panel; not exhaustive core_nt search'
    elif taxid_list:
        inputs['taxid_list']={'path':str(Path(taxid_list).resolve()),'sha256':filehash(taxid_list)}
        inputs['scope']='explicit taxid list; descendants must be included in supplied file'
    else:
        inputs['scope']='unrestricted; taxonomic suitability must be reviewed'
    return inputs


def blast_stage(out, windows, database, tools, threads, protein=False,accession_list=None,taxid_list=None):
    stage = 'protein' if protein else 'core_nt_directed' if accession_list else 'core_nt'
    if database['status'] != 'ready':
        return {'status': 'pending', 'reason': database.get('reason', database.get('error')), 'reused': False}
    def execute(d):
        if protein:
            # BLASTx examines all frames of boundary windows; genetic code is explicit.
            by_code = {}
            for fid, item in windows.items():
                if item['type'] == 'CDS':
                    by_code.setdefault(item['code'], []).append((fid, item))
            outputs = []
            for code, items in by_code.items():
                query = d / f'queries_code{code}.fa'
                query.write_text(''.join(f'>{fid}\n{v["sequence"]}\n' for fid,v in items))
                result = d / f'hits_code{code}.tsv'
                cmd = ['blastx', '-query', str(query), '-db', database['prefix'], '-query_gencode', str(code)]
                if taxid_list: cmd+=['-taxidlist',str(Path(taxid_list).resolve())]
                cmd += ['-evalue','1e-6','-max_target_seqs','30','-num_threads',str(threads),'-outfmt',
                        '6 qseqid saccver staxids pident length qlen slen qstart qend sstart send evalue bitscore qframe stitle', '-out',str(result)]
                run_command(cmd,d,f'blastx_code{code}')
                outputs.extend([query.name,result.name,f'blastx_code{code}.command.json',f'blastx_code{code}.stderr'])
            (d/'hits.tsv').write_text(''.join((d/p).read_text() for p in outputs if p.startswith('hits_code')))
            return outputs+['hits.tsv']
        query = d / 'windows.fa'
        query.write_text(''.join(f'>{fid}\n{item["sequence"]}\n' for fid,item in windows.items()))
        cmd = ['blastn','-task','blastn','-query',str(query),'-db',database['prefix']]
        if accession_list: cmd+=['-seqidlist',str(Path(accession_list).resolve())]
        elif taxid_list: cmd+=['-taxidlist',str(Path(taxid_list).resolve())]
        cmd+=['-evalue','1e-8','-max_target_seqs','30','-num_threads',str(threads),
               '-outfmt','6 qseqid saccver staxids pident length qlen slen qstart qend sstart send evalue bitscore stitle',
               '-out',str(d/'hits.tsv')]
        run_command(cmd,d,'blastn')
        return ['windows.fa','hits.tsv','blastn.command.json','blastn.stderr']
    inputs=blast_inputs(windows,database,tools,threads,protein,accession_list,taxid_list)
    d,reused = cached(out,stage,inputs,execute)
    result={'status':'complete','directory':str(d),'reused':reused,'scope':inputs['scope']}
    if 'scope_notes.json' in read_json(d/'done.json')['artifacts']:
        result['notes']=read_json(d/'scope_notes.json')['summary']
    return result


def structural_stage(out, record, features, tools, threads):
    def execute(d):
        length = len(record)
        circular = record.annotations.get('topology') == 'circular'
        seq = str(record.seq) * (2 if circular else 1)
        (d/'input.fa').write_text(f'>genome\n{seq}\n')
        cmd = ['tRNAscan-SE','-M','vert','--thread',str(threads),'-o',str(d/'trnascan.tsv'),
               '-f',str(d/'structures.txt'),'-m',str(d/'stats.txt'),str(d/'input.fa')]
        run_command(cmd,d,'trnascan')
        return ['input.fa','trnascan.tsv','structures.txt','stats.txt','trnascan.command.json','trnascan.stderr']
    if not tools['tRNAscan-SE']['path']:
        return {'status':'pending','reason':'tRNAscan-SE indisponível'}
    d,reused = cached(out,'structure',{'seq':str(record.seq),'topology':record.annotations.get('topology'),
                                     'tool':tools['tRNAscan-SE'],'threads':threads,'model':'vert'},execute)
    return {'status':'complete','directory':str(d),'reused':reused}


def structure_hits(stage, record):
    hits = []
    if stage['status'] != 'complete':
        return hits
    length = len(record)
    seen = set()
    for line in (Path(stage['directory'])/'trnascan.tsv').read_text().splitlines():
        fields = line.split()
        if len(fields)<9 or not fields[1].isdigit():
            continue
        a,b = int(fields[2]),int(fields[3])
        strand = 1 if a<=b else -1
        positions = [(p-1)%length for p in range(a,b+strand,strand)]
        if len(positions)>length:
            continue
        loc = from_positions(positions,strand,length)
        key = location_text(loc)
        if key in seen:
            continue
        seen.add(key)
        hits.append({'location':key,'aa':fields[4],'anticodon':fields[5],'score':fields[8]})
    return hits


def arwen_stage(out, record, tools):
    if not tools['arwen']['path']:
        return {'status':'pending','reason':'ARWEN indisponível'}
    def execute(d):
        (d/'input.fa').write_text(f'>genome\n{record.seq}\n')
        cmd=[tools['arwen']['path'],'-gcvert']
        if record.annotations.get('topology')=='circular': cmd.append('-c')
        cmd+=['-d','-w','-o',str(d/'arwen.txt'),str(d/'input.fa')]
        run_command(cmd,d,'arwen')
        if not (d/'arwen.txt').exists():
            raise OSError('ARWEN não produziu tabela')
        return ['input.fa','arwen.txt','arwen.command.json','arwen.stdout','arwen.stderr']
    d,reused=cached(out,'arwen',{'sequence':str(record.seq),'topology':record.annotations.get('topology'),
                               'tool':tools['arwen'],'code':'vert'},execute)
    return {'status':'complete','directory':str(d),'reused':reused}


def arwen_hits(stage,record):
    if stage['status']!='complete': return []
    hits=[]
    for line in (Path(stage['directory'])/'arwen.txt').read_text().splitlines():
        m=re.match(r'\s*\d+\s+mtRNA-(\w+)\s+(c?)\[(\d+),(\d+)\]\s+\d+\s+\((\w+)\)',line)
        if not m: continue
        aa,reverse,a,b,anti=m.groups(); a,b=int(a),int(b)
        positions=list(range(a-1,b)) if a<=b else list(range(a-1,len(record)))+list(range(b))
        if reverse: positions.reverse()
        loc=from_positions(positions,-1 if reverse else 1,len(record))
        hits.append({'location':location_text(loc),'aa':aa,'anticodon':anti.upper(),'score':'not_reported','predictor':'ARWEN'})
    return hits


def local_references(paths):
    records = {}
    for path in paths:
        for record in SeqIO.parse(path,'genbank'):
            # Restrict local panel to records explicitly annotated as amphibian.
            tax = record.annotations.get('taxonomy',[])
            if 'Amphibia' not in tax:
                continue
            if record.id not in records:
                records[record.id] = (record,str(path))
    return records


def alignment_stage(out, record, features, windows, paths):
    inputs = {'files':{str(p):filehash(p) for p in paths},'windows':windows,
              'retrieval_metadata':{str(p.with_suffix('.provenance.json')):filehash(p.with_suffix('.provenance.json')) for p in paths if p.with_suffix('.provenance.json').exists()},
              'biopython':Bio.__version__,'scores':[2,-3,-8,-1], 'method':'local_nt_full_reference_ends_v3_partial_per_end'}
    def execute(d):
        refs = local_references(paths)
        aligner = Align.PairwiseAligner(mode='local',match_score=2,mismatch_score=-3,open_gap_score=-8,extend_gap_score=-1)
        rows = []
        provenance = []
        for accession,(ref,path) in refs.items():
            provenance.append({'accession':accession,'organism':ref.annotations.get('organism'),
                               'taxonomy':ref.annotations.get('taxonomy'),'path':path,
                               'record_date':ref.annotations.get('date'),
                               'retrieval_metadata':read_json(Path(path).with_suffix('.provenance.json')) if Path(path).with_suffix('.provenance.json').exists() else 'Arquivo local preexistente; data de recuperação não disponível',
                               'file_sha256':filehash(path),'sequence_sha256':digest(str(ref.seq).upper().encode())})
        for fid,feature in features.items():
            seq = windows[fid]['sequence']
            for accession,(ref,path) in refs.items():
                for rf in ref.features:
                    if rf.type!=feature.type or normalize(name(rf))!=normalize(name(feature)):
                        continue
                    refseq = str(rf.extract(ref.seq)).upper()
                    if not refseq or len(refseq)>len(seq)*2:
                        continue
                    aln = next(iter(aligner.align(seq,refseq)),None)
                    if aln is None:
                        continue
                    a,b = aln.aligned
                    covered = sum(int(y-x) for x,y in b)
                    matched = sum(seq[int(x)+i] == refseq[int(u)+i]
                                  for (x,y),(u,v) in zip(a,b) for i in range(int(y-x)))
                    first,last = int(b[0][0]),int(b[-1][1])
                    exact = all(isinstance(p.start,ExactPosition) and isinstance(p.end,ExactPosition) for p in rf.location.parts)
                    partial = 'partial' in rf.qualifiers or not exact
                    five=rf.location.parts[0]; three=rf.location.parts[-1]
                    known5=isinstance(five.start if rf.location.strand==1 else five.end,ExactPosition) and 'partial' not in rf.qualifiers
                    known3=isinstance(three.end if rf.location.strand==1 else three.start,ExactPosition) and 'partial' not in rf.qualifiers
                    # Endpoint projection only when the actual reference endpoint is aligned.
                    start = int(a[0][0]) if first==0 and known5 else None
                    end = int(a[-1][1]) if last==len(refseq) and known3 else None
                    if start is not None and end is not None:
                        loc = from_positions(windows[fid]['positions'][start:end],feature.location.strand,len(record))
                        projected = location_text(loc)
                    else:
                        projected = ''
                    row = {'feature_id':fid,'gene':name(feature),'accession':accession,
                           'organism':ref.annotations.get('organism','?'),'reference_location':location_text(rf.location) if exact else str(rf.location),
                           'reference_length':len(refseq),'reference_partial':partial,'score':float(aln.score),
                           'reference_5_known':known5,'reference_3_known':known3,
                           'identity_pct':round(100*matched/covered,2),'reference_coverage_pct':round(100*covered/len(refseq),2),
                           'reference_5_unaligned':first,'reference_3_unaligned':len(refseq)-last,
                           'window_5_index':start,'window_3_index_exclusive':end,'projected_location':projected,
                           'alignment_file':f'{fid}_{accession}_{digest(str(rf.location))[:8]}.txt'}
                    if feature.type=='CDS' and rf.qualifiers.get('transl_table'):
                        cm=metrics(record,feature); rm=metrics(ref,rf)
                        pa=Align.PairwiseAligner(mode='local',match_score=2,mismatch_score=-1,open_gap_score=-5,extend_gap_score=-0.5)
                        if cm['translation'] and rm['translation']:
                            protein=pa.align(cm['translation'],rm['translation'])[0]
                            blocks,rb=protein.aligned
                            count=sum(int(v-u) for u,v in rb)
                            ident=sum(cm['translation'][int(x)+k]==rm['translation'][int(u)+k]
                                      for (x,y),(u,v) in zip(blocks,rb) for k in range(int(y-x)))
                            row['protein']={'reference_length_aa':len(rm['translation']),
                                            'current_length_aa':len(cm['translation']),
                                            'reference_coverage_pct':round(100*count/len(rm['translation']),2),
                                            'identity_pct':round(100*ident/count,2),
                                            'current_5_unaligned_aa':int(blocks[0][0]),
                                            'current_3_unaligned_aa':len(cm['translation'])-int(blocks[-1][1]),
                                            'reference_5_unaligned_aa':int(rb[0][0]),
                                            'reference_3_unaligned_aa':len(rm['translation'])-int(rb[-1][1])}
                            (d/row['alignment_file'].replace('.txt','.protein.txt')).write_text(str(protein))
                    rows.append(row)
                    (d/row['alignment_file']).write_text(str(aln))
        write_json(d/'alignments.json',rows)
        write_json(d/'references.json',provenance)
        table(d/'alignments.tsv',rows, ['feature_id','gene','accession','organism','reference_location','reference_length',
                                      'reference_partial','reference_5_known','reference_3_known','score','identity_pct','reference_coverage_pct','reference_5_unaligned',
                                      'reference_3_unaligned','window_5_index','window_3_index_exclusive','projected_location','alignment_file'])
        return ['alignments.json','references.json','alignments.tsv']+[r['alignment_file'] for r in rows]+[r['alignment_file'].replace('.txt','.protein.txt') for r in rows if 'protein' in r]
    d,reused = cached(out,'reference_alignments',inputs,execute)
    return {'status':'complete','directory':str(d),'reused':reused}


def cds_terminal_alternatives(record,feature,seq,positions):
    if feature.type!='CDS':
        return []
    original = list(feature.location)
    begin = positions.index(original[0]); end = positions.index(original[-1])+1
    offset = int(feature.qualifiers.get('codon_start',['1'])[0])-1
    results = []
    for delta in range(-12,13):
        e = end+delta
        if e<=begin+offset or e>len(seq):
            continue
        nt = seq[begin+offset:e]
        rem = len(nt)%3
        tail = nt[-rem:] if rem else ''
        if rem and tail in ('T','TA'):
            loc = from_positions(positions[begin:e],feature.location.strand,len(record))
            m = metrics(record,feature,loc)
            if m['internal_stops']==0:
                results.append({'location':location_text(loc),'delta_3_nt':delta,'tail':tail,
                                'status':'biochemically_possible_only','metrics':m})
    return results


def selected_alignments(rows):
    good = [r for r in rows if r['reference_coverage_pct']>=80 and r['identity_pct']>=60]
    if not good:
        return []
    best = max(r['identity_pct'] for r in good)
    good = [r for r in good if r['identity_pct']>=best-10]
    seen = set(); selected=[]
    for r in sorted(good,key=lambda x:(-x['identity_pct'],-x['reference_coverage_pct'],-x['score'])):
        # One record per literal organism; accessions remain evidence, not replicates.
        species = r['organism']
        if species not in seen:
            selected.append(r); seen.add(species)
        if len(selected)==6:
            break
    return selected


def analyze(args):
    out = Path(args.out).resolve()
    fasta,gb = Path(args.fasta).resolve(),Path(args.genbank).resolve()
    if fasta.is_relative_to(out) or gb.is_relative_to(out):
        raise ValueError('Entradas devem ficar fora do diretório de saída')
    out.mkdir(parents=True,exist_ok=True)
    if (out/'approvals.tsv').exists():
        with (out/'approvals.tsv').open() as h:
            if any(r.get('decision')!='pending' or r.get('alternative_location') or r.get('justification') for r in csv.DictReader(h,delimiter='\t')):
                raise ValueError('TSV já editado: use outro diretório para nova análise; não apagar decisões')
    cache_from=getattr(args,'cache_from',None)
    if cache_from and not (out/'cache_origin.json').exists():
        source=Path(cache_from).resolve()/'cache'
        if not source.is_dir() or source.parent==out:
            raise ValueError('--cache-from exige outra análise existente com cache')
        write_json(out/'cache_origin.json',{'source':str(source),'mode':'lazy_matching_stages_only',
                                          'registered_utc':datetime.now(timezone.utc).isoformat()})
    record = SeqIO.read(gb,'genbank'); fa = SeqIO.read(fasta,'fasta')
    if str(record.seq).upper()!=str(fa.seq).upper():
        raise ValueError('FASTA e GenBank divergem em sequência/orientação/origem')
    features = {feature_id(i,f):f for i,f in enumerate(record.features) if f.type in ('CDS','rRNA','tRNA')}
    if not features or any(f.location.strand not in (-1,1) for f in features.values()):
        raise ValueError('Features ausentes ou fita indefinida')
    windows = {}
    for fid,f in features.items():
        loc = location_text(f.location)
        parse_location(loc,len(record),record.annotations.get('topology')=='circular',f.location.strand)
        seq,positions = window(record,f,args.flank)
        windows[fid] = {'sequence':seq,'positions':positions,'type':f.type,
                        'code':metrics(record,f).get('code')}
    tools = {t:tool_info(t) for t in ('blastn','blastx','blastdbcmd','tRNAscan-SE','arwen')}
    core = database_info(args.core_nt,'nucl')
    # The user may be downloading the protein DB: never open or modify it in pending mode.
    protein = {'status':'pending','prefix':args.protein_db,'reason':'Etapa adiada explicitamente; base não inspecionada'} if args.protein_pending else database_info(args.protein_db,'prot')
    sources = {'fasta':str(fasta),'genbank':str(gb),'fasta_sha256':filehash(fasta),'genbank_sha256':filehash(gb),
               'sequence_sha256':digest(str(record.seq).upper().encode())}
    protected={str(fasta):sources['fasta_sha256'],str(gb):sources['genbank_sha256']}
    if getattr(args,'compare_with',None):
        previous=Path(args.compare_with).resolve()
        if previous==out: raise ValueError('Comparação exige outro diretório de saída')
        for filename in ('approvals.tsv','cases.json','manifest.json'):
            protected[str(previous/filename)]=filehash(previous/filename)
    config = {'flank':args.flank,'threads':args.threads,'reference_genbanks':[str(Path(p).resolve()) for p in args.reference_genbank],
              'core_nt':core,'protein':protein,'tools':tools,'version':__version__,'biopython':Bio.__version__,
              'implementation_sha256':filehash(__file__),
              'target_taxon':getattr(args,'target_taxon',''),
              'discover_references':getattr(args,'discover_references',False),
              'discovery_parameters':{k:getattr(args,k,None) for k in ('discovery_mode','taxon_root','taxonomy_sqlite','discovery_volumes','discovery_timeout','discovery_workers','max_discovered_references')},
              'core_accession_list':str(Path(args.core_accession_list).resolve()) if getattr(args,'core_accession_list',None) else None,
              'taxid_list':str(Path(args.taxid_list).resolve()) if getattr(args,'taxid_list',None) else None}
    stages = {}
    options={}
    if getattr(args,'taxid_list',None): options['taxid_list']=args.taxid_list
    core_options=dict(options)
    if getattr(args,'core_accession_list',None): core_options['accession_list']=args.core_accession_list
    from . import discovery, evidence
    reference_paths=[Path(p).resolve() for p in args.reference_genbank]
    if getattr(args,'discover_references',False):
        print('Etapa descoberta core_nt: '+args.discovery_mode,flush=True)
        stages['core_nt']=discovery.discover(out,windows,core,tools,args.threads,
            args.discovery_volumes,args.discovery_timeout,args.discovery_workers,args.discovery_retry_pending,
            mode=args.discovery_mode,taxon_root=args.taxon_root,taxonomy_sqlite=args.taxonomy_sqlite)
        taxids=stages['core_nt'].get('taxonomy',{}).get('taxid_list',getattr(args,'taxid_list',None))
        accessions=discovery.plan_annotations(out,windows,taxids,args.max_discovered_references) if (out/'discovery_hits.tsv').exists() else []
        stages['reference_retrieval']=discovery.annotation_stage(out,accessions,
            fetch=getattr(args,'fetch_reference_annotations',True))
        reference_paths += [Path(p) for p in stages['reference_retrieval']['paths']]
    else:
        stages['core_nt']=blast_stage(out,windows,core,tools,args.threads,**core_options)
    for label,fn in [('structure',lambda:structural_stage(out,record,features,tools,args.threads)),
                     ('arwen',lambda:arwen_stage(out,record,tools)),
                     ('references',lambda:evidence.reference_stage(out,record,features,windows,reference_paths,
                         getattr(args,'target_taxon',''),evidence.expected_anticodons(record,features,stages))),
                     ('protein',lambda:blast_stage(out,windows,protein,tools,args.threads,True,**options))]:
        print(f'Etapa {label}...',flush=True)
        try:
            stages[label]=fn()
        except (subprocess.CalledProcessError,OSError) as exc:
            stages[label]={'status':'pending','reason':str(exc)}
        print(f'{label}: {stages[label]["status"]}, cache={stages[label].get("reused",False)}',flush=True)
    analysis_id = digest({'sources':sources,'config':config,'stage_keys':{s:filehash(Path(v['directory'])/'done.json')
                         for s,v in stages.items() if v.get('directory') and (Path(v['directory'])/'done.json').exists()}})
    alignments = read_json(Path(stages['references']['directory'])/'rows.json') if stages['references']['status']=='complete' else []
    structures = [dict(h,predictor='tRNAscan-SE') for h in structure_hits(stages['structure'],record)]
    structures += arwen_hits(stages['arwen'],record)
    table(out/'structure_hits.tsv',structures,['location','aa','anticodon','score','predictor'])
    blast_hits = []
    if stages['core_nt']['status'] in ('complete','partial') and stages['core_nt'].get('directory'):
        for line in (Path(stages['core_nt']['directory'])/'hits.tsv').read_text().splitlines():
            fs=line.split('\t')
            if len(fs)<14:
                continue
            fid,acc,tax,identity,alength,qlen,slen,qs,qe,ss,se,evalue,score,title=fs[:14]
            w=windows[fid]; f=features[fid]; original=list(f.location)
            start=w['positions'].index(original[0])+1; end=w['positions'].index(original[-1])+1
            qlo,qhi=sorted((int(qs),int(qe)))
            blast_hits.append({'feature_id':fid,'accession':acc,'taxids':tax,'identity_pct':identity,'aligned_length':alength,
                               'window_length':qlen,'subject_length':slen,'qstart':qs,'qend':qe,'sstart':ss,'send':se,
                               'evalue':evalue,'bitscore':score,'title':title,
                               'covers_current_5':qlo<=start<=qhi,'covers_current_3':qlo<=end<=qhi,
                               'boundary_interpretation':'HSP local; anotação da referência necessária para definir extremidades'})
    table(out/'core_hits.tsv',blast_hits,['feature_id','accession','taxids','identity_pct','aligned_length','window_length','subject_length',
                                        'qstart','qend','sstart','send','evalue','bitscore','title','covers_current_5','covers_current_3','boundary_interpretation'])
    protein_hits=[]
    if stages['protein']['status']=='complete':
        for line in (Path(stages['protein']['directory'])/'hits.tsv').read_text().splitlines():
            fs=line.split('\t')
            if len(fs)<15: continue
            fid,acc,tax,identity,alength,qlen,slen,qs,qe,ss,se,evalue,score,frame,title=fs[:15]
            f=features[fid]; w=windows[fid]; original=list(f.location)
            start=w['positions'].index(original[0])+int(f.qualifiers.get('codon_start',['1'])[0])
            end=w['positions'].index(original[-1])+1
            qlo,qhi=sorted((int(qs),int(qe)))
            frame_consistent=int(frame)>0 and (qlo-start)%3==0
            protein_hits.append({'feature_id':fid,'accession':acc,'taxids':tax,'identity_pct':identity,
                                 'aligned_length_aa':alength,'subject_length_aa':slen,
                                 'subject_span_coverage_pct':round(100*(abs(int(se)-int(ss))+1)/int(slen),2),
                                 'qstart':qs,'qend':qe,'sstart':ss,'send':se,'evalue':evalue,'bitscore':score,
                                 'frame':frame,'frame_consistent':frame_consistent,'title':title,
                                 'gene_title_compatible':protein_title_matches_gene(title,name(f)),
                                 'reference_5_aligned':int(ss)==1,'reference_3_aligned':int(se)==int(slen),
                                 'covers_current_5':frame_consistent and qlo<=start<=qhi,
                                 'covers_current_3_coding':frame_consistent and qlo<=end-3<=qhi,
                                 'limitation':'Cluster/representante não equivale a múltiplos homólogos; taxonomia e identidade do gene exigem revisão'})
    table(out/'protein_hits.tsv',protein_hits,['feature_id','accession','taxids','identity_pct','aligned_length_aa','subject_length_aa',
          'subject_span_coverage_pct','qstart','qend','sstart','send','evalue','bitscore','frame','frame_consistent','title','gene_title_compatible',
          'reference_5_aligned','reference_3_aligned','covers_current_5','covers_current_3_coding','limitation'])
    overlap_rows=[]
    for i,(fid,f) in enumerate(features.items()):
        for gid,g in list(features.items())[i+1:]:
            n=intersection(f.location,g.location)
            if n:
                overlap_rows.append({'feature_a':fid,'gene_a':name(f),'location_a':location_text(f.location),
                                     'feature_b':gid,'gene_b':name(g),'location_b':location_text(g.location),'overlap_nt':n})
    table(out/'overlaps.tsv',overlap_rows,['feature_a','gene_a','location_a','feature_b','gene_b','location_b','overlap_nt'])
    ordered=sorted(features.items(),key=lambda item:int(item[1].location.start))
    gaps=[]
    merged=[]
    for lo,hi in sorted((int(p.start),int(p.end)) for f in features.values() for p in f.location.parts):
        if merged and lo<=merged[-1][1]: merged[-1][1]=max(hi,merged[-1][1])
        else: merged.append([lo,hi])
    for a,b in zip(merged,merged[1:]):
        if b[0]>a[1]: gaps.append({'location':f'{a[1]+1}..{b[0]}','length_nt':b[0]-a[1]})
    if record.annotations.get('topology')=='circular':
        positions=list(range(merged[-1][1],len(record)))+list(range(merged[0][0]))
        if positions: gaps.append({'location':location_text(from_positions(positions,1,len(record))),'length_nt':len(positions)})
    table(out/'gaps.tsv',gaps,['location','length_nt'])
    cases=evidence.evaluate_cases(record,features,windows,alignments,structures,overlap_rows,getattr(args,'target_taxon',''),protein_hits)
    suggestions=[];dependencies=[]
    for case in cases:
        fid=case['feature_id'];f=features[fid];current=case['metrics']
        sid='S-'+digest({'source':sources,'feature':fid,'review':'boundaries_v1'})[:16]
        suggestions.append({'analysis_id':analysis_id,'suggestion_id':sid,'genome':record.id,'feature_id':fid,
            'gene':case['gene'],'type':f.type,'strand':case['strand'],'current_location':case['current_location'],
            'proposed_location':case['proposed_location'],'confidence':case['confidence'],
            'delta_5_nt':case.get('delta_5_nt',''),'delta_3_nt':case.get('delta_3_nt',''),
            'delta_length_nt':case.get('proposed_metrics',{}).get('length_nt',current['length_nt'])-current['length_nt'] if case['proposed_location'] else '',
            'reason':case['reason'],'flags':';'.join(case['flags']),
            'decision':'pending','alternative_location':'','justification':''})
    lookup={r['feature_id']:r['suggestion_id'] for r in suggestions}
    for r in overlap_rows:
        dependencies.append({'suggestion_a':lookup[r['feature_a']],'suggestion_b':lookup[r['feature_b']],
                             'relationship':'review_together','reason':f'Compartilham {r["overlap_nt"]} bases; mudar uma extremidade pode afetar a outra',
                             'automatic_dependency':'no; não autoriza aplicar a outra sugestão'})
    # A proposal may conflict with an alternative structural boundary even when
    # the original annotations do not overlap (e.g. CDS stop / following tRNA).
    candidate_locations={}
    for c in cases:
        f=features[c['feature_id']]
        texts={c['current_location']}
        if c['proposed_location']: texts.add(c['proposed_location'])
        if c.get('supported_alternative'):texts.add(c['supported_alternative'])
        texts.update(e['candidate_location'] for e in (c['evidence_5'],c['evidence_3'])
                     if e['status']=='support_change' and e.get('candidate_location'))
        texts.update(h['location'] for h in c['structure_hits'] if h['identity_compatible'])
        candidate_locations[c['feature_id']]=[parse_location(t,len(record),record.annotations.get('topology')=='circular',f.location.strand) for t in texts]
    for i,(fid,f) in enumerate(features.items()):
        for gid,g in list(features.items())[i+1:]:
            old=intersection(f.location,g.location)
            possible=max(intersection(a,b) for a in candidate_locations[fid] for b in candidate_locations[gid])
            if possible>old:
                dependencies.append({'suggestion_a':lookup[fid],'suggestion_b':lookup[gid],
                                     'relationship':'potential_conflict','reason':f'Proposta/predição estrutural pode aumentar sobreposição {old}→{possible} nt; alternativas não são aprovações',
                                     'automatic_dependency':'no; resolver os limites conjuntamente'})
    joint_pairs=set()
    for joint in evidence.joint_alternatives(record,cases,features,windows):
        pair=(joint['cds_feature_id'],joint['trna_feature_id'])
        if pair in joint_pairs:continue
        joint_pairs.add(pair)
        dependencies.append({'suggestion_a':lookup[pair[0]],'suggestion_b':lookup[pair[1]],
            'relationship':'joint_endpoint_review',
            'reason':'Comparar parada completa/T/TA e limites do tRNA em conjunto; alternativas em joint_alternatives.tsv',
            'automatic_dependency':'no; nenhuma decisão autoriza alteração do vizinho'})
    table(out/'dependencies.tsv',dependencies,['suggestion_a','suggestion_b','relationship','reason','automatic_dependency'])
    table(out/'approvals.tsv',suggestions)
    table(out/'genes.tsv',[{'genome':c['genome'],'feature_id':c['feature_id'],'gene':c['gene'],'type':c['type'],'strand':c['strand'],
                            'current_location':c['current_location'],'length_nt':c['metrics']['length_nt'],
                            'flags':';'.join(c['flags']),'support_5':json.dumps(c['evidence_5'],ensure_ascii=False),
                            'support_3':json.dumps(c['evidence_3'],ensure_ascii=False),'proposed_location':c['proposed_location'],
                            'confidence':c['confidence'],'category':c['category'],'reason':c['reason']} for c in cases])
    write_json(out/'cases.json',cases)
    write_json(out/'suggestions.json',suggestions)
    manifest={'analysis_id':analysis_id,'created_utc':datetime.now(timezone.utc).isoformat(),'sources':sources,'config':config,
              'stages':stages,'record_id':record.id,'length':len(record),'topology':record.annotations.get('topology'),
              'feature_ids':{fid:i for i,f in enumerate(record.features) for fid in [feature_id(i,f)] if fid in features},
              'suggestions_sha256':filehash(out/'suggestions.json'),'cases_sha256':filehash(out/'cases.json')}
    write_json(out/'manifest.json',manifest)
    evidence.write_report(out,manifest,cases,overlap_rows,dependencies,record,windows,features,getattr(args,'compare_with',None))
    changed=[p for p,sha in protected.items() if filehash(p)!=sha]
    write_json(out/'preservation.json',{'protected_files':protected,'changed_files':changed,
        'scope':'Only input FASTA/GenBank and previous decisions/cases/manifest; no unrelated file inventory',
        'corrections_applied':False,'protein_database_inspected':not args.protein_pending})
    if changed: raise ValueError('Arquivo protegido alterado durante a análise: '+', '.join(changed))
    print(f'Relatório: {out / "report.md"}; nenhuma correção aplicada.',flush=True)


def report(out,manifest,cases,overlaps,dependencies):
    lines=['# Piloto: revisão de limites do 079' if '79' in manifest['record_id'] else '# Revisão de limites', '',
           f'Análise `{manifest["analysis_id"]}`. {manifest["length"]} bases; topologia {manifest["topology"]}.',
           'Coordenadas 1-based inclusivas; fita reversa em complement; origem em join. Montagem e anotação originais preservadas.', '',
           '## Resultado e limites da evidência','',
           f'{len(cases)} genes examinados com flancos; {sum(bool(c["proposed_location"]) for c in cases)} propostas de coordenadas. Um alinhamento local ou um preditor isolado não bastam para definir ambos os limites.',
           'Todas as linhas de approvals.tsv começam pending. Somente o campo Proposta identifica sugestões de coordenadas; as demais projeções e alternativas bioquímicas são observações para revisão, sem aceitação implícita.',
           'Confiança alta exigiria homólogos completos não redundantes concordantes, suporte a cada extremidade e validação funcional/contextual sem contradições. Para propostas moderadas, exige-se concordância exata de ambas as extremidades em ≥3 organismos de ≥2 gêneros, ≥80% do painel selecionado, identidade nt ≥75%, cobertura ref. ≥95%, tradução válida e nenhuma sobreposição nova/aumentada. Confiança insuficiente indica limites ainda não resolvidos. Nem mesmo concordância entre referências elimina erros editoriais compartilhados.', '',
           '## Etapas','']
    for label,stage in manifest['stages'].items():
        lines.append(f'- {label}: **{stage["status"]}**, cache reutilizado: {stage.get("reused",False)}. {stage.get("scope","")} {stage.get("reason","")} {stage.get("notes","")}')
    core_scope=('busca dirigida ao painel de acessos anotados em core_nt_panel_accessions.txt, não uma busca exaustiva na base'
                if manifest['config']['core_accession_list'] else 'busca com taxids explícitos' if manifest['config']['taxid_list'] else 'busca sem restrição taxonômica')
    lines += ['', f'BLASTn usa janelas com flancos: {core_scope}. Um HSP que atravessa a coordenada atual apoia homologia naquela posição, mas não prova uma extremidade. Referências locais anotadas são alinhadas na íntegra; extremidades não alinhadas são explicitamente excluídas da projeção.',
              'A etapa proteica usa BLASTx com o código de cada CDS quando habilitada. Seus HSPs são evidência local suplementar; não promovem por si só propostas. No piloto está pendente. O painel usa GenBank locais e duas anotações de Sphaenorhynchus botocudo recuperadas do NCBI e verificadas contra a sequência da core_nt; seus rRNAs são parciais. Essas anotações são necessárias para distinguir suporte interno de suporte real aos limites. Dois espécimes da mesma espécie não são tratados como dois táxons independentes.',
              'Seleção do painel local: Amphibia explícito na taxonomia; mesmo tipo e nome normalizado; cobertura da referência ≥80%, identidade ≥60%, até 10 pontos percentuais abaixo do melhor resultado e até seis organismos distintos. Referências próximas do mesmo gênero não estão garantidas no painel. Organismos distintos e acessos diferentes não são prova de independência editorial. Veja cache/reference_alignments/references.json e alignments.tsv para todas as fontes e resultados.',
              '', '## Sobreposições','', '| Gene A | Localização A | Gene B | Localização B | Bases |','|---|---|---|---|---:|']
    for r in overlaps:
        lines.append(f'| {r["gene_a"]} | {r["location_a"]} | {r["gene_b"]} | {r["location_b"]} | {r["overlap_nt"]} |')
    lines += ['', 'Sobreposição não implica erro. dependencies.tsv identifica casos para revisão conjunta; nenhuma dependência autoriza aplicar outra linha.', '', '## Interações entre alternativas','']
    sid_to_gene={'S-'+digest({'source':manifest['sources'],'feature':c['feature_id'],'review':'boundaries_v1'})[:16]:c['gene'] for c in cases}
    for d in dependencies:
        if d['relationship']=='potential_conflict':
            lines.append(f'- {sid_to_gene[d["suggestion_a"]]} / {sid_to_gene[d["suggestion_b"]]}: {d["reason"]}.')
    lines += ['', '## Avaliação por gene','']
    for c in cases:
        lines += [f'### {c["gene"]} ({c["feature_id"]})', '',
                  f'- Atual: `{c["current_location"]}`, fita {c["strand"]}, {c["metrics"]["length_nt"]} nt. Sinais: {", ".join(c["flags"]) or "nenhum sinal intrínseco; limites ainda avaliados"}.',
                  f'- HSPs core_nt: {c["core_hit_count"]}. Detalhes em core_hits.tsv; não usados isoladamente para fixar limites.']
        lines.append('- Vizinhança na ordem genômica: '+('; '.join(f'{n["relationship"]}: {n["gene"]} `{n["location"]}`' for n in c['neighbors']))+'.')
        for end,label in [('5','início 5′'),('3','término 3′')]:
            ev=c['evidence_'+end]
            votes=', '.join(f'{delta:+d} nt ({count} ref.)' for delta,count in ((int(k),v) for k,v in ev['reference_delta_votes'].items())) or 'sem extremidade de referência alinhada'
            lines.append(f'- Suporte ao {label}: **{ev["status"]}**; projeções relativas à coordenada atual, na direção biológica: {votes}. Acessos: {", ".join(ev["accessions"]) or "nenhum"}.')
            if ev['protein_hsps']:
                lines.append(f'- Proteínas BLASTx com a extremidade {end}′ do sujeito alinhada e fase compatível: '+', '.join(r['accession'] for r in ev['protein_hsps'])+'. Verificar taxonomia, identidade do gene e redundância em protein_hits.tsv; não equivalem a confirmação funcional.')
        if c['selected_references']:
            lines += ['', '| Referência | Organismo | Identidade nt | Cobertura ref. | Limite conhecido 5′/3′ | Não alinhado 5′/3′ | Projeção observada |', '|---|---|---:|---:|---|---|---|']
            for r in c['selected_references']:
                lines.append(f'| {r["accession"]} | {r["organism"]} | {r["identity_pct"]}% | {r["reference_coverage_pct"]}% | {r["reference_5_known"]}/{r["reference_3_known"]} | {r["reference_5_unaligned"]}/{r["reference_3_unaligned"]} nt | {r["projected_location"] or "parcial; sem projeção completa"} |')
            lines.append('')
        if c['type']=='CDS':
            m=c['metrics']
            lines.append(f'- Tradução: tabela {m["code"]}, codon_start {m["codon_start"]}; início {m["start_codon"]} (permitido: {m["valid_start"]}); fim {m["terminal_bases"]}; status {m["stop_status"]}; {m["internal_stops"]} paradas internas; {m["length_aa"]} aa.')
            for r in c['selected_references']:
                if 'protein' in r:
                    p=r['protein']
                    lines.append(f'- Proteína local vs {r["accession"]}: identidade {p["identity_pct"]}%, cobertura da referência {p["reference_coverage_pct"]}%; resíduos não alinhados 5′/3′ na CDS atual {p["current_5_unaligned_aa"]}/{p["current_3_unaligned_aa"]}, na referência {p["reference_5_unaligned_aa"]}/{p["reference_3_unaligned_aa"]}. O alinhamento local não valida resíduos que ficaram fora dele.')
            if m['stop_status']!='complete' or 'overlap_requires_context' in c['flags']:
                options=[f'`{a["location"]}` (Δ3′/comprimento {a["delta_3_nt"]:+d} nt, cauda {a["tail"]}, {a["metrics"]["length_aa"]} aa; '+
                         ('; '.join(f'{e["neighbor"]}: sobreposição {e["old_overlap_nt"]}→{e["new_overlap_nt"]}' for e in a['overlap_effects']) or 'sem sobreposição')+')'
                         for a in c['terminal_alternatives']]
                lines.append('- Alternativas T/TA na janela de ±12 nt: '+('; '.join(options) or 'nenhuma sem parada interna')+'. São possibilidades de fase/sequência, sem evidência de processamento ou conservação suficiente para aprová-las.')
                if m['stop_status']!='complete':
                    lines.append('- O limite atual '+('permite término incompleto em T/TA, ainda sem confirmação biológica.' if m['stop_status']=='incomplete_possible' else 'não apresenta término incompleto T/TA na fase atual; possível erro de limite permanece em investigação. Não estender até a próxima parada por rotina.'))
                else:
                    lines.append('- A parada completa atual não comprova o limite; alternativas que reduzam sobreposição precisam de conservação terminal e contexto de processamento concordantes.')
        if c['type']=='tRNA':
            lines.append('- Predições estruturais sobrepostas (tRNAscan-SE mito vertebrado na sequência dobrada; ARWEN respeitando a topologia): '+('; '.join(f'{h["predictor"]}: {h["location"]}, {h["aa"]}/{h["anticodon"]}, score {h["score"]}, identidade compatível: {h["identity_compatible"]}' for h in c['structure_hits']) or 'nenhuma compatível')+'. Estruturas em cache/structure/structures.txt. Preditores compartilham pressupostos; concordância isolada não elimina ambiguidade.')
        if c['type']=='rRNA':
            lines.append('- Limitação: conservação interna e referências/amplicons parciais não definem o início e o fim; contexto dos tRNAs vizinhos e referências anotadas completas precisam concordar.')
        if c['proposed_location']:
            pm=c['proposed_metrics']; old=c['metrics']
            lines.append(f'- Proposta: `{c["proposed_location"]}`, deslocamento 5′ {c["delta_5_nt"]:+d} / 3′ {c["delta_3_nt"]:+d} nt, Δcomprimento {pm["length_nt"]-old["length_nt"]:+d} nt, {old["length_aa"]}→{pm["length_aa"]} aa; tradução alterada: {old["translation"]!=pm["translation"]}. Não cria/aumenta sobreposições. Apoios: '+', '.join(c['proposal_support'])+'.')
        else:
            lines.append('- Proposta/delta/efeito sobre tradução e vizinhos: indeterminados enquanto não houver candidato sustentado.')
        lines += [f'- Decisão: **pending**, confiança **{c["confidence"]}**. {c["reason"]}.', '']
    lines += ['## Próxima revisão','', 'Revisar em conjunto CDS/tRNA sobrepostos, confirmar extremidades com GenBank dos melhores homólogos core_nt e complementar proteínas quando a base estiver pronta. Não ampliar para reparo de sequência ou busca de genes ausentes.',
              'Fontes, hashes, ferramentas, parâmetros e status estão em manifest.json e cache/*/done.json; comandos completos em cache/*/*.command.json.']
    (out/'report.md').write_text('\n'.join(lines)+'\n')


def load_approval(args):
    out=Path(args.analysis).resolve(); manifest=read_json(out/'manifest.json')
    if filehash(out/'suggestions.json')!=manifest['suggestions_sha256'] or filehash(out/'cases.json')!=manifest['cases_sha256']:
        raise ValueError('Artefatos da análise foram alterados')
    sources=manifest['sources']
    if filehash(sources['fasta'])!=sources['fasta_sha256'] or filehash(sources['genbank'])!=sources['genbank_sha256']:
        raise ValueError('Arquivos originais mudaram desde a análise')
    record=SeqIO.read(sources['genbank'],'genbank')
    canonical={r['suggestion_id']:r for r in read_json(out/'suggestions.json')}
    with Path(args.approvals).open() as h:
        reader=csv.DictReader(h,delimiter='\t')
        if not reader.fieldnames or len(set(reader.fieldnames))!=len(reader.fieldnames):
            raise ValueError('Cabeçalho TSV inválido')
        if set(reader.fieldnames)!=set(next(iter(canonical.values()))):
            raise ValueError('Colunas do TSV não correspondem à análise')
        rows=list(reader)
    if len(rows)!=len(canonical) or len({r['suggestion_id'] for r in rows})!=len(rows):
        raise ValueError('IDs ausentes ou duplicados')
    accepted=[]
    for row in rows:
        original=canonical.get(row['suggestion_id'])
        if original is None:
            raise ValueError('Sugestão desconhecida')
        if any(row[k]!=str(original[k]) for k in original if k not in ('decision','alternative_location','justification')):
            raise ValueError('Campos imutáveis do TSV foram alterados')
        if row['decision'] not in ('pending','accept','reject'):
            raise ValueError('Decisão inválida')
        if row['alternative_location']:
            index=manifest['feature_ids'][row['feature_id']]
            parse_location(row['alternative_location'],len(record),record.annotations.get('topology')=='circular',record.features[index].location.strand)
        if row['decision']!='accept':
            continue
        index=manifest['feature_ids'][row['feature_id']]; feature=record.features[index]
        text=row['alternative_location'] or row['proposed_location']
        if not text or not row['justification'].strip():
            raise ValueError('Aceite exige coordenadas sustentadas/alternativas e justificativa')
        loc=parse_location(text,len(record),record.annotations.get('topology')=='circular',feature.location.strand)
        if loc==feature.location:
            raise ValueError('Aceite sem alteração de limite')
        if not intersection(loc,feature.location):
            raise ValueError('Alternativa não intersecta o gene original; fora do escopo de limites')
        if any(k in feature.qualifiers for k in ('transl_except','exception','ribosomal_slippage','anticodon')):
            raise ValueError('Qualificador posicional/exceção exige tratamento manual; aplicação recusada')
        m=metrics(record,feature,loc)
        if feature.type=='CDS' and (m['internal_stops'] or not m['valid_start'] or m['stop_status']=='absent' or m['ambiguous_bases']):
            raise ValueError('CDS alternativa sem início/término válido ou com paradas internas/ambiguidade')
        accepted.append((index,row,loc,m))
    if len({i for i,_,_,_ in accepted})!=len(accepted):
        raise ValueError('Alternativas conflitantes para a mesma feature')
    edited={i:loc for i,_,loc,_ in accepted}
    # Reject new/increased overlaps caused by approved edits, while preserving existing ones.
    genes=[(i,f) for i,f in enumerate(record.features) if f.type in ('CDS','rRNA','tRNA')]
    for x,(i,f) in enumerate(genes):
        for j,g in genes[x+1:]:
            if i not in edited and j not in edited: continue
            old=intersection(f.location,g.location)
            new=intersection(edited.get(i,f.location),edited.get(j,g.location))
            if new>old:
                raise ValueError(f'Conflito: sobreposição nova/aumentada {name(f)}/{name(g)} ({old}→{new})')
    # Linked gene features can be updated only when exact and unambiguous.
    linked={}
    for i,row,loc,m in accepted:
        feature=record.features[i]
        candidates=[j for j,g in enumerate(record.features) if g.type=='gene' and
                    (g.qualifiers.get('locus_tag')==feature.qualifiers.get('locus_tag') if feature.qualifiers.get('locus_tag') else
                     g.qualifiers.get('gene')==feature.qualifiers.get('gene')) and intersection(g.location,feature.location)>0]
        for j in candidates:
            if record.features[j].location!=feature.location or j in linked:
                raise ValueError('Feature gene vinculada ambígua; exige revisão manual')
            linked[j]=loc
    return record,manifest,accepted,linked


def apply(args):
    record,manifest,accepted,linked=load_approval(args)
    out=Path(args.out).resolve()
    if out.exists():
        raise ValueError('Diretório de saída já existe; não sobrescrever')
    if not accepted:
        raise ValueError('Nenhuma alteração aceita; nenhum GenBank gerado')
    before=copy.deepcopy(record); history=[]
    cases={c['feature_id']:c for c in read_json(Path(args.analysis)/'cases.json')}
    for index,row,loc,m in accepted:
        feature=record.features[index]; oldloc=location_text(feature.location); oldmetrics=metrics(record,feature)
        oldqual=copy.deepcopy(feature.qualifiers); feature.location=loc
        if feature.type=='CDS': feature.qualifiers['translation']=[m['translation']]
        history.append({'suggestion_id':row['suggestion_id'],'feature_id':row['feature_id'],'gene':name(feature),
                        'old_location':oldloc,'new_location':location_text(loc),'old_metrics':oldmetrics,'new_metrics':m,
                        'old_qualifiers':oldqual,'new_qualifiers':feature.qualifiers,'justification':row['justification'],
                        'coordinate_source':'user_alternative' if row['alternative_location'] else 'analysis_proposal',
                        'analysis_id':manifest['analysis_id'],
                        'evidence':{k:v for k,v in cases.get(row['feature_id'],{}).items() if k in ('evidence_5','evidence_3','proposal_support')}})
    for index,loc in linked.items():
        old=location_text(record.features[index].location); record.features[index].location=loc
        history.append({'feature_index':index,'type':'linked_gene','old_location':old,'new_location':location_text(loc)})
    if record.seq!=before.seq: raise ValueError('Sequência mudou')
    changed={i for i,_,_,_ in accepted}|set(linked)
    for i,(a,b) in enumerate(zip(before.features,record.features)):
        if i not in changed and (a.location!=b.location or a.qualifiers!=b.qualifiers):
            raise ValueError('Feature não aprovada alterada')
    # Serialize and parse before committing any output.
    stream=io.StringIO(); SeqIO.write(record,stream,'genbank')
    serialized=stream.getvalue(); reread=SeqIO.read(io.StringIO(serialized),'genbank')
    if reread.seq!=before.seq or len(reread.features)!=len(record.features):
        raise ValueError('Round-trip GenBank inválido')
    for a,b in zip(record.features,reread.features):
        if a.location!=b.location or a.qualifiers!=b.qualifiers:
            raise ValueError('Round-trip alterou features/atributos')
    out.mkdir(parents=True)
    (out/'curated.gb').write_text(serialized)
    (out/'approvals.tsv').write_bytes(Path(args.approvals).read_bytes())
    write_json(out/'history.json',history)
    (out/'history.jsonl').write_text(''.join(json.dumps(r,ensure_ascii=False)+'\n' for r in history))
    table(out/'history.tsv',[{k:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v for k,v in h.items()} for h in history],
          ['suggestion_id','feature_id','gene','old_location','new_location','old_metrics','new_metrics','old_qualifiers','new_qualifiers','justification','coordinate_source','analysis_id','evidence','feature_index','type'])
    write_json(out/'provenance.json',{'analysis_id':manifest['analysis_id'],'analysis_directory':str(Path(args.analysis).resolve()),'sources':manifest['sources'],
                                    'approval_sha256':filehash(args.approvals),'output_sha256':filehash(out/'curated.gb'),
                                    'utc':datetime.now(timezone.utc).isoformat(),'version':__version__})
    print(f'{len(accepted)} alterações aprovadas aplicadas em {out}; sequência preservada.')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='command',required=True)
    p=sub.add_parser('analyze')
    p.add_argument('--fasta',required=True); p.add_argument('--genbank',required=True); p.add_argument('--out',required=True)
    p.add_argument('--core-nt'); p.add_argument('--protein-db'); p.add_argument('--protein-pending',action='store_true')
    p.add_argument('--core-accession-list',help='Painel explícito de acessos para busca dirigida na core_nt')
    p.add_argument('--taxid-list',help='Taxids explícitos, incluindo descendentes; usado nas buscas sem painel de acessos')
    p.add_argument('--discover-references',action=argparse.BooleanOptionalAction,default=True,
                   help='Descobrir candidatos em toda a core_nt com descendentes explícitos do grupo taxonômico')
    p.add_argument('--discovery-mode',choices=['full-taxonomic','quick-sample'],default='full-taxonomic')
    p.add_argument('--taxon-root',type=int,default=8292)
    p.add_argument('--taxonomy-sqlite')
    p.add_argument('--discovery-volumes',type=int,default=8,help='Somente quick-sample, explicitamente incompleto')
    p.add_argument('--discovery-timeout',type=int,default=0,help='0 = sem limite; em quick-sample, 0 usa 150s por volume')
    p.add_argument('--discovery-workers',type=int,default=2)
    p.add_argument('--discovery-retry-pending',action='store_true',help='Repetir somente volumes incompletos, sem repetir os concluídos')
    p.add_argument('--max-discovered-references',type=int,default=48)
    p.add_argument('--fetch-reference-annotations',action=argparse.BooleanOptionalAction,default=True)
    p.add_argument('--target-taxon',default='',help='Nome científico para proximidade taxonômica; não inferir a partir de IDs ambíguos')
    p.add_argument('--compare-with',help='Análise anterior preservada para comparar propostas')
    p.add_argument('--reference-genbank',action='append',default=[])
    p.add_argument('--cache-from',help='Copiar cache verificado de outra análise, preservando revisão anterior')
    p.add_argument('--flank',type=int,default=150); p.add_argument('--threads',type=int,default=8)
    for cmd in ('validate-approvals','apply'):
        p=sub.add_parser(cmd); p.add_argument('--analysis',required=True); p.add_argument('--approvals',required=True)
        if cmd=='apply': p.add_argument('--out',required=True)
    args=parser.parse_args()
    try:
        if args.command=='analyze':
            if args.flank<12 or args.threads<1: raise ValueError('flank ≥12 e threads ≥1 exigidos')
            if args.discovery_timeout<0 or min(args.discovery_volumes,args.discovery_workers,args.max_discovered_references)<1:
                raise ValueError('Limites de descoberta devem ser positivos')
            analyze(args)
        elif args.command=='apply': apply(args)
        else:
            if (Path(args.analysis)/'consolidated_manifest.json').exists():
                from .consolidate_079 import validate_review
                accepted=validate_review(Path(args.analysis),Path(args.approvals))
                print(f'Revisão consolidada válida: {accepted} unidades aceitas; nenhuma anotação escrita.')
                return
            record,_,accepted,linked=load_approval(args)
            print(f'Aprovações válidas: {len(accepted)} alterações aceitas; {len(linked)} features gene vinculadas. Nenhuma escrita.')
            for index,row,loc,new_metrics in accepted:
                feature=record.features[index]
                print(f'{row["suggestion_id"]} {name(feature)}: {location_text(feature.location)} → {location_text(loc)}; '
                      f'{len(feature)} → {len(loc)} nt; status de término {new_metrics.get("stop_status","não aplicável")}')
    except (ValueError,OSError,subprocess.CalledProcessError) as exc:
        parser.exit(2,f'Erro: {exc}\n')


if __name__=='__main__': main()
