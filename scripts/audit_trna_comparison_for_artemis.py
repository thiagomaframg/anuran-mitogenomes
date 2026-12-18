#!/usr/bin/env python3
"""Audit existing tRNA annotations/predictions without rerunning predictors."""
from pathlib import Path
import csv, re, hashlib
from Bio import SeqIO
from Bio.Seq import Seq

ROOT=Path(__file__).resolve().parents[1]
SAMPLES={
79:('Sphaenorhynchus palustris','artemis_ready/all_species/079_Sphaenorhynchus_palustris.gb','artemis_ready/all_species/079_Sphaenorhynchus_palustris.fasta','CIRCULAR_SUPPORTED'),
164:('Chiasmocleis schubarti','artemis_ready/all_species/164_Chiasmocleis_schubarti.gb','artemis_ready/all_species/164_Chiasmocleis_schubarti.fasta','TOPOLOGY_UNRESOLVED'),
211:('Trachycephalus mesophaeus','artemis_ready/all_species/211_Trachycephalus_mesophaeus.gb','artemis_ready/all_species/211_Trachycephalus_mesophaeus.fasta','TOPOLOGY_UNRESOLVED'),
230:('Nyctimantis brunoi','artemis_ready/all_species/230_Nyctimantis_brunoi.gb','artemis_ready/all_species/230_Nyctimantis_brunoi.fasta','TOPOLOGY_UNRESOLVED'),
269:('Chiasmocleis gnoma','artemis_ready/all_species/269_Chiasmocleis_gnoma.gb','artemis_ready/all_species/269_Chiasmocleis_gnoma.fasta','TOPOLOGY_UNRESOLVED'),
283:('Phyllodytes maculosus',None,None,'FRAGMENTED_TOPOLOGY_UNRESOLVED'),
284:('Phyllodytes melanomystax','artemis_ready/all_species/284_Phyllodytes_melanomystax.gb','artemis_ready/all_species/284_Phyllodytes_melanomystax.fasta','TOPOLOGY_UNRESOLVED'),
322:('Thoropa miliaris','artemis_ready/sample322_original_order/Thoropa_miliaris_sample322_original_order_for_Artemis.gb','artemis_ready/sample322_original_order/Thoropa_miliaris_sample322_original_order_for_Artemis.fasta','TOPOLOGY_UNRESOLVED'),
341:('Dasypops schirchi','artemis_ready/all_species/341_Dasypops_schirchi.gb','artemis_ready/all_species/341_Dasypops_schirchi.fasta','CIRCULAR_SUPPORTED'),
342:('Stereocyclops incrassatus','artemis_ready/all_species/342_Stereocyclops_incrassatus.gb','artemis_ready/all_species/342_Stereocyclops_incrassatus.fasta','CIRCULAR_SUPPORTED'),
348:('Chiasmocleis veracruz','artemis_ready/all_species/348_Chiasmocleis_veracruz.gb','artemis_ready/all_species/348_Chiasmocleis_veracruz.fasta','TOPOLOGY_UNRESOLVED'),
355:('Stereocyclops histrio','artemis_ready/all_species/355_Stereocyclops_histrio.gb','artemis_ready/all_species/355_Stereocyclops_histrio.fasta','CIRCULAR_SUPPORTED')}
CAN=['Phe','Val','Leu1','Leu2','Ile','Gln','Met','Trp','Ala','Asn','Cys','Tyr','Ser1','Ser2','Asp','Lys','Gly','Arg','His','Glu','Thr','Pro']
def norm(x):
    x=x.replace('tRNA-','').replace('trn','').replace('tRNA_','')
    one={'F':'Phe','V':'Val','I':'Ile','Q':'Gln','M':'Met','W':'Trp','A':'Ala','N':'Asn','C':'Cys','Y':'Tyr','D':'Asp','K':'Lys','G':'Gly','R':'Arg','H':'His','E':'Glu','T':'Thr','P':'Pro'}
    if x in one: return one[x]
    if x in ('Leu','L'): return 'Leu1'
    if x in ('Ser','S'): return 'Ser1'
    if x in ('Leu2','L2'): return 'Leu2'
    if x in ('L1',): return 'Leu1'
    if x in ('Ser2','S2'): return 'Ser2'
    if x in ('S1',): return 'Ser1'
    return x
def qname(f): return (f.qualifiers.get('gene') or f.qualifiers.get('product') or [''])[0]
def note_anticodon(f):
    txt=' '.join(f.qualifiers.get('note',[])+f.qualifiers.get('product',[]))
    m=re.search(r'anticodon[= ]([A-Za-z]{3})',txt,re.I)
    return m.group(1).upper() if m else 'NOT_DOCUMENTED'
def feature_rows():
    rows=[]
    for sid,(sp,gb,fa,top) in SAMPLES.items():
        if not gb: continue
        rec=SeqIO.read(ROOT/gb,'genbank'); feats=[f for f in rec.features if f.type=='tRNA']
        if not feats: feats=[f for f in rec.features if f.type=='gene' and ('trna' in ' '.join(f.qualifiers.get('gene',[])+f.qualifiers.get('product',[])).lower())]
        for f in feats:
            name=qname(f); ident=norm(name)
            if ident not in CAN: continue
            parts=list(f.location.parts); start=min(int(p.start)+1 for p in parts); end=max(int(p.end) for p in parts)
            rows.append(dict(sample=sid,species=sp,identity=ident,method='selected GenBank/previous annotation',source=gb, start=start,end=end,strand='+' if f.location.strand==1 else '-',length=len(f.extract(rec.seq)),anticodon=note_anticodon(f),status='ANNOTATED',topology=top,location=str(f.location),notes='original-order alternative used for 322' if sid==322 else ''))
    return rows
def parse_tscan(path,sid,source):
    out=[]
    for ln in Path(path).read_text(errors='ignore').splitlines():
        if not ln.strip() or ln.startswith('-') or ln.lower().startswith(('sequence','name')): continue
        m=re.match(r'\S+\s+\d+\s+(\d+)\s+(\d+)\s+(\S+)\s+(\S+)\s+\d+\s+\d+\s+([0-9.]+)',ln)
        if not m: continue
        a,b,typ,anti,score=m.groups(); a=int(a);b=int(b); ident=norm(typ)
        out.append(dict(sample=sid,species=SAMPLES[sid][0],identity=ident,method='tRNAscan-SE existing output',source=source,start=min(a,b),end=max(a,b),strand='+' if b>=a else '-',length=abs(b-a)+1,anticodon=anti,status='PREDICTED',topology=SAMPLES[sid][3],location=f'{a}..{b}',notes='score='+score))
    return out
def main():
    rows=feature_rows()
    for sid,p in [(283,'working/283_diagnostic/C013.trnascan.out'),(284,'working/284_C021_diagnostic/C021.trnascan.out'),(348,'working/348_artemis_diagnostic/C079/trnascan.out')]:
        if Path(ROOT/p).exists(): rows += parse_tscan(ROOT/p,sid,p)
    # Existing structured cross-method audits (no predictor rerun).
    for sid,p in [(79,'reports/79_arwen_trna_comparison.tsv'),(269,'reports/269_tRNA_independent_validation.tsv')]:
        if not (ROOT/p).exists(): continue
        with (ROOT/p).open() as h:
            for r in csv.DictReader(h,delimiter='\t'):
                ident=norm(r.get('trna') or r.get('gene') or r.get('amino_acid',''))
                if ident not in CAN: continue
                st=r.get('standardized_start') or r.get('original_start')
                en=r.get('standardized_end') or r.get('original_end')
                if sid==79 and not st:
                    # Existing comparison stores C003 coordinates as 1-based
                    # single intervals or semicolon-separated duplicate calls.
                    coords=r.get('C003_coordinates','').split(';')
                    for j,c in enumerate(coords,1):
                        m=re.match(r'(\d+)-(\d+)',c.strip())
                        if not m: continue
                        ident0=norm(r.get('trna',''))
                        strands=(r.get('C003_strand','?').split(';') if r.get('C003_strand') else ['?'])
                        rows.append(dict(sample=sid,species=SAMPLES[sid][0],identity=ident0+('_copy'+str(j) if len(coords)>1 else ''),method='ARWEN existing comparison',source=p,start=int(m.group(1)),end=int(m.group(2)),strand=strands[min(j-1,len(strands)-1)],length=int(m.group(2))-int(m.group(1))+1,anticodon=r.get('C003_anticodon','NOT_DOCUMENTED'),status='PREDICTED',topology=SAMPLES[sid][3],location=c,notes=r.get('interpretation','')))
                    continue
                if not st or not en: continue
                rows.append(dict(sample=sid,species=SAMPLES[sid][0],identity=ident,method='ARWEN/tRNAscan existing audit',source=p,start=int(st),end=int(en),strand=r.get('strand') or r.get('tRNAscanSE_strand','?'),length=r.get('length_nt') or r.get('length','NA'),anticodon=r.get('anticodon','NOT_DOCUMENTED'),status='PREDICTED',topology=SAMPLES[sid][3],location=f'{st}..{en}',notes='; '.join(x for x in [r.get('final_support'),r.get('secondary_structure_support')] if x)))
    out=ROOT/'reports/co784_trna_comparison.tsv'; fields=['sample','species','identity','method','source','start','end','strand','length','anticodon','status','topology','location','notes']
    with out.open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
    # Priority is documentary: no automatic boundary changes.
    priorities=[
      (79,'Pro','69-nt tRNA-Pro previously examined with circular-context tRNAscan-SE; preserve limits.'),
      (79,'Asp','duplicate calls in existing ARWEN comparison; second copy boundary-affected.'),
      (164,'ALL','selected C009 annotation transferred from candidate-specific MitoFinder; no independent structural result in current record.'),
      (211,'ALL','historical core uses gene-wrapper annotations; no typed tRNA features in Artemis copy.'),
      (230,'ALL','historical core has complete documented complement but current feature identity/structural evidence is heterogeneous.'),
      (269,'Ser1','ARWEN/tRNAscan boundary difference and overlap with adjacent tRNA-His/ND5 context.'),
      (283,'His','tRNAscan-SE anticodon NNN and low score in C013 diagnostic output; representation fragmented.'),
      (284,'ALL','repeat-associated long representation; existing tRNAscan predictions require manual structural inspection.'),
      (322,'Pro','original-order alternative restores continuous complement(224..292); current rotated copy represented this as an origin join.'),
      (348,'ALL','C079 tRNAscan predictions and provisional core features; topology unresolved and no terminal connection.'),
      (341,'ALL','MitoFinder/MiTFi boundaries retained; manual check of overlaps and raw termini.'),
      (342,'ALL','MitoFinder/MiTFi boundaries retained; manual check of overlaps and raw termini.'),
      (355,'ALL','MitoFinder/MiTFi boundaries retained; manual check of overlaps and raw termini.')]
    po=ROOT/'reports/co784_trna_manual_priority.tsv'; pf=['sample','identity_or_scope','priority','reason','method_status','action']
    with po.open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=pf,delimiter='\t');w.writeheader()
        for sid,ident,reason in priorities:
            w.writerow(dict(sample=sid,identity_or_scope=ident,priority='HIGH' if ident!='ALL' else 'MODERATE',reason=reason,method_status='EXISTING_EVIDENCE_ONLY',action='Inspect sequence/structure and overlaps in Artemis; do not change boundaries automatically.'))
    # Export annotated sequence + flanks for each explicitly prioritized identity.
    exp=ROOT/'reports/trna_inspection'; exp.mkdir(exist_ok=True)
    for sid,ident,_ in priorities:
        if ident=='ALL':
            candidates=[r for r in rows if r['sample']==sid and r['method'].startswith('selected')]
        else:
            candidates=[r for r in rows if r['sample']==sid and r['identity']==ident and r['method'].startswith('selected')]
            if sid==79 and ident=='Asp':
                # Preserve the existing ARWEN duplicate call as a separate
                # export; it is not a validated final feature.
                candidates += [r for r in rows if r['sample']==sid and r['identity'].startswith('Asp_copy')]
        if not candidates or not SAMPLES[sid][2]: continue
        rec=SeqIO.read(ROOT/SAMPLES[sid][2],'fasta'); seq=str(rec.seq).upper(); n=len(seq)
        for idx,r0 in enumerate(candidates,1):
            outident=r0['identity'] if ident=='ALL' else r0['identity']
            a=int(r0['start']);b=int(r0['end']); strand=r0['strand']
            raw=seq[a-1:b]
            if strand=='-': raw=str(Seq(raw).reverse_complement())
            fl=50; raw_left=a-fl; raw_right=b+fl
            if SAMPLES[sid][3]=='CIRCULAR_SUPPORTED' and (raw_left<1 or raw_right>n):
                window=''.join(seq[(pos-1)%n] for pos in range(raw_left,raw_right+1))
                left_label=f'{raw_left}..{raw_right} (wrapped modulo {n})'
            else:
                left=max(1,raw_left); right=min(n,raw_right); window=seq[left-1:right]
                left_label=f'{left}..{right}'
            if strand=='-': window=str(Seq(window).reverse_complement())
            stem=f'{sid}_{outident}_{idx}' if ident=='ALL' else f'{sid}_{outident}'
            (exp/(stem+'.fasta')).write_text(f'>{stem} annotated_5to3\n{raw}\n> {stem}_flanked genomic_{left_label} strand={strand}\n{window}\n')
            (exp/(stem+'.tsv')).write_text('sample\tidentity\tgenomic_start\tgenomic_end\tstrand\tannotated_length\tflank_context\ttopology\n'+f'{sid}\t{outident}\t{a}\t{b}\t{strand}\t{len(raw)}\t{left_label}\t{SAMPLES[sid][3]}\n')
    md=ROOT/'reports/co784_trna_comparison.md'
    md.write_text('# tRNA comparison for manual Artemis curation\n\nNo tRNA predictor was rerun. The comparison integrates selected GenBank/GFF annotations and existing ARWEN/tRNAscan-SE/MiTFi reports. `NOT_DOCUMENTED` means that a method-specific anticodon or boundary was not present in the preserved artifacts; it is not evidence of absence.\n\n322 is represented here by the original-order alternative, which is recommended for manual inspection but does not replace the current central/package representation.\n\nThe priority table is `reports/co784_trna_manual_priority.tsv`; sequence exports with 5′→3′ orientation and flanks are under `reports/trna_inspection/`.\n\nFor 79, tRNA-Pro is retained as a 69-nt feature; the existing tRNAscan-SE context audit supports the complete circular-context call. No limits were changed.\n')
    print('comparison rows',len(rows),'exports',len(list(exp.glob('*.fasta'))))
if __name__=='__main__': main()
