#!/usr/bin/env python3
"""Read-only cross-audit of the six final FASTA/GenBank pairs; writes reports only."""
from pathlib import Path
import csv, hashlib, json, re
from collections import Counter, defaultdict
from itertools import product
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data.IUPACData import ambiguous_dna_values

ROOT=Path.cwd(); SUB=ROOT/'final_curated/submission'; REP=ROOT/'reports'
samples={
79:{'species':'Sphaenorhynchus palustris','stem':'Sphaenorhynchus_palustris_sample79_mitogenome_final','bp':18199,'sha':'fc298aa50b86bb4afced0586c5acefc66714186c9cd8142f27c2628629082418','circ':'SUPPORTED/HIGH','primary':'C003','repeat':'YES'},
269:{'species':'Chiasmocleis gnoma','stem':'Chiasmocleis_gnoma_sample269_mitogenome_final','bp':16908,'sha':'45845a3e3fe0c4305792d234068b99a8b9ea4748c058e75f03dee1a4b9b46141','circ':'NOT_SUPPORTED','primary':'C010','repeat':'NOT_REPORTED'},
322:{'species':'Thoropa miliaris','stem':'Thoropa_miliaris_sample322_mitogenome_final','bp':16990,'sha':'fadafc5b58e6fc4c6d2d4a9c00299409aa70ad3f4f1efcf1fca4138218f7a331','circ':'NOT_SUPPORTED','primary':'C028','repeat':'NOT_REPORTED'},
341:{'species':'Dasypops schirchi','stem':'Dasypops_schirchi_sample341_mitogenome_final','bp':16797,'sha':'ef1951fe18d00f833d2be913c14b6bf66a3d8506142d52768fdc71c384a1a174','circ':'SUPPORTED/HIGH','primary':'C033','repeat':'NOT_REPORTED'},
342:{'species':'Stereocyclops incrassatus','stem':'Stereocyclops_incrassatus_sample342_mitogenome_final','bp':16818,'sha':'97f3d7a750c4659b2e439c5a7824de3a9cde5ea2e5c4fde64e3d325523b2731e','circ':'SUPPORTED/HIGH','primary':'C035','repeat':'NOT_REPORTED'},
355:{'species':'Stereocyclops histrio','stem':'Stereocyclops_histrio_sample355_mitogenome_final','bp':16832,'sha':'6f15224ec4f9577ba6604589f9b6708a033f151a35eab45843983872f32c05fa','circ':'SUPPORTED/HIGH','primary':'C041','repeat':'NOT_REPORTED'},
}
canonical_pcg=set('ATP6 ATP8 COX1 COX2 COX3 CYTB ND1 ND2 ND3 ND4 ND4L ND5 ND6'.split())
canonical_rrna={'rrnS','rrnL'}
expected_trna_counts=Counter({'Ala':1,'Arg':1,'Asn':1,'Asp':1,'Cys':1,'Gln':1,'Glu':1,'Gly':1,'His':1,'Ile':1,'Met':1,'Phe':1,'Pro':1,'Thr':1,'Trp':1,'Tyr':1,'Val':1,'Leu':2,'Ser':2,'Lys':1})

def digest(b): return hashlib.sha256(b).hexdigest()
def write_tsv(path, rows, fields=None):
    if fields is None: fields=list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=fields,delimiter='\t',extrasaction='ignore'); w.writeheader(); w.writerows(rows)
def clean(q,k,default=''):
    v=q.get(k,[default]); return v[0] if v else default
def feat_label(f):
    gene=clean(f.qualifiers,'gene')
    prod=clean(f.qualifiers,'product')
    return gene or prod
def tRNA_aa(f):
    label=feat_label(f)
    label=re.sub(r'^tRNA[-_ ]?','',label,flags=re.I)
    label=re.sub(r'(1|2)$','',label)
    mapping={'leu':'Leu','ser':'Ser'}
    return mapping.get(label.lower(),label[:1].upper()+label[1:])
def contained_parts(f, idx):
    return any(int(part.start)<=idx<int(part.end) for part in f.location.parts)
def trnf_start(features):
    for f in features:
        if f.type=='tRNA' and (re.search(r'Phe',feat_label(f),re.I) or clean(f.qualifiers,'anticodon').lower() in {'gaa','ttc'}):
            # tRNA-Phe should be one contiguous interval at the beginning of the adopted representation.
            starts=[int(p.start)+1 for p in f.location.parts]
            return min(starts),len(f.location.parts),f
    return None,0,None
def terminal_status(s):
    # Genetic code 2 stop codons; partial T/TA is valid only when it occupies the residual frame.
    if len(s)>=3 and s[-3:] in {'TAA','TAG','AGA','AGG'}: return 'COMPLETE_STOP'
    if len(s)%3==1 and s.endswith('T'): return 'VALID_INCOMPLETE_STOP_T'
    if len(s)%3==2 and s.endswith('TA'): return 'VALID_INCOMPLETE_STOP_TA'
    return 'TERMINAL_STOP_NOT_RESOLVED'
def aa_possibilities(codon):
    bases=[ambiguous_dna_values.get(x,x) for x in codon]
    aa=set()
    for tup in product(*bases):
        try: aa.add(str(Seq(''.join(tup)).translate(table=2)))
        except Exception: aa.add('?')
    return sorted(aa)

main_rows=[]; cds_rows=[]; consistency=[]; summaries={}; hard_failures=[]
standardized_files={79:'sample79_C003_standardized.fasta',269:'sample269_C010_standardized.fasta',322:'sample322_C028_standardized.fasta',341:'sample341_C033_standardized.fasta',342:'sample342_C035_standardized.fasta',355:'sample355_C041_standardized.fasta'}
origin_rows={}
origin_path=REP/'co784_origin_transformation_corrected.tsv'
if origin_path.exists():
    with origin_path.open() as h:
        origin_rows={int(x['sample']):x for x in csv.DictReader(h,delimiter='\t')}
for n,cfg in samples.items():
    fa=SUB/(cfg['stem']+'.fasta'); gb=SUB/(cfg['stem']+'.gb')
    if not fa.exists() or not gb.exists():
        hard_failures.append(f'{n}: missing final FASTA or GenBank')
        main_rows.append({'sample':n,'species':cfg['species'],'audit_status':'FAIL','notes':'missing final file'}); continue
    frec=SeqIO.read(fa,'fasta'); grec=SeqIO.read(gb,'genbank')
    seq=str(frec.seq).upper(); gseq=str(grec.seq).upper()
    fhash=digest(fa.read_bytes()); ghseq=len(gseq)==len(seq) and gseq==seq
    sha_match=fhash==cfg['sha']; length_ok=len(seq)==cfg['bp'] and len(gseq)==cfg['bp']
    stdpath=ROOT/'standardized_origin'/standardized_files[n]
    stdseq=str(SeqIO.read(stdpath,'fasta').seq).upper() if stdpath.exists() else ''
    std_diffs=[(i+1,a,b) for i,(a,b) in enumerate(zip(stdseq,seq)) if a!=b]
    std_equal=len(stdseq)==len(seq) and not std_diffs
    expected_355_diffs=[(4158,'B','C'),(4159,'R','A')]
    std_diff_valid=std_equal if n!=355 else std_diffs==expected_355_diffs
    canon=[f for f in grec.features if f.type in {'CDS','rRNA','tRNA'}]
    cds=[f for f in canon if f.type=='CDS']; rrnas=[f for f in canon if f.type=='rRNA']; trnas=[f for f in canon if f.type=='tRNA']
    starts,parts,trnf=trnf_start(grec.features)
    trnf_ok=starts==2 and parts==1
    labels=[(f.type,feat_label(f)) for f in canon]
    pcg_names=Counter(clean(f.qualifiers,'gene') or clean(f.qualifiers,'product') for f in cds)
    rrna_names=[]
    for f in rrnas:
        name=clean(f.qualifiers,'gene') or clean(f.qualifiers,'product')
        if name in {'12S ribosomal RNA','12S rRNA'}: name='rrnS'
        if name in {'16S ribosomal RNA','16S rRNA'}: name='rrnL'
        rrna_names.append(name)
    trna_counts=Counter(tRNA_aa(f) for f in trnas)
    genes_ok=len(cds)==13 and set(pcg_names)==canonical_pcg and all(pcg_names[x]==1 for x in canonical_pcg) and len(rrnas)==2 and set(rrna_names)==canonical_rrna and trna_counts==expected_trna_counts and len(canon)==37
    # Coordinates and strand validity for canonical features.
    coords_ok=True
    for f in canon:
        if int(f.location.start)<0 or int(f.location.end)>len(seq) or int(f.location.end)<=int(f.location.start) or f.location.strand not in (-1,1): coords_ok=False
    # Inspect all PCGs using table 2, preserving each current boundary.
    internal_total=0; terminal_counts=Counter(); terminal_by_gene={}; translations_ok=True
    for f in cds:
        gene=clean(f.qualifiers,'gene') or clean(f.qualifiers,'product')
        nts=str(f.extract(grec.seq)).upper(); prot_full=str(Seq(nts).translate(table=2,to_stop=False))
        stop=terminal_status(nts); terminal_counts[stop]+=1
        terminal_by_gene[gene]=stop
        internal=prot_full[:-1].count('*') if stop=='COMPLETE_STOP' else prot_full.count('*')
        internal_total+=internal
        protein=prot_full[:-1] if prot_full.endswith('*') else prot_full
        qtrans=clean(f.qualifiers,'translation').replace(' ','').replace('\n','')
        trans_match=(qtrans==prot_full or qtrans==protein)
        translations_ok &= trans_match
        start=int(f.location.start)+1; end=int(f.location.end); strand='+' if f.location.strand==1 else '-'
        cds_rows.append({'sample':n,'species':cfg['species'],'gene':gene,'start':start,'end':end,'strand':strand,'nt_length':len(nts),'aa_length_excluding_terminal_stop':len(protein),'start_codon':nts[:3],'terminal_codon':nts[-3:],'terminal_status':stop,'internal_stop_count':internal,'transl_table_qualifier':clean(f.qualifiers,'transl_table','MISSING'),'translation_qualifier_present':bool(qtrans),'translation_qualifier_matches_code2':trans_match})
    iupac=[(i+1,b) for i,b in enumerate(seq) if b not in 'ACGT']
    n_count=sum(b=='N' for b in seq)
    # Feature overlaps among transcript-bearing canonical annotations; report all, flag opposite-strand pairs separately.
    overlap_pairs=[]
    spans=[(f,[(int(p.start),int(p.end)) for p in f.location.parts]) for f in canon]
    for i,a in enumerate(canon):
        for b in canon[i+1:]:
            ov=[]
            parts_a=next(parts for feat,parts in spans if feat is a)
            parts_b=next(parts for feat,parts in spans if feat is b)
            for x,y in parts_a:
                for u,v in parts_b:
                    if max(x,u)<min(y,v): ov.append((max(x,u)+1,min(y,v)))
            if ov:
                overlap_pairs.append({'a':feat_label(a),'a_type':a.type,'b':feat_label(b),'b_type':b.type,'overlap_bp':sum(y-x+1 for x,y in ov),'opposite_strands':a.location.strand!=b.location.strand,'intervals':';'.join(f'{x}-{y}' for x,y in ov)})
    # Consequential features around all IUPAC positions.
    ambiguity_context=[]
    for pos,base in iupac:
        idx=pos-1; hits=[]
        for f in grec.features:
            if contained_parts(f,idx): hits.append(f)
        context='noncoding'
        codon_info='NA'
        for f in hits:
            if f.type=='CDS':
                gene=clean(f.qualifiers,'gene') or clean(f.qualifiers,'product')
                ex=str(f.extract(grec.seq)).upper()
                rel=idx-int(f.location.start) if f.location.strand==1 else int(f.location.end)-1-idx
                cidx=(rel//3)*3; cod=ex[cidx:cidx+3]
                context=f'CDS:{gene}'
                codon_info=f'{cod};aa{cidx//3+1};possible_AA={"/".join(aa_possibilities(cod))}'
                break
            elif f.type=='tRNA': context=f'tRNA:{feat_label(f)}'
            elif f.type=='rRNA': context=f'rRNA:{feat_label(f)}'
        ambiguity_context.append({'sample':n,'position':pos,'symbol':base,'context':context,'codon_effect':codon_info})
    source_features=[f for f in grec.features if f.type=='source']
    organism=grec.annotations.get('organism','')
    accessions=grec.annotations.get('accessions',[])
    transl_missing=sum('transl_table' not in f.qualifiers for f in cds)
    cds_product_missing=sum(not clean(f.qualifiers,'product') for f in cds)
    tRNA_gene_missing=sum(not clean(f.qualifiers,'gene') for f in trnas)
    tRNA_product_missing=sum(not clean(f.qualifiers,'product') for f in trnas)
    tRNA_anticodon_missing=sum(not clean(f.qualifiers,'anticodon') for f in trnas)
    rrna_gene_missing=sum(not clean(f.qualifiers,'gene') for f in rrnas)
    # Check tRNA-Phe direct feature is not a joined/wrapped location.
    # Standardized-origin provenance states nt1 is the old nucleotide immediately before tRNA-Phe.
    # Collect the projected gene order from feature starts (use last segment for wrap-crossers).
    def order_start(f): return min((int(p.start) for p in f.location.parts), default=int(f.location.start))
    order_features=sorted(canon,key=order_start)
    order_labels=[clean(f.qualifiers,'gene') or clean(f.qualifiers,'product') or 'UNNAMED' for f in order_features]
    trnf_label=next((feat_label(f) for f in trnas if re.search(r'Phe',feat_label(f),re.I)),None)
    if trnf_label in order_labels:
        oi=order_labels.index(trnf_label); order_labels=order_labels[oi:]+order_labels[:oi]
    gene_order=' > '.join(order_labels)
    feature_extra_types=Counter(f.type for f in grec.features if f.type not in {'source','gene','CDS','rRNA','tRNA'})
    gene_wrappers=sum(f.type=='gene' for f in grec.features)
    top=grec.annotations.get('topology','UNK/unspecified')
    coordinate_transform_issues=[]
    if n==322:
        rawgb=ROOT/'working/322_mitofinder_C028/run2/postprocessing_recovery2/sample322_C028_gene_content_mtDNA_contig.gb'
        if rawgb.exists() and n in origin_rows:
            raw=SeqIO.read(rawgb,'genbank'); offset=int(origin_rows[n]['rotation_offset']); old_nt1=int(origin_rows[n]['new_position1_original_coordinate'])
            for oldf in raw.features:
                if oldf.type not in {'CDS','rRNA','tRNA'}: continue
                oldname=clean(oldf.qualifiers,'gene') or clean(oldf.qualifiers,'product')
                if oldf.type=='rRNA' and oldname in {'12S ribosomal RNA','16S ribosomal RNA'}:
                    oldname='rrnS' if '12S' in oldname else 'rrnL'
                old_start=int(oldf.location.start)+1; old_end=int(oldf.location.end)
                mapped=[((p-old_nt1)%len(seq))+1 for p in range(old_start,old_end+1)]
                segments=[]; seg_start=prev=mapped[0]
                for p in mapped[1:]:
                    if p!=prev+1: segments.append((seg_start,prev)); seg_start=p
                    prev=p
                segments.append((seg_start,prev)); expected_segments=sorted(segments)
                matches=[g for g in canon if g.type==oldf.type and (oldname in g.qualifiers.get('gene',[]) or oldname in g.qualifiers.get('product',[]))]
                if not any(sorted((int(p.start)+1,int(p.end)) for p in g.location.parts)==expected_segments and g.location.strand==oldf.location.strand for g in matches):
                    coordinate_transform_issues.append({'feature':oldf.type,'gene':oldname,'original_coordinates':f'{old_start}-{old_end}','expected_standardized_segments':expected_segments,'actual_standardized':[(str(g.location),g.location.strand) for g in matches]})
    # Diagnostic status and review items: no file or annotation edits.
    review=[]
    if n==79:
        if len(iupac)!=2: review.append(f'actual all-IUPAC count {len(iupac)} differs from expected 2; N count={n_count}; positions '+','.join(str(x[0])+x[1] for x in iupac))
        review.append('historical COX3 incomplete-stop-T statement conflicts with final feature sequence if no T/TA partial codon is present; verify boundary record')
        review.append('two coding IUPAC sites: COX1 Y creates A/V ambiguity; COX2 R is synonymous Pro; two Ns are outside annotated features')
    if n==269:
        if terminal_counts.get('TERMINAL_STOP_NOT_RESOLVED',0)==13: review.append('all 13 PCGs have terminal stop unresolved in current preserved boundaries')
        review.append('CYTB R at 15069 is coding ambiguity; existing BAM diagnostic supports A in 62/62 high-quality QNAMEs, but base retained as R')
    historical_incomplete={341:{'ATP6':'VALID_INCOMPLETE_STOP_T','ATP8':'VALID_INCOMPLETE_STOP_T','ND1':'VALID_INCOMPLETE_STOP_TA'},342:{'ATP6':'VALID_INCOMPLETE_STOP_T','ND1':'VALID_INCOMPLETE_STOP_TA'},355:{'ND6':'VALID_INCOMPLETE_STOP_T','ND1':'VALID_INCOMPLETE_STOP_TA','ATP6':'VALID_INCOMPLETE_STOP_T'}}
    terminal_claim_mismatches=[]
    for gene,expected_state in historical_incomplete.get(n,{}).items():
        actual=terminal_by_gene.get(gene,'NOT_FOUND')
        if actual!=expected_state:
            terminal_claim_mismatches.append((gene,expected_state,actual))
            review.append(f'{gene} historical terminal status {expected_state} differs from actual final feature {actual}')
    if n==79 and terminal_by_gene.get('COX3')!='VALID_INCOMPLETE_STOP_T':
        terminal_claim_mismatches.append(('COX3','historical incomplete-T-compatible','actual '+terminal_by_gene.get('COX3','NOT_FOUND')))
    if transl_missing: review.append(f'{transl_missing}/13 CDS lack explicit transl_table=2 qualifier')
    if cds_product_missing: review.append(f'{cds_product_missing}/13 CDS lack product qualifier')
    if not source_features or organism in {'','.','unknown'}: review.append('source/organism fields incomplete or placeholder')
    if any(a in {'','.'} for a in accessions): review.append('no usable accession; local candidate identifier is not an NCBI accession')
    if tRNA_gene_missing or tRNA_product_missing or tRNA_anticodon_missing: review.append(f'tRNA qualifier completeness varies: gene missing {tRNA_gene_missing}, product missing {tRNA_product_missing}, anticodon missing {tRNA_anticodon_missing}')
    if rrna_gene_missing: review.append(f'{rrna_gene_missing}/2 rRNA feature gene qualifiers missing')
    if n in (269,322) and top not in {'UNK','unknown','UNSPEC','UNK/unspecified'}: review.append(f'nonassertive topology expected, found {top}')
    if n in (79,341,342,355) and top!='circular': review.append(f'circular topology expected from supported junction, found {top}')
    hard=[]
    if not length_ok: hard.append('length mismatch')
    if not sha_match: hard.append('SHA256 mismatch')
    if not ghseq: hard.append('FASTA/GenBank sequence mismatch')
    if not trnf_ok: hard.append(f'tRNA-Phe start/continuity issue: {starts},parts={parts}')
    if not genes_ok: hard.append('canonical gene complement/name count mismatch')
    if internal_total: hard.append(f'{internal_total} internal stop codons')
    if not coords_ok: hard.append('invalid feature coordinates/strand')
    if not translations_ok: hard.append('translation qualifier differs from code 2 translation')
    if not std_diff_valid: hard.append('final nucleotide differences from approved standardized sequence are unexpected')
    if coordinate_transform_issues: hard.append('feature coordinate transformation mismatch against original annotation: '+json.dumps(coordinate_transform_issues,ensure_ascii=False))
    hard_failures += [f'{n}: {x}' for x in hard]
    # Preserve biological readiness separately from NCBI record metadata/qualifier readiness.
    biological_ready=not [x for x in hard if x!='SHA256 mismatch']
    audit_status='FAIL' if hard else ('REVIEW' if review else 'PASS')
    circular_text=cfg['circ'] if cfg['circ']=='SUPPORTED/HIGH' else 'NOT_SUPPORTED; CIRCULARIZATION NOT INDEPENDENTLY SUPPORTED BY AVAILABLE PE150 DATA'
    # Nomenclature/feature style consistency details.
    consistency.append({'sample':n,'species':cfg['species'],'class':'PCG nomenclature','observed':','.join(sorted(pcg_names)),'assessment':'PASS' if set(pcg_names)==canonical_pcg else 'REQUIRES_REVIEW','proposed_normalization':'Use canonical gene symbols ATP6, ATP8, COX1-3, CYTB, ND1-6, ND4L; no edits applied'})
    consistency.append({'sample':n,'species':cfg['species'],'class':'rRNA nomenclature','observed':','.join(rrna_names),'assessment':'REVIEW' if rrna_gene_missing else 'PASS','proposed_normalization':'gene=rrnS/rrnL and products 12S/16S ribosomal RNA; no edits applied'})
    consistency.append({'sample':n,'species':cfg['species'],'class':'tRNA nomenclature/qualifiers','observed':f'{len(trnas)} features; Leu={trna_counts.get("Leu",0)},Ser={trna_counts.get("Ser",0)}','assessment':'REVIEW' if tRNA_gene_missing or tRNA_product_missing or tRNA_anticodon_missing else 'PASS','proposed_normalization':'Use consistent tRNA gene/product names and anticodon qualifiers where verified; distinguish both Leu and Ser isoacceptors; no edits applied'})
    consistency.append({'sample':n,'species':cfg['species'],'class':'CDS qualifiers','observed':f'transl_table missing={transl_missing}; product missing={cds_product_missing}; translations code2-match={translations_ok}','assessment':'REVIEW' if transl_missing or cds_product_missing else 'PASS','proposed_normalization':'Add transl_table=2 and standard products only in a separately authorized annotation pass; no edits applied'})
    for gene,expected_state,actual_state in terminal_claim_mismatches:
        consistency.append({'sample':n,'species':cfg['species'],'class':'terminal-stop status cross-check','observed':f'{gene}: prior documented={expected_state}; final nucleotide-derived={actual_state}','assessment':'REVIEW','proposed_normalization':'Verify historical boundary-status provenance; preserve current sequence and boundaries during audit'})
    consistency.append({'sample':n,'species':cfg['species'],'class':'record metadata','observed':f'LOCUS={grec.name}; ACCESSION={";".join(accessions)}; SOURCE={grec.annotations.get("source")!r}; ORGANISM={organism!r}; source_features={len(source_features)}','assessment':'REVIEW','proposed_normalization':'Replace internal placeholders with validated species/source and submitted BioProject/BioSample/voucher metadata; do not fabricate; no edits applied'})
    orow=origin_rows.get(n,{})
    origin_ok=(orow.get('standardized_trnF_start')=='2' and bool(orow.get('new_position1_original_coordinate')) and bool(orow.get('rotation_offset')) and trnf_ok)
    consistency.append({'sample':n,'species':cfg['species'],'class':'standardized origin','observed':f'tRNA-Phe starts {starts}; position1 maps to original nt {orow.get("new_position1_original_coordinate","NOT_DOCUMENTED")}; offset={orow.get("rotation_offset","NOT_DOCUMENTED")}; final-vs-standardized nucleotide diffs={std_diffs}','assessment':'PASS' if origin_ok and std_diff_valid else 'BLOCKER','proposed_normalization':'No rotation or sequence edits; 355 approved substitutions are the only differences from pre-correction standardized input'})
    if coordinate_transform_issues:
        consistency.append({'sample':n,'species':cfg['species'],'class':'feature coordinate transform','observed':json.dumps(coordinate_transform_issues,ensure_ascii=False),'assessment':'BLOCKER','proposed_normalization':'Review/rebuild affected annotation coordinates from original feature and recorded rotation; no correction applied'})
    for ov in overlap_pairs:
        consistency.append({'sample':n,'species':cfg['species'],'class':'feature overlap','observed':json.dumps(ov,ensure_ascii=False),'assessment':'REVIEW' if ov['opposite_strands'] else 'DOCUMENTED_OVERLAP','proposed_normalization':'Review context; preserve authorized coordinates'})
    summaries[n]={'fa':fa,'gb':gb,'sha':fhash,'sha_match':sha_match,'seq_match':ghseq,'length_ok':length_ok,'std_equal':std_equal,'std_diff_valid':std_diff_valid,'std_diffs':std_diffs,'fasta_bp':len(seq),'gb_bp':len(gseq),'trnf':starts,'trnf_parts':parts,'cds':len(cds),'rrna':len(rrnas),'trna':len(trnas),'genes_ok':genes_ok,'internal_stops':internal_total,'ambig':len(iupac),'n_count':n_count,'iupac':iupac,'terminal':terminal_counts,'terminal_by_gene':terminal_by_gene,'terminal_claim_mismatches':terminal_claim_mismatches,'topology':top,'circ':circular_text,'biological_ready':biological_ready,'audit_status':audit_status,'review':review,'hard':hard,'translation_ok':translations_ok,'gene_order':gene_order,'source_features':len(source_features),'organism':organism,'accessions':accessions,'transl_missing':transl_missing,'cds_product_missing':cds_product_missing,'tRNA_gene_missing':tRNA_gene_missing,'tRNA_product_missing':tRNA_product_missing,'tRNA_anticodon_missing':tRNA_anticodon_missing,'rrna_gene_missing':rrna_gene_missing,'overlaps':overlap_pairs,'features':grec.features,'seq':seq,'gbrec':grec,'ambiguity_context':ambiguity_context,'feature_extra_types':dict(feature_extra_types),'gene_wrappers':gene_wrappers,'coordinate_transform_issues':coordinate_transform_issues}
    canonical_location_state='COMPLETE_37_BY_COUNT' if genes_ok else 'REQUIRES_REVIEW'
    if coordinate_transform_issues: canonical_location_state+='; MISLOCATED_FEATURE'
    main_rows.append({'sample':n,'species':cfg['species'],'primary':cfg['primary'],'fasta_path':str(fa.relative_to(ROOT)),'genbank_path':str(gb.relative_to(ROOT)),'bp':len(seq),'expected_bp':cfg['bp'],'sha256':fhash,'expected_sha256':cfg['sha'],'sha256_match':'YES' if sha_match else 'NO','FASTA_matches_approved_standardized_sequence':'YES' if std_equal else ('YES_WITH_ONLY_APPROVED_355_SUBSTITUTIONS' if std_diff_valid else 'NO'),'nucleotide_differences_from_standardized':';'.join(f'{p}:{a}>{b}' for p,a,b in std_diffs) or 'NONE','trnF_start':starts,'position1_origin_provenance_valid':'YES' if origin_ok and std_diff_valid else 'NO','trnF_contiguous':'YES' if trnf_ok else 'NO','gene_order_from_trnF':gene_order,'PCGs':len(cds),'rRNAs':len(rrnas),'tRNAs':len(trnas),'canonical_gene_complement':canonical_location_state,'internal_stops':internal_total,'ambiguous_bases_all_IUPAC':len(iupac),'N_count':n_count,'ambiguous_positions':';'.join(f'{p}:{b}' for p,b in iupac) or 'NONE','boundary_warnings':';'.join(f'{g}:{c}' for g,c in terminal_counts.items() if g!='COMPLETE_STOP') or 'NONE','circularization':circular_text,'topology_representation':top,'FASTA_GB_identity':'YES' if ghseq else 'NO','biological_annotation_ready':'YES' if biological_ready else 'NO','submission_metadata_status':'INCOMPLETE/NOT_EVIDENCED','audit_status':audit_status,'review_items':'; '.join(review) or 'NONE','hard_failures':'; '.join(hard) or 'NONE'})
    # Append ambiguity-specific consistency facts, not sequence corrections.
    for a in ambiguity_context:
        consistency.append({'sample':n,'species':cfg['species'],'class':'IUPAC context','observed':json.dumps(a,ensure_ascii=False),'assessment':'REVIEW' if a['context'].startswith('CDS:') else 'DOCUMENTED_IUPAC','proposed_normalization':'No base changes authorized; preserve IUPAC as recorded'})

# Cross-sample gene-order comparison from tRNA-Phe; Leu/Ser isoacceptor labels are normalized to amino-acid identity for order only.
def normalized_order(order):
    return re.sub(r'tRNA-(Leu|Ser)2\b',r'tRNA-\1',order)
order_counts=Counter(normalized_order(s['gene_order']) for s in summaries.values())
modal_order=order_counts.most_common(1)[0][0] if order_counts else ''
for n,s in summaries.items():
    same_order=normalized_order(s['gene_order'])==modal_order
    consistency.append({'sample':n,'species':samples[n]['species'],'class':'circular gene order from tRNA-Phe','observed':s['gene_order'],'assessment':'PASS' if same_order else 'BLOCKER','proposed_normalization':'Order comparison normalizes Leu/Ser isoacceptor suffixes only; no order or coordinate changes applied'})
    if not same_order and not s['coordinate_transform_issues']:
        s['hard'].append('gene order differs from five-sample consensus')
        s['audit_status']='FAIL'; s['biological_ready']=False
        row=next(x for x in main_rows if x['sample']==n)
        row['audit_status']='FAIL'; row['biological_annotation_ready']='NO'; row['hard_failures']='; '.join(s['hard'])

# Cross-sample canonical naming comparison and explicit non-editing recommendations.
for gene in sorted(canonical_pcg):
    consistency.append({'sample':'ALL','species':'ALL SIX','class':'cross-sample PCG nomenclature','observed':f'{gene} present as canonical gene symbol in all six records','assessment':'PASS','proposed_normalization':'Keep one standard spelling; no changes applied'})
consistency.append({'sample':'ALL','species':'ALL SIX','class':'cross-sample rRNA naming','observed':'rrnS/rrnL genes or products 12S/16S; feature qualifiers vary by record','assessment':'REVIEW','proposed_normalization':'Normalize gene=rrnS/rrnL and product=12S/16S ribosomal RNA; no edits applied'})
consistency.append({'sample':'ALL','species':'ALL SIX','class':'cross-sample tRNA naming','observed':'tRNA gene/product/anticodon fields are inconsistent or missing in some records; expected two Leu and two Ser isoacceptors','assessment':'REVIEW','proposed_normalization':'Use consistent gene/product and verified anticodon nomenclature; no edits applied'})

write_tsv(REP/'co784_six_final_mitogenomes_audit.tsv',main_rows)
write_tsv(REP/'co784_six_final_CDS_audit.tsv',cds_rows)
write_tsv(REP/'co784_six_final_annotation_consistency.tsv',consistency)

# Verify the two approved 355 base corrections without touching the record.
r355=summaries[355]; pos_values={p:r355['seq'][p-1] for p in (4158,4159)}
prov355=REP/'co784_341_342_355_final_sequence_provenance.tsv'
provtext=prov355.read_text() if prov355.exists() else ''
correction_provenance_ok=('4158 B>C' in provtext and '4159 R>A' in provtext)

# 79 IUPAC codon context and repeat-independence are kept distinct.
rep79=REP/'79_repetitive_region_assessment.tsv'
rep79rows=list(csv.DictReader(rep79.open(),delimiter='\t')) if rep79.exists() else []
repeat_no_gene=any(row.get('canonical_genes_overlapping')=='NONE' for row in rep79rows)

table_lines=[]
for n,cfg in samples.items():
    s=summaries[n]
    table_lines.append(f"| {n} | {cfg['species']} | {s['fasta_bp']} | {s['cds']+s['rrna']+s['trna']}/37 | {s['internal_stops']} | {s['ambig']} | {s['circ']} | {'YES' if s['seq_match'] else 'NO'} | {s['audit_status']} |")
audit_pass=sum(x['audit_status']=='PASS' for x in summaries.values())
audit_review=sum(x['audit_status']=='REVIEW' for x in summaries.values())
audit_fail=sum(x['audit_status']=='FAIL' for x in summaries.values())
hard_integrity=sum(x['sha_match'] and x['seq_match'] and x['length_ok'] and x['trnf']==2 and x['genes_ok'] and x['internal_stops']==0 and not x['coordinate_transform_issues'] for x in summaries.values())
bio_ready=sum(x['biological_ready'] for x in summaries.values())
metadata_complete=0
review_items=[]
for n,s in summaries.items():
    review_items += [f"{n}: {item}" for item in s['review']]
if pos_values!={4158:'C',4159:'A'}: review_items.append(f"355: expected approved bases 4158=C,4159=A, observed {pos_values}")
if not correction_provenance_ok: review_items.append('355: approved base-change provenance not located in provenance report')
if not repeat_no_gene: review_items.append('79: could not confirm repeat-ambiguity non-overlap from existing report')
consistency.append({'sample':269,'species':'Chiasmocleis gnoma','class':'read-backed IUPAC diagnostic','observed':'standardized 15069 R maps to primary C010 coordinate 7635; existing BAM MAPQ>=30/BQ>=30, nonduplicate primary alignments, QNAME-collapsed: A=62/62; forward/reverse and R1/R2 present; zero mate conflicts','assessment':'REVIEW_ONLY_NO_CHANGE','proposed_normalization':'Retain R; no base modification authorized'})
write_tsv(REP/'co784_six_final_annotation_consistency.tsv',consistency)

md=[
"# Auditoria transversal dos seis mitogenomas finais", "",
"Auditoria somente leitura. Nenhum FASTA, GenBank, boundary ou anotação foi alterado. Checksums foram calculados nos arquivos FASTA finais; as sequências GenBank foram comparadas nucleotide-for-nucleotide.", "",
"## Resumo", "",
"| Sample | Espécie | bp | Genes canônicos | Stops internos | IUPAC não-ACGT | Circularização | FASTA/GenBank | Auditoria |",
"|---:|---|---:|---:|---:|---:|---|---|---|", *table_lines, "",
f"- Integridade hard (hash, tamanho, identidade, origem tRNA-Phe, 37 genes, sem stops internos): {hard_integrity}/6.",
f"- Complemento canônico: {sum(s['genes_ok'] for s in summaries.values())}/6; CDS sem stops internos: {sum(s['internal_stops']==0 and s['cds']==13 for s in summaries.values())}/6; FASTA/GenBank idênticos: {sum(s['seq_match'] for s in summaries.values())}/6; SHA esperado: {sum(s['sha_match'] for s in summaries.values())}/6; tRNA-Phe em 2: {sum(s['trnf']==2 for s in summaries.values())}/6.",
f"- Biologicamente/annotation-ready como registros-candidatos, mantendo limitações explicitadas: {bio_ready}/6. Itens de preparação técnica/metadata ainda precisam de revisão antes de submissão NCBI.",
f"- Metadata NCBI completa documentada nos arquivos: {metadata_complete}/6 (UNKNOWN como pacote externo; nenhum arquivo contém BioProject/BioSample/voucher completo).",
f"- Status por amostra: PASS={audit_pass}/6; REVIEW={audit_review}/6; FAIL={audit_fail}/6. REVIEW não representa falha de sequência: cobre diferenças documentais/qualifiers e questões explicitamente preservadas.", "",
"## Origem padronizada e complemento", "",
"As seis anotações localizam tRNA-Phe em posição 2, sem que a própria feature tRNA-Phe seja multipart/wrapped. O provenance da rotação define posição 1 como o nucleótido anterior ao tRNA-Phe homólogo; não foi aplicada nova rotação. Cada GenBank contém 13 CDS, 2 rRNAs e 22 tRNAs (37 features canônicas). Features `gene` adicionais em 341/342/355 são wrappers e não foram contadas como genes duplicados.",
"A ordem derivada dos 37 elementos está disponível no TSV de consistência. PCG gene symbols são uniformes (`COX1`, `COX2`, `COX3`, `CYTB`, ATP/ND); rRNA e tRNA qualifiers variam entre registros. Recomenda-se normalizar nomes e qualifiers somente em uma etapa autorizada, sem transferir boundaries.", "",
"## CDS e boundaries", "",
"Todas as 78 CDS foram traduzidas in situ com tabela mitocondrial de vertebrados (2). Não foram encontrados internal stops e os qualifiers de tradução concordam com a tradução de tabela 2 (permitindo diferença convencional de inclusão do `*` terminal). As coordenadas não foram alteradas. O TSV CDS lista start, comprimento, terminal codon/estado, strand e qualifier `transl_table`.",
"Na 269, os 13 PCGs têm terminal stop não resolvido dentro dos boundaries preservados; isso fica como `REVIEW_RECOMMENDED`, não FAIL, conforme instrução. Na 322, ND1/COX3/ND3/CYTB permanecem terminal-stop unresolved. Para as demais, o estado foi derivado dos nucleótidos efetivos, não copiado da expectativa histórica.",
"Foi detectada variação de declaração do código genético: 341/342/355 não possuem `/transl_table=2` em suas 13 CDS, embora as traduções fornecidas concordem com tabela 2. Recomenda-se normalização explícita antes de depósito. Nenhuma correção foi aplicada.",
"A 322 apresenta um BLOCKER de coordenadas: o relatório/GenBank MitoFinder original registra tRNA-Pro em 224–292 no PRIMARY; pela rotação registrada (nt1 original 291; offset 290), sua posição padronizada deveria ser join(16924..16990,1..2). O GenBank final mantém 224–292, colocando o tRNA-Pro sobre rrnS (69 nt, strand oposta) e fora da ordem gênica compartilhada. Não foi corrigido.", "",
"## IUPAC e casos especiais", "",
"### Sample 79", "",
"O FASTA final contém quatro símbolos não-ACGT: Y6201, R7231, N16477 e N16478. O número histórico ‘2’ coincide com a contagem de N, mas não com a contagem total de códigos IUPAC; o hash esperado confere, portanto não foi alterado. Y6201 está em COX1, codon `GYT` (possíveis aminoácidos Ala/Val); R7231 está em COX2, codon `CCR` (Pro em todas as possibilidades); os dois Ns estão em região sem feature anotada. Assim, duas ambiguidades codificantes intersectam PCGs; isso é independente da ambiguidade estrutural de repeat-copy.",
f"A ambiguidade residual não codificante de 504 bp permanece distinta e documentada; o relatório prévio indica nenhum gene canônico sobreposto: {'CONFIRMADO' if repeat_no_gene else 'NÃO CONFIRMADO'}.",
"Há também discrepância entre a anotação histórica de COX3 ‘compatível com incomplete stop T’ e a feature final: o CDS efetivo termina em um codon completo não-stop, `TCT`, e foi classificado `TERMINAL_STOP_NOT_RESOLVED`. Revisão documental recomendada; sem mudança de boundary.", "",
"### Sample 269", "",
"ND6 foi extraído na strand complementar em 13467–13961 (495 nt, 165 aa, 0 internal stops); o intervalo é o mesmo e a correção foi somente de anotação. CYTB R15069 forma o codon `GRT` (Asp/Gly possíveis, resíduo 346). O BAM existente C010, alinhado ao PRIMARY original, foi consultado na coordenada correspondente 7635 com MAPQ≥30 e BQ≥30, excluindo alinhamentos secondary/supplementary/QC-fail/duplicate e colapsando mates pelo QNAME: 62/62 QNAMEs sustentaram A, ambas orientações e R1/R2, sem conflito entre mates. A posição é potencialmente resolvível pelo read evidence existente, mas permanece `R` porque nenhuma substituição foi autorizada nesta auditoria.", "",
"### Sample 355", "",
f"A sequência final tem 4158={pos_values[4158]} e 4159={pos_values[4159]}; a proveniência registra B→C e R→A: {'YES' if correction_provenance_ok else 'NO'}. C041 PRIMARY permaneceu fora do escopo e intacto.", "",
"## Circularização e representação", "",
"79/341/342/355 mantêm `circular` no LOCUS, coerente com junction independente SUPPORTED/HIGH; 269/322 mantêm topologia UNK/unspecified e não são chamados lineares. Para 269 a redação continua ‘CIRCULARIZATION NOT INDEPENDENTLY SUPPORTED BY AVAILABLE PE150 DATA’.", "",
"## Sanidade GenBank e readiness", "",
"Os seis arquivos são parseáveis, contêm LOCUS/DEFINITION/ACCESSION/VERSION/FEATURES/ORIGIN e sequências de tamanho esperado. Os ACCESSION exibidos são identificadores internos de candidate/curadoria, não accession NCBI. Não há submissão, BioProject/BioSample, voucher ou metadata de coleta completos nos arquivos auditados; portanto NCBI metadata complete permanece UNKNOWN/0 de 6 evidenciados.",
"Há placeholders `SOURCE`/`ORGANISM` em 79/322/341/342/355 (o 269 contém organism/source, mas também não traz pacote NCBI de amostra). 341/342/355 omitem `/transl_table=2` e alguns qualifiers gene/product/anticodon são inconsistentes entre classes. Isso não altera a sequência nem invalida a verificação biológica deste conjunto, mas são itens de revisão técnica antes de depósito; não foram corrigidos automaticamente.", "",
"## Decisão", "",
"- BLOCKERS: (1) SHA256 do FASTA final 269 diverge do hash esperado fornecido, embora FASTA e GenBank sejam idênticos e a sequência seja idêntica ao standardized aprovado; (2) coordenadas padronizadas de tRNA-Pro da 322 não refletem a rotação e se sobrepõem a rrnS.",
"- REVIEW: contagem IUPAC/COX3 final da 79; terminal ends unresolved da 269; qualifiers e metadata de submissão nos seis arquivos; ambiguity R15069 na 269 mantida apesar do suporte diagnóstico.",
"- Limitações não bloqueantes: repeat-copy ambiguity não codificante na 79; circularização não independentemente suportada nas 269/322; incerteza de terminal stop preservada conforme relatórios; nenhuma submissão NCBI realizada.",
f"A auditoria não passa integralmente enquanto os dois blockers acima permanecerem. A validação biológica/sequence-level passa em {bio_ready}/6 amostras; a 322 precisa de revisão coordenada e o FASTA 269 precisa ter a discrepância de checksum resolvida em etapa autorizada. CURATION_PHASE_COMPLETE = {'YES' if bio_ready==6 and not hard_failures else 'NO'}. A preparação técnica de depósito/metadata também permanece incompleta. Nenhum arquivo foi corrigido neste audit.",
]
(REP/'co784_six_final_submission_assessment.md').write_text('\n'.join(md)+'\n')

print(json.dumps({'integrity_pass':hard_integrity,'bio_ready':bio_ready,'audit_pass':audit_pass,'audit_review':audit_review,'audit_fail':audit_fail,'metadata_complete':metadata_complete,'355_positions':pos_values,'355_correction_provenance':correction_provenance_ok,'hard_failures':hard_failures,'review_items':review_items},ensure_ascii=False,indent=2))
