#!/usr/bin/env python3
"""Create a conservative, provisional Artemis work package for sample348 C079 main."""
import csv, os, shutil, hashlib, statistics
from collections import Counter
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, SimpleLocation

ROOT=os.path.abspath('.')
WORK=os.path.join(ROOT,'working/348_artemis_diagnostic/C079')
OUT=os.path.join(ROOT,'artemis_ready/sample348')
os.makedirs(OUT,exist_ok=True)
fasta_out=os.path.join(OUT,'Chiasmocleis_veracruz_sample348_core_for_Artemis.fasta')
gb_out=os.path.join(OUT,'Chiasmocleis_veracruz_sample348_core_for_Artemis.gb')
core_record=next(SeqIO.parse(os.path.join(WORK,'core.fasta'),'fasta'))
seq=core_record.seq.upper()
length=len(seq)

def sha_bytes(b): return hashlib.sha256(b).hexdigest()
def seqhash(s): return sha_bytes(str(s).upper().encode())

inventory={r['candidate_id']:r for r in csv.DictReader(open(os.path.join(ROOT,'reports/348_candidate_inventory.tsv')),delimiter='\t')}
selected_path=inventory['C079']['absolute_path']
orig_records=list(SeqIO.parse(selected_path,'fasta'))
orig_main=max(orig_records,key=lambda r:len(r.seq))
assert str(orig_main.seq).upper()==str(seq)
assert length==15860

# Read-supported whole-contig depth from existing BAM-derived depth table.
depth=[]
for line in open(os.path.join(ROOT,'working/348_structural_curation/C079.depth.tsv')):
    f=line.split()
    if f[0]=='Contig1' and 1<=int(f[1])<=length: depth.append(int(f[2]))
assert len(depth)==length
depth_stats={'mean':sum(depth)/len(depth),'median':statistics.median(depth),
             'breadth1':sum(x>=1 for x in depth)/len(depth),
             'breadth10':sum(x>=10 for x in depth)/len(depth),
             'zero':sum(x==0 for x in depth)}

# Parse six-frame protein-homology spans; ND6 consists of two HSPs in one 165-aa ORF.
pcg_hits={}
for line in open(os.path.join(WORK,'blastx.tsv')):
    f=line.rstrip('\n').split('\t')
    if len(f)!=11: continue
    gene=f[1].split('@')[-1]
    qstart,qend=int(f[4]),int(f[5])
    lo,hi=min(qstart,qend),max(qstart,qend)
    strand=1 if int(f[10])>0 else -1
    pcg_hits.setdefault(gene,[]).append({'lo':lo,'hi':hi,'strand':strand,'identity':float(f[2]),
                                         'alignment_aa':int(f[3]),'ref_start':int(f[6]),'ref_end':int(f[7]),
                                         'frame':int(f[10])})
# ATP8 is short and the default filtered BLASTX did not report it. A separate
# low-complexity-disabled, permissive search recovered its best coherent N-terminal HSP.
atp8_rows=[]
for line in open(os.path.join(WORK,'ATP8_search.tsv')):
    f=line.rstrip('\n').split('\t')
    if len(f)>=13 and int(f[3])>=30:
        atp8_rows.append(f)
if atp8_rows:
    f=max(atp8_rows,key=lambda x:float(x[9]))
    qstart,qend=int(f[4]),int(f[5])
    pcg_hits['ATP8']=[{'lo':min(qstart,qend),'hi':max(qstart,qend),
                       'strand':1 if int(f[10])>0 else -1,'identity':float(f[2]),
                       'alignment_aa':int(f[3]),'ref_start':int(f[6]),'ref_end':int(f[7]),
                       'frame':int(f[10])}]
pcg_order=['ATP6','ATP8','COX1','COX2','COX3','CYTB','ND1','ND2','ND3','ND4','ND4L','ND5','ND6']
assert set(pcg_hits)==set(pcg_order)
pcg_features={}
for gene,hits in pcg_hits.items():
    strands={x['strand'] for x in hits}
    assert len(strands)==1
    lo=min(x['lo'] for x in hits); hi=max(x['hi'] for x in hits); strand=strands.pop()
    nt=Seq(str(seq[lo-1:hi]))
    if strand<0: nt=nt.reverse_complement()
    prot=str(nt.translate(table=2,to_stop=False))
    internal=prot[:-1].count('*') if prot else 0
    pcg_features[gene]={'start':lo,'end':hi,'strand':strand,'nt':nt,'protein':prot,
                        'length_nt':hi-lo+1,'length_aa':len(prot),'internal_stops':internal,
                        'start_codon':str(nt[:3]),'terminal_codon':str(nt[-3:]),
                        'identity_min':min(x['identity'] for x in hits),
                        'ref_positions':';'.join('%d-%d'%(x['ref_start'],x['ref_end']) for x in hits),
                        'hsp_count':len(hits)}

# Parse strongest long rRNA hit for each locus. Strand of the query genomic feature is
# the reverse of the subject alignment orientation because reference FASTAs are feature-oriented.
rrna_features={}
for gene in ['rrnS','rrnL']:
    candidates=[]
    for line in open(os.path.join(WORK,gene+'.tsv')):
        f=line.rstrip('\n').split('\t')
        if len(f)!=13: continue
        candidates.append(f)
    hit=max(candidates,key=lambda x:int(x[3]))
    lo,hi=min(int(hit[6]),int(hit[7])),max(int(hit[6]),int(hit[7]))
    strand=-1 if hit[10]=='minus' else 1
    rrna_features[gene]={'start':lo,'end':hi,'strand':strand,'identity':float(hit[2]),'aligned_bp':int(hit[3])}
assert len(rrna_features)==2

# tRNAscan-SE vertebrate-mitochondrial predictions.
trna_gene_map={
 'Ala':('trnA','tRNA-Ala'),'Arg':('trnR','tRNA-Arg'),'Asn':('trnN','tRNA-Asn'),
 'Asp':('trnD','tRNA-Asp'),'Cys':('trnC','tRNA-Cys'),'Gln':('trnQ','tRNA-Gln'),
 'Glu':('trnE','tRNA-Glu'),'Gly':('trnG','tRNA-Gly'),'His':('trnH','tRNA-His'),
 'Ile':('trnI','tRNA-Ile'),'Lys':('trnK','tRNA-Lys'),'Met':('trnM','tRNA-Met'),
 'Phe':('trnF','tRNA-Phe'),'Pro':('trnP','tRNA-Pro'),'Ser':None,'Thr':('trnT','tRNA-Thr'),
 'Trp':('trnW','tRNA-Trp'),'Tyr':('trnY','tRNA-Tyr'),'Val':('trnV','tRNA-Val'),
 'Leu':None}
trnas=[]
for line in open(os.path.join(WORK,'trnascan.out')):
    f=line.split()
    if len(f)>=9 and f[1].isdigit():
        aa=f[4]; anti=f[5]; b,e=int(f[2]),int(f[3]); score=float(f[8])
        if aa=='Leu': gene,product=('trnL2','tRNA-Leu') if anti=='TAG' else ('trnL1','tRNA-Leu')
        elif aa=='Ser': gene,product=('trnS1','tRNA-Ser') if anti=='TGA' else ('trnS2','tRNA-Ser')
        else: gene,product=trna_gene_map[aa]
        trnas.append({'gene':gene,'product':product,'aa':aa,'anticodon':anti,'start':min(b,e),
                      'end':max(b,e),'strand':1 if b<=e else -1,'score':score})
assert len(trnas)==22
assert len({x['gene'] for x in trnas})==22

# Positions and ambiguity context.
base_counts=Counter(str(seq).upper())
non_acgt=[(i+1,b) for i,b in enumerate(str(seq).upper()) if b not in 'ACGT']
assert len(non_acgt)==1
amb_pos,amb_symbol=non_acgt[0]
amb_gene=next((g for g,x in pcg_features.items() if x['start']<=amb_pos<=x['end']), 'NONCODING/OTHER')

# Confirm every predicted canonical feature is interior to the linear work sequence.
all_ranges=[]
for g,x in pcg_features.items(): all_ranges.append((g,x['start'],x['end']))
for g,x in rrna_features.items(): all_ranges.append((g,x['start'],x['end']))
for x in trnas: all_ranges.append((x['gene'],x['start'],x['end']))
assert len(all_ranges)==37
edge_features=[g for g,s,e in all_ranges if s==1 or e==length]
assert not edge_features

# Write exact selected sequence copy; no rotation, join, correction, or trimming within C079 main.
SeqIO.write(SeqRecord(seq,id='C079_Contig1',name='C079_Contig1',description='sample348 conservative mitochondrial backbone; for manual Artemis curation'),fasta_out,'fasta')

# Assemble a transparent preliminary GenBank annotation for manual review.
record=SeqRecord(seq,id='sample348_C079_core',name='S348C079core',
                 description='Chiasmocleis veracruz sample348 C079 main-contig mitochondrial backbone for manual Artemis curation')
record.annotations['molecule_type']='DNA'
record.annotations['organism']='Chiasmocleis veracruz'
record.annotations['data_file_division']='INV'
record.annotations['comment']=(
 'PURPOSE=MANUAL_ARTEMIS_CURATION. COMPLETE_CANONICAL_GENE_COMPLEMENT=YES (diagnostic integrated evidence: '
 '13 PCGs by translated homology, 2 rRNAs by nucleotide homology, 22 tRNAs by tRNAscan-SE vertebrate mitochondrial mode). '
 'COMPLETE_MOLECULAR_TOPOLOGY=UNRESOLVED. REPETITIVE_REGION=UNRESOLVED. CIRCULARIZATION=NOT ESTABLISHED. '
 'This is an existing main contig copied without rotation, joining, sequence correction, or boundary refinement. '
 'PCG feature spans are preliminary protein-homology intervals and MUST be inspected/refined manually in Artemis; '
 'they are not asserted as final CDS boundaries. No topology is asserted.' )
record.features.append(SeqFeature(SimpleLocation(0,length,strand=1),type='source',qualifiers={
    'organism':['Chiasmocleis veracruz'],'mol_type':['genomic DNA'],'organelle':['mitochondrion'],
    'note':['C079 Contig1; conservative continuous backbone; topology unresolved; manual Artemis curation']}))

features=[]
for gene,x in pcg_features.items():
    loc=SimpleLocation(x['start']-1,x['end'],strand=x['strand'])
    common={'gene':[gene]}
    features.append(SeqFeature(loc,type='gene',qualifiers=common))
    note='Diagnostic translated-protein homology span (NC_045110.1-derived reference); boundaries not finalized; review in Artemis.'
    if gene=='ATP8': note+=' Short-protein search used low-complexity masking disabled; 46-aa HSP; terminal boundary unresolved.'
    cdsq={'gene':[gene],'product':[gene+' protein'],'transl_table':['2'],'codon_start':['1'],
          'translation':[x['protein'].rstrip('*')],'note':[note]}
    features.append(SeqFeature(loc,type='CDS',qualifiers=cdsq))
for gene,x in rrna_features.items():
    loc=SimpleLocation(x['start']-1,x['end'],strand=x['strand'])
    product='12S ribosomal RNA' if gene=='rrnS' else '16S ribosomal RNA'
    features.append(SeqFeature(loc,type='gene',qualifiers={'gene':[gene]}))
    features.append(SeqFeature(loc,type='rRNA',qualifiers={'gene':[gene],'product':[product],
                         'note':['Diagnostic nucleotide-homology span; inspect boundaries in Artemis.']}))
for x in trnas:
    loc=SimpleLocation(x['start']-1,x['end'],strand=x['strand'])
    features.append(SeqFeature(loc,type='gene',qualifiers={'gene':[x['gene']]}))
    features.append(SeqFeature(loc,type='tRNA',qualifiers={'gene':[x['gene']],'product':[x['product']],
                         'note':['tRNAscan-SE 2.0.12 vertebrate mitochondrial model; anticodon %s; score %.1f; review in Artemis.'%(x['anticodon'],x['score'])]}))
record.features.extend(sorted(features,key=lambda f:(int(f.location.start),int(f.location.end),f.type)))
SeqIO.write(record,gb_out,'genbank')

# Validate generated FASTA/GB nucleotide equivalence and all feature coordinates/extractions.
gb_record=next(SeqIO.parse(gb_out,'genbank'))
assert str(gb_record.seq).upper()==str(seq)
assert len(gb_record)==length
gene_features=[f for f in gb_record.features if f.type=='gene']
assert len(gene_features)==37
assert len([f for f in gb_record.features if f.type=='CDS'])==13
assert len([f for f in gb_record.features if f.type=='rRNA'])==2
assert len([f for f in gb_record.features if f.type=='tRNA'])==22
for f in gb_record.features:
    if f.type=='source': continue
    assert int(f.location.start)>=0 and int(f.location.end)<=length
    assert len(f.extract(gb_record.seq))==int(f.location.end)-int(f.location.start)
pcg_translation_audit=[]
for f in gb_record.features:
    if f.type!='CDS': continue
    gene=f.qualifiers['gene'][0]
    prot=str(f.extract(gb_record.seq).translate(table=2,to_stop=False))
    internal=prot[:-1].count('*') if prot else 0
    assert internal==0,(gene,internal)
    pcg_translation_audit.append((gene,len(f.extract(gb_record.seq)),len(prot),internal,
                                  prot[:1],prot[-1:], 'HOMOLOGY_SPAN_BOUNDARY_PROVISIONAL'))

# Reports
def write_tsv(path,header,rows):
    with open(path,'w') as out:
        w=csv.writer(out,delimiter='\t',lineterminator='\n')
        w.writerow(header); w.writerows(rows)

# Pairwise main-backbone table (query C079 against each existing original candidate; no candidate assembled).
pair_rows=[]
for row in csv.DictReader(open(os.path.join(ROOT,'working/348_artemis_diagnostic/main_comparisons/C079_main_vs_candidates.tsv')),delimiter='\t'):
    pair_rows.append([row['candidate'],'C079:Contig1',row['sseqid'],row['orientation'],row['aligned_bp'],row['pident'],row['mismatches'],row['gap_opens'],row['qstart'],row['qend'],row['sstart'],row['send'],row['classification'],'BLASTN megablast local comparison; existing candidate FASTA; no joining'])
pair_rows += [
 ['C078','C078:Contig1','C079:Contig1','FORWARD',15850,'99.99369085',1,0,1,15850,11,15860,'SAME_INTERNAL_BACKBONE_MINOR_VARIANT','Existing all-vs-all alignment; C079 additionally spans 10 bp'],
 ['C080','C080:Contig001','C081:Contig001','FORWARD',15950,'100.0',0,0,'NA','NA','NA','NA','SAME_INTERNAL_BACKBONE','Existing all-vs-all alignment'],
 ['C082','C082:Contig001','C083:Contig001','FORWARD',15956,'100.0',0,0,'NA','NA','NA','NA','EXACT_IDENTICAL_MAIN_CONTIGS','Existing inventory: identical main-sequence SHA256'],
 ['C037','C037:core','C079:Contig1','REVERSE_COMPLEMENT',15860,'99.99',1,0,1,15860,15877,18,'CORE_PLUS_REPETITIVE_EXTENSION','Direct alignment; coordinates refer C037 subject; 17-bp leading unaligned edge noted separately'],
 ['C037-C040','H01 long family','H01 long family','FORWARD/CIRCULAR_OFFSETS','22002-22014','99.95-100.0','0-11','3-12','NA','NA','NA','NA','SAME_LONG_REPEAT_EXPANDED_CONFIGURATION','Existing rotation-aware long-family report; not selected as core due repeat-expanded tail']]
write_tsv(os.path.join(ROOT,'reports/348_backbone_comparison.tsv'),
 ['candidate_pair','representation_A','representation_B','best_orientation','aligned_bp','identity_pct','mismatches','indel_bp_or_gap_opens','A_start','A_end','B_start','B_end','relation','evidence'],pair_rows)

# Per-gene core table and feature inventory.
gene_rows=[]
for gene in pcg_order:
    x=pcg_features[gene]
    ann_status='YES; HSP boundaries need Artemis review'
    if gene=='ATP8':
        ann_status='YES; 46-aa best HSP; an uncommitted 54-aa TAA-ending ORF to 7472 is plausible with 10-nt overlap to ATP6; review manually'
    gene_rows.append([gene,'PCG','YES','protein-homology span; boundary provisional',x['strand'],x['start'],x['end'],x['length_nt'],
                      x['internal_stops'],'NO','NO','NO',ann_status,x['length_aa'],
                      x['start_codon'],x['terminal_codon'],'STOP_NOT_ASSESSED_HSP_BOUNDARY_PROVISIONAL'])
for gene,x in rrna_features.items():
    gene_rows.append([gene,'rRNA','YES','nucleotide-homology span',x['strand'],x['start'],x['end'],x['end']-x['start']+1,
                      'NA','NO','NO','NO','YES; inspect boundaries in Artemis','NA','NA','NA','NA'])
for x in trnas:
    gene_rows.append([x['gene'],'tRNA','YES','tRNAscan-SE vertebrate mitochondrial prediction',x['strand'],x['start'],x['end'],x['end']-x['start']+1,
                      'NA','NO','NO','NO','candidate intact; verify structure/annotation manually','NA','NA','NA','NA'])
gene_rows.sort(key=lambda x:(x[5],x[6]))
linear_gene_order=' -> '.join(row[0] for row in gene_rows)
write_tsv(os.path.join(ROOT,'reports/348_core_gene_content.tsv'),
 ['gene','type','core_present','completeness_or_evidence','strand','start','end','length_nt','internal_stops','present_in_C037_extension','present_only_in_auxiliary','structurally_ambiguous','annotation_status','translation_length_aa','start_codon','terminal_codon','terminal_status'],gene_rows)

aux_summary=list(csv.DictReader(open(os.path.join(ROOT,'working/348_artemis_diagnostic/aux_contigs/summary.tsv')),delimiter='\t'))
tail_row=[]
for f in open(os.path.join(ROOT,'working/348_structural_curation/C037.depth.tsv')):
    a=f.split()
    if a[0]=='Contig01+23127141' and 15878<=int(a[1])<=22014: tail_row.append(int(a[2]))
extension_rows=[['C037','Contig01+23127141',15878,22014,6137,'terminal tail after C079-aligned core',
                 sum(tail_row)/len(tail_row),statistics.median(tail_row),sum(x>=10 for x in tail_row)/len(tail_row),sum(x==0 for x in tail_row),
                 'high-copy tandem/repetitive; anchors reported ~165-167 copies',
                 'No PCG/rRNA/tRNA feature detected in extension; all 37 diagnostic gene calls map inside shared core',
                 'REPETITIVE_TOPOLOGY_UNRESOLVED','NO']]
for row in aux_summary:
    extension_rows.append([row['candidate'],row['contig'],1,int(row['bp']),int(row['bp']),'separate auxiliary contig; no concatenation',
                           'from existing per-contig depth report','NA','NA','NA',
                           'repeat-associated; order/orientation/linkage unresolved',
                           'No protein-homology, rRNA-homology, or tRNAscan-SE canonical call above diagnostic thresholds',
                           'REPETITIVE_TOPOLOGY_UNRESOLVED','NO'])
write_tsv(os.path.join(ROOT,'reports/348_extension_gene_content.tsv'),
 ['candidate','contig','start','end','bp','location_or_role','mean_depth','median_depth','breadth10','zero_coverage_bp','repeat_context','gene_content','interpretation','required_for_37_genes'],extension_rows)

prep_rows=[['348','Chiasmocleis veracruz','C079:Contig1',selected_path,fasta_out,gb_out,length,seqhash(seq),
            'C079 main contig; exact copy; no concatenation/rotation/circularization/correction',
            '13 PCG homology spans + 2 rRNA homology spans + 22 vertebrate-mito tRNAscan-SE predictions',
            13,2,22,37,0,'YES','YES','YES','ARTEMIS_RESCUE_READY; topology/terminal repeat unresolved; PCG boundaries provisional']]
write_tsv(os.path.join(ROOT,'reports/348_Artemis_core_preparation.tsv'),
 ['sample','species','selected_contig','source_fasta','artemis_fasta','artemis_genbank','bp','sequence_sha256','sequence_handling','annotation_sources','PCGs','rRNAs','tRNAs','canonical_genes','PCG_internal_stops_in_homology_spans','all_37_features_interior_to_contig_ends','main_contig_depth_support','sequence_identical_to_selected_original_record','status'],prep_rows)

# Readiness narrative with provenance/limitations.
with open(os.path.join(ROOT,'reports/348_Artemis_readiness.md'),'w') as out:
    out.write('# Sample348 Artemis-core readiness — Chiasmocleis veracruz\n\n')
    out.write('## Decision\n\n')
    out.write('`ARTEMIS_RESCUE_STATUS = ARTEMIS_RESCUE_READY`\n\n')
    out.write('Selected representation: **C079 main contig (Contig1), 15,860 bp**, copied exactly as one existing FASTA record. The strict shared high-identity interval across the H02/H03 short-main representations is 15,850 bp; C079 carries 10 additional terminal bases relative to C078 main, and those bases do not intersect a canonical gene. C079 was chosen as a continuous high-depth representative with one IUPAC symbol (versus two in C078), and it aligns across its full length to H03 main contigs and C037/C038/C039/C040. Existing read mapping gives mean depth %.3f×, median %.1f×, breadth≥10× %.6f, zero-covered bases %d.\n\n'%(depth_stats['mean'],depth_stats['median'],depth_stats['breadth10'],depth_stats['zero']))
    out.write('Diagnostic integrated gene-content evidence: 13/13 PCG identities by translated protein homology, 2/2 rRNAs by nucleotide homology, and 22/22 canonical tRNAs by tRNAscan-SE 2.0.12 in vertebrate mitochondrial mode. ATP8 required a low-complexity-masking-disabled short-protein search; its best HSP spans 46 aa. The sequence also permits a plausible 54-aa ATP8 ORF ending in TAA at 7472, with a 10-nt overlap to the ATP6 homology span; this alternative boundary is documented, NOT applied, and must be reviewed manually. The selected record itself was screened separately; no auxiliary contig was concatenated. MitoFinder was attempted diagnostically on a temporary C082-main copy, reached the MiTFi zero-result stage without a final annotation, and was stopped; its partial output was not treated as a finished annotation. PCG/rRNA calls therefore remain homology-supported work features, not final curated boundaries.\n\n')
    out.write('No canonical gene call intersects the physical core termini: the closest PCG homology span begins at 235, and the most terminal tRNA prediction ends at 15,602, leaving the 1..15,860 record edges feature-free. All 37 canonical gene identities are within the continuous main backbone. `CANONICAL_GENES_DEPENDENT_ON_UNRESOLVED_STRUCTURE = []`. Diagnostic tRNA/PCG/rRNA screens found no canonical genes on the separately screened auxiliary contigs or in the C037 repeat tail.\n\n')
    out.write('Linear-record feature order (coordinates ascending, candidate orientation) is: `%s`.\n\n'%linear_gene_order)
    out.write('The selected core has one IUPAC symbol, `S` at position 5,809 within the ND3 homology span; retain it for manual review. No base was changed.\n\n')
    out.write('## C037 extension and unresolved topology\n\n')
    out.write('The selected C079 main aligns reverse-complementarily to C037 positions 18–15,877 (15,860 bp; 99.99%% identity, one mismatch). The low-depth repetitive C037 tail after that alignment is positions 15,878–22,014 (6,137 bp; mean depth %.3f×, median %s×, breadth≥10× %.6f, zero coverage %s); C037 positions 1–17 are an additional 17-bp terminal representation edge. The tail contains no detected canonical gene and is not required for the 37-gene complement. High-copy tandem-repeat/anchor multiplicity (~165–167 copies) prevents copy-number/topological interpretation.\n\n'%(sum(tail_row)/len(tail_row),statistics.median(tail_row),sum(x>=10 for x in tail_row)/len(tail_row),sum(x==0 for x in tail_row)))
    out.write('`COMPLETE_CANONICAL_GENE_COMPLEMENT = YES` (diagnostic integrated calls); `COMPLETE_MOLECULAR_TOPOLOGY = UNRESOLVED`; `REPETITIVE_REGION = UNRESOLVED`; `CIRCULARIZATION = NOT ESTABLISHED`. This Artemis work package is not a final GenBank/submission record. It asserts neither biological linearity nor circularity.\n\n')
    out.write('## Work files\n\n- FASTA: `%s`\n- GenBank: `%s`\n- Chosen sequence SHA256 (normalized): `%s`\n\n'%(fasta_out,gb_out,seqhash(seq)))
    out.write('The GenBank work file contains 37 gene features and corresponding CDS/rRNA/tRNA features. The 13 PCG coordinates are diagnostic protein-homology spans with explicit notes that boundaries are provisional; refine them manually in Artemis. Sequence/orientation/origin are unchanged from the selected existing C079 main record.\n')

print('created',fasta_out)
print('created',gb_out)
print('bp',length,'sha256_sequence',seqhash(seq),'PCGs',len(pcg_features),'rRNAs',len(rrna_features),'tRNAs',len(trnas),'internal_stops',sum(x['internal_stops'] for x in pcg_features.values()),'ambiguous',len(non_acgt),'edge_features',edge_features)
print('depth',depth_stats)
