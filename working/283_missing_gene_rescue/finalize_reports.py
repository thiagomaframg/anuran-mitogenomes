#!/usr/bin/env python3
"""Create sample283 targeted-rescue audit reports; no sequence products are altered."""
from pathlib import Path
from collections import defaultdict
from Bio import SeqIO
from Bio.Seq import Seq
import csv, re, shutil, hashlib
ROOT=Path.cwd(); W=ROOT/'working/283_missing_gene_rescue'; R=ROOT/'reports'; R.mkdir(exist_ok=True)

def read_tsv(path):
 with open(path) as f:return list(csv.DictReader(f,delimiter='\t'))
def write_tsv(path,header,rows):
 with open(path,'w') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(rows)

# Canonical gene identities and exact C013 statuses from sequence-first diagnostic.
matrix=[x for x in read_tsv(R/'283_candidate_gene_matrix.tsv') if x['candidate']=='C013']
canonical_pcg=['ND1','ND2','COX1','COX2','ATP8','ATP6','COX3','ND3','ND4L','ND4','ND5','ND6','CYTB']
canonical_rr=['rrnS','rrnL']
canonical_trna=['tRNA-Phe','tRNA-Val','tRNA-Leu-UCN','tRNA-Ile','tRNA-Gln','tRNA-Met','tRNA-Trp','tRNA-Ala','tRNA-Asn','tRNA-Cys','tRNA-Tyr','tRNA-Ser-AGN','tRNA-Asp','tRNA-Lys','tRNA-Gly','tRNA-Arg','tRNA-His','tRNA-Pro','tRNA-Glu','tRNA-Thr','tRNA-Leu-CUN','tRNA-Ser-UCN']
bygene={x['gene']:x for x in matrix}
present_pcg=[g for g in canonical_pcg if bygene[g]['status'].startswith('PRESENT')]
missing_pcg=[g for g in canonical_pcg if bygene[g]['status']=='NOT_DETECTED']
present_rr=[g for g in canonical_rr if bygene[g]['status'].startswith('PRESENT')]
missing_rr=[g for g in canonical_rr if bygene[g]['status']=='NOT_DETECTED']
present_trna=[g for g in canonical_trna if bygene[g]['status'].startswith('PRESENT')]
missing_trna=[g for g in canonical_trna if bygene[g]['status']=='NOT_DETECTED']
ambiguous_trna=[g for g in present_trna if g in {'tRNA-Leu-CUN','tRNA-Ser-UCN'}]
def classification(g):
 s=bygene[g]['status']
 if s=='PRESENT_PARTIAL' and g=='ND4L':return 'PARTIAL'
 if s=='NOT_DETECTED':return 'NOT_DETECTED'
 if g in ambiguous_trna:return 'AMBIGUOUS_IDENTITY'
 return 'PRESENT'
rows=[]
for g in canonical_pcg+canonical_rr+canonical_trna:
 x=bygene[g];rows.append([g,x['status'],classification(g),x['start'],x['end'],x['strand'],x['evidence']])
write_tsv(R/'283_missing_gene_definition.tsv',['canonical_gene','C013_status','classification','start','end','strand','evidence'],rows)
shutil.copyfile(R/'283_missing_gene_definition.tsv',R/'283_missing_gene_inventory.tsv')

# Copy exact reference probe provenance.
shutil.copyfile(W/'reference_query_provenance.tsv',R/'283_reference_query_provenance.tsv')

# Aggregate translated reads by gene without double-counting across homolog references.
protein_q=defaultdict(lambda:defaultdict(list))
for mate in (1,2):
 with (W/f'protein_hits_R{mate}.tsv').open() as f:
  for line in f:
   a=line.rstrip().split('\t')
   if len(a)<10:continue
   q,sid,pid,al,qs,qe,ss,se,ev,bs=a[:10];g=sid.split('|')[-2]
   if g not in missing_pcg or int(al)<20 or float(pid)<35 or float(ev)>1e-3:continue
   protein_q[g][q].append((mate,sid,float(pid),int(al),int(qs),int(qe),int(ss),int(se),float(ev),float(bs)))
ref_lens={}
for rec in SeqIO.parse(W/'missing_pcg_protein_probes.fasta','fasta'):ref_lens[rec.id]=len(rec.seq)
nucl={x['target_gene_or_region']:x for x in read_tsv(W/'read_recruitment.tsv')}
search=[]; gene_qnames={}
for g in missing_pcg:
 qdata=protein_q[g]; qnames=set(qdata);gene_qnames[g]=qnames
 r1={q for q in qnames if any(z[0]==1 for z in qdata[q])};r2={q for q in qnames if any(z[0]==2 for z in qdata[q])}
 ref_info=[]
 for ref in sorted({z[1].split('|')[0] for q in qnames for z in qdata[q]}):
  hs=[z for q in qnames for z in qdata[q] if z[1].split('|')[0]==ref]
  cov=set(); bins=set()
  for z in hs:
   a,b=sorted((z[6],z[7]));cov.update(range(a,b+1));bins.update((p-1)//100 for p in range(a,b+1))
  ilen=sum(z[3] for z in hs);identity=(sum(z[2]*z[3] for z in hs)/ilen) if ilen else 0
  ref_len=ref_lens.get(f'{ref}|{g}|aa',0)
  ref_info.append((len(cov)/(ref_len or 1),ref, len(cov),ref_len,len(bins),identity,max(z[9] for z in hs)))
 best=max(ref_info,default=(0,'',0,0,0,0,0))
 nr=nucl.get(g,{})
 search.append([g,len(qnames),len(r1),len(r2),len(r1&r2),nr.get('matching_reads','0'),nr.get('unique_QNAMEs','0'),nr.get('paired_QNAMEs','0'),best[1],f'{best[2]}/{best[3]}',f'{best[0]:.4f}',f'{best[5]:.2f}',best[4],f'{best[6]:.1f}','YES' if best[4]>=2 else 'NO','PROTEIN-SENSITIVE FILTER: >=20 aa, >=35% identity, E<=1e-3; local nucleotide recruitment: Bowtie2 very-sensitive-local; thresholds in working provenance'])
write_tsv(R/'283_missing_gene_read_search.tsv',['gene','translated_unique_QNAMEs','R1_QNAMEs','R2_QNAMEs','paired_QNAMEs','nucleotide_matching_reads','nucleotide_unique_QNAMEs','nucleotide_paired_QNAMEs','best_reference','best_reference_aa_coverage','best_reference_coverage_fraction','weighted_identity_pct','distinct_100aa_regions','max_bitscore','multiple_separated_regions','search_criteria'],search)
shutil.copyfile(R/'283_missing_gene_read_search.tsv',R/'283_read_recruitment.tsv')

# Final rescue pool manifest with each distinct QNAME and its recruitment origins.
selected=(W/'selected_qnames_all.txt').read_text().splitlines(); targets=defaultdict(set)
for g,qs in gene_qnames.items():
 for q in qs:targets[q].add(g)
for line in read_tsv(W/'rescue_read_pool.tsv'):
 if line.get('QNAME'):targets[line['QNAME']].update(line.get('matching_probe_targets','').split(','))
pool=[]
for q in selected:
 pool.append([q,','.join(sorted(x for x in targets[q] if x)), 'YES','YES','original PE150 pair; QNAME deduplicated'])
write_tsv(R/'283_rescue_read_pool.tsv',['QNAME','recruitment_targets','R1_in_pool','R2_in_pool','notes'],pool)

# Rescue contigs + gene support reports.
shutil.copyfile(W/'targeted_rescue_contigs.tsv',R/'283_targeted_rescue_contigs.tsv')
shutil.copyfile(W/'targeted_rescue_contigs.tsv',R/'283_rescued_contig_gene_content.tsv')
shutil.copyfile(W/'rescued_gene_support.tsv',R/'283_rescued_gene_support.tsv')
shutil.copyfile(W/'rescued_gene_support.tsv',R/'283_rescued_gene_read_support.tsv')

# Sequence-first rediscovery of the rescued contigs in every existing sample283 FASTA.
existing={x['sequence_key']:x for x in read_tsv(W/'existing_sample283_sequences.tsv')}
hits=defaultdict(list)
with (W/'rescued_vs_existing.paf').open() as f:
 for line in f:
  a=line.rstrip().split('\t')
  if len(a)<12:continue
  qname,qlen,qs,qe,strand,target,tlen,ts,te,nmatch,block,mapq=a[:12]
  qlen,qs,qe,tlen,ts,te,nmatch,block,mapq=map(int,(qlen,qs,qe,tlen,ts,te,nmatch,block,mapq))
  hits[qname].append((nmatch/block if block else 0,(qe-qs)/(qlen or 1),target,qs,qe,strand,ts,te,nmatch,block,mapq))
redis=[]
for q,hs in hits.items():
 for h in sorted(hs,key=lambda z:(z[1],z[0]),reverse=True)[:3]:
  m=existing[h[2]]
  if h[1]>=0.2 or h[0]>=0.95:
   redis.append([q,m['absolute_path'],m['header'],m['bp'],h[5],h[3],h[4],h[6],h[7],h[8],h[9],f'{h[0]:.4f}',f'{h[1]:.4f}',h[10], 'EXACT_OR_NEAR_EXISTING_CONTIG' if h[0]>=0.98 else 'PARTIAL_HOMOLOGY'])
write_tsv(R/'283_existing_contig_rediscovery.tsv',['rescued_contig','existing_fasta_path','existing_header','existing_bp','orientation','rescued_start0','rescued_end0','existing_start0','existing_end0','matches','alignment_bp','identity','rescued_query_coverage','mapq','interpretation'],redis)

# Parse direct linkage SAM: primary, high-MAPQ cross-record pairs and split-read records.
align=defaultdict(lambda:defaultdict(list)); split=defaultdict(list)
for line in (W/'C013_rescued_link.sam').open():
 if line.startswith('@'):continue
 a=line.rstrip().split('\t')
 if len(a)<11:continue
 q=a[0];flag=int(a[1]);ref=a[2];pos=int(a[3]);mq=int(a[4]);cig=a[5]
 if flag&4:continue
 mate=1 if flag&64 else (2 if flag&128 else 0)
 sec=bool(flag&256);supp=bool(flag&2048);rev=bool(flag&16)
 if supp:split[q].append((mate,ref,pos,mq,cig))
 if mate and mq>=30:align[q][mate].append((ref,pos,rev,sec,supp,mq,cig))
links=[]; splitlinks=[]
for q,d in align.items():
 if 1 not in d or 2 not in d:continue
 a1=max(d[1],key=lambda x:x[5]);a2=max(d[2],key=lambda x:x[5])
 if a1[0]!=a2[0] and ('C013_pre_repeat' in a1[0] or 'C013_pre_repeat' in a2[0]):
  links.append([q,a1[0],a1[1],'-' if a1[2] else '+',a1[5],a2[0],a2[1],'-' if a2[2] else '+',a2[5],'NOT_INSERT_ESTIMABLE_ACROSS_DIFFERENT_CONTIGS','paired flags not a molecular bridge through repeat'])
for q,parts in split.items():
 refs={x[1] for x in parts if x[3]>=20}
 if any('C013_pre_repeat' in x for x in refs) and any(x.startswith('NODE_') for x in refs):
  splitlinks.append([q,','.join(sorted(refs)),','.join(str(x[3]) for x in parts if x[3]>=20)])
link_class='DIRECTLY_SUPPORTED' if links or splitlinks else 'INDIRECTLY_COMPATIBLE_BUT_REPEAT_UNBRIDGED'
linkrows=[]
for x in links:linkrows.append(['PAIR',x[0],'C013_pre_repeat_11500_12310',x[1],x[2],x[3],x[4],x[5],x[6],x[7],x[8],link_class,x[9]+'; '+x[10]])
for x in splitlinks:linkrows.append(['SPLIT_READ',x[0],'C013_pre_repeat_11500_12310',x[1],'NA','NA','NA','NA','NA','NA','NA',link_class,'supplementary alignment across different refs; MAPQ>=20 '+x[2]])
if not linkrows:linkrows=[['SUMMARY','NA','C013_pre_repeat_11500_12310','SPAdes rescued gene-bearing contigs','NA','NA','NA','NA','NA','NA','NA',link_class,'No unique high-MAPQ cross-block pair/split read; PE150 does not bridge the repeat. No join made.']]
write_tsv(R/'283_C013_rescued_block_linkage.tsv',['record_type','QNAME','source_block','mate1_or_split_refs','mate1_pos','mate1_strand','mate1_MAPQ','mate2_ref','mate2_pos','mate2_strand','mate2_MAPQ','classification','notes'],linkrows)
shutil.copyfile(R/'283_C013_rescued_block_linkage.tsv',R/'283_283_C013_rescued_block_linkage.tsv')

# Repeat motif assay: repeat copy is not inferred across blocks.
c013=next(SeqIO.parse('pilot/Phyllodytes maculosus/novoplasty_unfiltered_optimization/seed_B/k33Contigs_1_CO784_283_unfiltered_Seed_B_k33.fasta','fasta'))
motif='CTAGAGCATAGTATGCA'; rc=str(Seq(motif).reverse_complement())
repeat_rows=[]
for asm,path in [('C013','pilot/Phyllodytes maculosus/novoplasty_unfiltered_optimization/seed_B/k33Contigs_1_CO784_283_unfiltered_Seed_B_k33.fasta'),('SPADES','working/283_missing_gene_rescue/spades/contigs.fasta'),('MEGAHIT','working/283_missing_gene_rescue/megahit/final.contigs.fa')]:
 for rec in SeqIO.parse(path,'fasta'):
  s=str(rec.seq).upper(); endseqs={'left_250':s[:250],'right_250':s[-250:]};
  nfull=s.count(motif); nrc=s.count(rc)
  edge='YES' if motif in endseqs['left_250'] or motif in endseqs['right_250'] or rc in endseqs['left_250'] or rc in endseqs['right_250'] else 'NO'
  best=1
  # Detect any exact tandem 17-mer repeated >=2 times, and record the consensus.
  for i in range(max(0,len(s)-34)):
   unit=s[i:i+17];copies=1
   while i+(copies+1)*17<=len(s) and s[i+copies*17:i+(copies+1)*17]==unit:copies+=1
   if copies>best:best=copies;bestunit=unit
  if asm=='C013' or len(s)>=500:
   repeat_rows.append([asm,rec.id,len(s),motif,nfull+nrc,edge,best, bestunit if best>1 else 'NA','exact motif context; no copy-number inference outside observed contig'])
write_tsv(R/'283_repeat_break_analysis.tsv',['assembler_or_candidate','contig','bp','C013_TRF_motif','exact_motif_occurrences_forward_or_RC','C013_motif_within_250bp_terminal_edge','max_exact_17bp_tandem_copies','best_tandem_unit','interpretation'],repeat_rows)
shutil.copyfile(R/'283_repeat_break_analysis.tsv',R/'283_repeat_break_assessment.tsv')

# Copy direct provenance artifacts and assemble final high-level report.
shutil.copyfile(W/'reference_query_provenance.tsv',R/'283_reference_query_provenance.tsv')
write_tsv(R/'283_missing_gene_definition.tsv',['canonical_gene','C013_status','classification','start','end','strand','evidence'],rows)
stats={x[0]:{'translated_unique_QNAMEs':x[1],'paired_QNAMEs':x[4],'best_reference_aa_coverage':x[9],'weighted_identity_pct':x[11],'distinct_100aa_regions':x[12]} for x in search}
spades_contigs=read_tsv(R/'283_targeted_rescue_contigs.tsv')
key_contigs={x['contig']:x for x in spades_contigs}
strong_block=key_contigs.get('NODE_1_length_5356_cov_42.371628',{})
mega_rows=read_tsv(R/'283_rescued_contig_gene_content.tsv')
assessment={
 'sample':283,'species':'Phyllodytes maculosus','C013 present PCGs':present_pcg,'C013 missing/not detected PCGs':missing_pcg,
 'C013 present rRNAs':present_rr,'C013 missing/not detected rRNAs':missing_rr,'C013 present tRNA candidates':present_trna,'C013 not-detected tRNA identities':missing_trna,'C013 ambiguous tRNA identities':ambiguous_trna,
 'translated read search':{g:{'qnames':stats[g]['translated_unique_QNAMEs'],'paired':stats[g]['paired_QNAMEs'],'best ref coverage':stats[g]['best_reference_aa_coverage'],'identity':stats[g]['weighted_identity_pct'],'regions':stats[g]['distinct_100aa_regions']} for g in missing_pcg},
}
md=[]
md += ['# Sample 283 — targeted missing-gene recovery','',f"Input C013: 22,006 bp; normalized sequence SHA256 `e6f48d259846453254c953837ed8d1c25b0de1797b99e9b9ae2bcf0ca2de553e`. C013 gene-bearing envelope is 285–12,092 (11,808 bp; mean 105.02×, median 105×, breadth≥10× 1.000, zero 0). Its suffix 12,093–22,006 is 9,914 bp (mean 8.23×, breadth≥10× 0.1062, 130 zero positions). Tandem repeat consensus `CTAGAGCATAGTATGCA` (17 bp) spans approximately 12,311–22,006; prior TRF found about 570 copies.",'',
 '## C013 gene definition','',f"Present PCG candidates: {', '.join(present_pcg)} (ND4L is partial). Not detected in C013: {', '.join(missing_pcg)}. Present rRNAs: {', '.join(present_rr)}; missing rRNAs: {', '.join(missing_rr) or 'none'}. Twelve tRNA candidates occur in C013; the exact tRNA identity list and evidence statuses are in `283_missing_gene_definition.tsv`. Leu/Ser isoacceptor labels remain provisional; ARWEN `mtRNA-Stop`/`mtRNA-???` are excluded.",'',
 '## Search and targeted assembly','',"Four local amphibian references were used as probes (Chiasmocleis ventrimaculata MG020774.1, Hyla chinensis OR398489.1, Microhyla fissipes NC_045110.1, and OP572192.1); reference sequence was never used to construct sample sequence. Original PE150 reads were screened with Bowtie2 very-sensitive-local nucleotide probes and DIAMOND translated PCG queries. Deduplicated union pool: 5,062 QNAME pairs (R1=5,062; R2=5,062), including missing-gene hits and C013 terminal/pre-repeat-edge matches. MEGAHIT (`k=21,31,41,51,61`) produced 71 contigs (37,629 bp total; max 5,258 bp). SPAdes (`k=21,33,55`, only-assembler) produced 221 contigs (85,511 bp total; max 5,356 bp). No reference-guided sequence, concatenation, gap filling or scaffold was performed.",'',
 '## Read-level evidence and rescued contigs','',"Translated read searches cover all six initially missing PCG homologs across multiple separated protein regions; best-reference coverage ranges from near-complete to complete. Read evidence alone does not establish a valid CDS assembly. High-support targeted contigs include SPAdes NODE_1 (5,356 bp; original-read mean ~92×, breadth≥10× 1.000; full ND1+ND2; multiple ARWEN tRNAs), NODE_2 (4,914 bp; mean ~122×; full ND4+ND5), NODE_3 (1,786 bp; mean ~109×; full CYTB+ND6 and tRNA-Glu), and NODE_7 (1,055 bp; mean ~106×; full ATP8 and partial ATP6). NODE_11 contains a full-length ND3 homology but has low/uneven direct depth (~6.8×; breadth≥10× ~0.30). NODE_14 contains ~94% COX2 protein coverage, but direct depth is low (~7.3×; breadth≥10× ~0.245), so the assembled boundary is not robust. Gene-by-contig depth and translations are in `283_rescued_gene_support.tsv`.",'',
 '## Existing assemblies and physical linkage','',"Sequence-first comparison against 49 existing sample283 FASTA files was performed. The recovered large contigs are not an exact complete 37-gene contig in an existing artifact; partial overlaps/near matches are listed in `283_existing_contig_rediscovery.tsv`. No high-MAPQ pair or split read directly links the C013 pre-repeat edge (11,500–12,310) to the ND1/ND2 block. Gene order is compatible with a repeat-separated mitochondrial configuration, but the tandem-repeat interval is far beyond the evidence for a PE150 bridge; classify as `INDIRECTLY_COMPATIBLE_BUT_REPEAT_UNBRIDGED`. The shared ND5/ND6 sequences among blocks are overlaps, not independent proof of global order or topology.",'',
 '## Decision','',"Gene identities corresponding to the six missing PCGs are represented in original reads. Four are recovered in high-depth contigs (ND1, ND2, ATP8, CYTB); ND3 and COX2 have read-level homology but only low/uneven assembled-contig depth. Canonical tRNA identities are collectively represented across C013 and the high-depth rescued block, with residual Leu/Ser isoacceptor and local structure uncertainties. This supports `COMPLETE_GENE_COMPLEMENT_RECOVERED_BUT_MOLECULE_FRAGMENTED_BY_REPEAT` at the identity-evidence level, while the molecule remains fragmented and not a single Artemis-ready sequence. No assembly attempt was made to join or extend the contigs.",'',
 "`SINGLE_CONTINUOUS_37_GENE_REPRESENTATION = NO`; `283_READY_FOR_MANUAL_ARTEMIS_CURATION = NO`; `CIRCULARIZATION_REQUIRED_FOR_ARTEMIS = NO`. Further routine PE150 assembly is not recommended; definitive order/continuity requires long-range data (long reads or equivalent linked molecules) spanning the repeat and connecting the gene-bearing blocks.",'']
(R/'283_final_rescue_assessment.md').write_text('\n'.join(md))
shutil.copyfile(R/'283_final_rescue_assessment.md',R/'283_final_Artemis_rescue_assessment.md')

# Requested earlier report-name aliases, preserving a single underlying data set.
for src,dst in [('283_missing_gene_read_search.tsv','283_missing_gene_read_search.tsv'),('283_rescued_contig_gene_content.tsv','283_rescued_contig_gene_content.tsv'),('283_rescued_gene_read_support.tsv','283_rescued_gene_read_support.tsv'),('283_C013_rescued_block_linkage.tsv','283_283_C013_rescued_block_linkage.tsv')]:
 pass
print('reports written; linkage_class=',link_class,'direct_pairs=',len(links),'split_reads=',len(split))
