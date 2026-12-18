"""Integrate actual per-contig and local read evidence; no sequence changes."""
import csv,json,hashlib,statistics,re
from pathlib import Path
from collections import Counter,defaultdict
from Bio import SeqIO
from Bio.Seq import Seq
R=Path(__file__).resolve().parents[1];W=R/'working/348_structural_curation'
def read(p):
    with (R/p).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rr):
    with (R/p).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]),delimiter='\t');w.writeheader();w.writerows(rr)
inv=read('reports/348_candidate_inventory.tsv');contigs=[];links=[];allseq={}
for row in inv:
    cid=row['candidate_id'];p=Path(row['absolute_path']);assert hashlib.sha256(p.read_bytes()).hexdigest()==row['SHA256']
    seq=[str(z.seq).upper() for z in SeqIO.parse(p,'fasta')];allseq[cid]=seq
    row['individual_non_ACGT_characters']=';'.join(json.dumps(dict(Counter(x for x in s if x not in 'ACGT'))) for s in seq)
    row['structural_hypothesis']='H01_LONG_REPEAT_EXPANDED' if len(seq)==1 else 'H02_SHORT_MAIN_PLUS_TWO_AUXILIARIES' if len(seq)==3 else 'H03_SHORT_MAIN_PLUS_ONE_AUXILIARY'
    ds=defaultdict(list)
    for line in (W/f'{cid}.depth.tsv').read_text().splitlines():ref,pos,d=line.split('\t');ds[ref].append(int(d))
    for i,(ref,dep) in enumerate(ds.items()):
        contigs.append(dict(candidate=cid,contig_index=i+1,reference=ref,bp=len(dep),mean_depth=statistics.mean(dep),median_depth=statistics.median(dep),min_depth=min(dep),max_depth=max(dep),breadth1=sum(x>=1 for x in dep)/len(dep),breadth5=sum(x>=5 for x in dep)/len(dep),breadth10=sum(x>=10 for x in dep)/len(dep),breadth20=sum(x>=20 for x in dep)/len(dep),zero_bp=dep.count(0)))
    if len(seq)>1:
        records=defaultdict(dict)
        for line in (W/f'{cid}.mapped.sam').read_text().splitlines():
            f=line.split('\t');flag=int(f[1]);
            if flag&1 and not flag&8:records[f[0]][1 if flag&64 else 2]=f
        grouped=defaultdict(list)
        for q,rr in records.items():
            if len(rr)!=2:continue
            a,b=rr[1],rr[2]
            if a[2]!=b[2]:grouped[tuple(sorted([a[2],b[2]]))].append((q,min(int(a[4]),int(b[4]))))
        for key,qq in grouped.items():links.append(dict(candidate=cid,reference_A=key[0],reference_B=key[1],cross_contig_primary_pairs=len(qq),both_MAPQ20_pairs=sum(mq>=20 for q,mq in qq),notes='Association only: does not establish contig order/orientation, exact junction, or unique molecular repeat-copy linkage'))
write('reports/348_candidate_inventory.tsv',inv);write('working/348_structural_curation/per_contig_read_support.tsv',contigs)
if links:write('working/348_structural_curation/cross_contig_pair_associations.tsv',links)
groups=[dict(hypothesis_id='H01_LONG_REPEAT_EXPANDED',representative_candidate='C037',member_candidates='C037;C038;C039;C040',representative_bp=22014,contigs=1,structural_relation='NEAR_IDENTICAL_LONG_CONFIGURATION; circular-aware comparison 99.95–100%, maximal indels 3–12bp',repeat_context='HIGH_COPY_TANDEM_REPEAT',major_uncertainties='Long tail exact anchors ~165–168 copies; low depth and no specific positional support; technical representative only, not PRIMARY'),dict(hypothesis_id='H02_SHORT_MAIN_PLUS_UNLINKED_AUXILIARIES',representative_candidate='C080',member_candidates='C078;C079;C080;C081;C082;C083',representative_bp=16547,contigs=2,structural_relation='NEAR_IDENTICAL_SHARED_MAIN_SEGMENT with minor terminal differences; auxiliary sequences retained separately',repeat_context='MAIN_TERMINAL_HIGH_COPY_REPEAT; auxiliary relationship unresolved',major_uncertainties='Provisional representation family, not asserted complete biological molecule; auxiliary configurations differ and cannot be concatenated')]
groups[1].update(hypothesis_id='H02_SHORT_MAIN_PLUS_TWO_AUXILIARIES',representative_candidate='C078',member_candidates='C078;C079',representative_bp=18072,contigs=3,major_uncertainties='Main segments and both auxiliaries homologous with terminal variants; exact molecular connections and repeat copy number unresolved')
groups.append(dict(hypothesis_id='H03_SHORT_MAIN_PLUS_ONE_AUXILIARY',representative_candidate='C080',member_candidates='C080;C081;C082;C083',representative_bp=16547,contigs=2,structural_relation='Shared main segment and homologous ~585bp auxiliary; lacks third auxiliary representation of H02',repeat_context='MAIN_TERMINAL_HIGH_COPY_REPEAT; exact auxiliary linkage unresolved',major_uncertainties='Not a demonstrated complete molecular architecture; no concatenation or PRIMARY selection'))
write('reports/348_structural_hypotheses.tsv',groups)
support=read('reports/348_structural_hypothesis_read_support.tsv')
for row in support:row['hypothesis_id']=next(x['structural_hypothesis'] for x in inv if x['candidate_id']==row['candidate'])
write('reports/348_structural_hypothesis_read_support.tsv',support)
tail=allseq['C037'][0][15979:];km=Counter(tail[i:i+31] for i in range(len(tail)-30));common,count=km.most_common(1)[0]
extra=read('reports/348_discriminating_read_support.tsv');pair=read('working/348_structural_curation/multicontig_pairwise.tsv');mainpair=next(x for x in pair if x['candidate_A']=='C078' and x['candidate_B']=='C079' and x['contig_A']=='1')
windows=read('reports/348_candidate_window_coverage.tsv');low=[x for x in windows if x['candidate']=='C037' and float(x['breadth10'])<1]
baseline=statistics.mean([int(x.split('\t')[2]) for x in (W/'C037.depth.tsv').read_text().splitlines() if 100<=int(x.split('\t')[1])<=15500])
tailmean=float(extra[0]['extra_mean_depth']);ratio=tailmean/baseline
md=f'''# Sample348 — Chiasmocleis veracruz: structural/read-based assessment

## Inventory and scope

All10 final-manifest candidates were audited,4single-contig and6multicontig. Every existing BAM/BAI passed quickcheck/index/reference sequence-order checks, including C080–C083 normalized headers. No mapping or assembly performed. Original sequence/hash/non-ACGT audits recorded per contig. Sample342 closed documentarily without further analysis; current sample348 genes were not annotated.

C078 principal15,850bp; full FASTA18,072bp (15,850+574+1,648). C079 principal15,860bp; full FASTA18,039bp (15,860+582+1,597). These nominal claims refer to the principal record, not summed molecule length. Filename circular claims preserved, BIOLOGICAL_CIRCULARIZATION_STATUS=NOT_TESTED.

## Sequence and structural comparisons

C037/C038/C039/C040 form one near-identical long configuration after forward/RC/circular-offset comparisons:99.95–100% identity, maximum individual indels3–12bp; no material rearrangements in these pairwise paths. Derived comparison strings were not installed as assemblies. Every auxiliary contig was compared individually against each single-contig candidate; no concatenation.

Main C078×C079 identity{mainpair['identity']}%, zero aligned indels, compatible truncated-main representations with terminal10bp difference; auxiliary configurations differ and are not proven equivalent complete molecules. All six short main contigs map reverse-complement nearly identically into C037 starting18, ending15,867–15,979, identity99.987–99.994%. Main sequences thus share architecture; extra auxiliary sequences do not fully fit the long candidate (global-fit results retained, not interpreted as no local homology). There are2provisional structural REPRESENTATION families, not proven2independent complete mitochondrial molecules. Auxiliary identity/linkage remains unresolved within the short family.

## Existing read support and windows

Symmetric depth method: samtools depth -aa -G3844 -q0 -Q0, overlapping mates retained. Both candidate-wide sums and per-contig coordinates are reported, explicitly not concatenated molecules.100bp windows include clipping/discordant alignment-start counts, not independent fragment counts. C037mean170.938130×,median218×, breadth10=0.934269101,zero7. It has{len(low)}windows not completely≥10×; broad low-depth tail, not isolated global-depth noise. Other candidates' actual metrics are in read/window reports; same biological library is not counted repeatedly as independent support.

## Long-tail positional and repeat support

C037 alignment-defined shared-main endpoint15,979; following6,035bp mean{tailmean:.6f}×,zero7; shared-block baseline{baseline:.6f}×,ratio{ratio:.6f}. Exact31mer '{common}' occurs{count}times in the tail;20/30/60bp boundary anchors/combined contexts have roughly165–168occurrences. This is high-copy repeat representation; no exact biological copy number inferred from assembly or depth. Low tail depth in an expanded repeated reference must not be mislabeled repeat collapse or validated extension.

At this alignment endpoint C037spanning20/30=17/13, MAPQ≥20spanning20=0, structure-specific20/30=0. All long candidates' corresponding local evidence is recorded. Counts require continuous aligned M/=X blocks; reads internal to tail are not direct transition proof. Actual two-mate coordinates, orientation, empirical inserts, discordance and clipping are retained. Pair association in repeats does not validate exact copy number. The chosen endpoint is not asserted a unique biological insertion boundary.

Cross-contig primary pair associations, where observed, are retained separately with both-MAPQ20 counts. These signals are not automatically unique exact contig connections and do not establish order, orientations or a complete molecule. No manual joining, artificial reconciliation or unsupported specificity claims were made.

## Filtered controls

Historical GO10,310bp and NOVO10,305bp fit the long shared sequence exactly and the short principal sequence at≈99.98%, no indels. Both TRUNCATED_COMPATIBLE_STRUCTURE; they do not provide competing complete internal architectures or independently validate the6kb repetitive tail. FILTERED_CORE_CONTAINED_IN_PRIMARY_ARCHITECTURE=NOT_APPLICABLE (no PRIMARY); contained in both observed principal architecture families=YES.

## Conservative decision

ASSEMBLY_CONVERGENCE = PARTIAL (shared principal architecture and long configuration recur; full repeat architecture not resolved)
BEST_SUPPORTED_ARCHITECTURE = SHARED_MAIN_SEQUENCE; exact repeat-copy and auxiliary architecture unresolved
INTERNAL_ARCHITECTURE = AMBIGUOUS
SAMPLE348_PRIMARY = NOT_YET_DEFINED
PRIMARY_BP = NOT_APPLICABLE
PRIMARY_CONTIGS = NOT_APPLICABLE
PRIMARY_CONFIDENCE = NOT_APPLICABLE
ALTERNATIVES = H01(C037–C040); H02(C078–C083), unresolved representations, not promoted PRIMARY
LONG_CANDIDATE_EXTENSION_SUPPORT = AMBIGUOUS_REPETITIVE_EXTENSION; no specific positional support at tested transition
CIRCULARIZATION_STATUS = NOT_TESTED_NO_STRUCTURALLY_RESOLVED_PRIMARY
SAMPLE348_STRUCTURAL_CURATION = INCOMPLETE
SAMPLE348_MITOFINDER_ALLOWED = NO
NEXT_REQUIRED_ANALYSIS = unique-region-to-auxiliary paired-end linkage phasing to establish auxiliary contig placement; exact long repeat-copy resolution may require long-range molecular evidence

No END→START test: eligibility condition failed. No MitoFinder, sequence sanitization, assembly or additional species. This assessment does not declare complete mitochondrial gene content or biological absence of genes. Further local contig linkage is a separate possible task, not automatically initiated; no blanket PE150 information-limit declaration based only on this comparison.
'''
md=md.replace('There are2provisional structural REPRESENTATION families, not proven2independent complete mitochondrial molecules. Auxiliary identity/linkage remains unresolved within the short family.','There are3provisional structural REPRESENTATION families: long single-contig; short main plus two auxiliaries; short main plus one auxiliary. These are not proven3independent complete mitochondrial molecules. The two-auxiliary and one-auxiliary forms are retained separately, rather than automatically collapsed based on main-contig similarity.')
md=md.replace('ALTERNATIVES = H01(C037–C040); H02(C078–C083), unresolved representations, not promoted PRIMARY','ALTERNATIVES = H01(C037–C040); H02(C078,C079); H03(C080–C083), unresolved representations, not promoted PRIMARY')
(R/'reports/348_final_structural_assessment.md').write_text(md)
result=dict(sample=348,species='Chiasmocleis veracruz',candidates=10,single_contig=4,multicontig=6,C037_bp=22014,C078_total_bp=18072,C079_total_bp=18039,representation_families=2,C078_C079_main_identity=mainpair['identity'],C037_tail_depth_to_shared_baseline=ratio,primary='NOT_YET_DEFINED',internal_architecture='AMBIGUOUS',curation='INCOMPLETE',circularization='NOT_TESTED_NO_STRUCTURALLY_RESOLVED_PRIMARY',mitofinder_allowed='NO')
result['representation_families']=3
(W/'final_results.json').write_text(json.dumps(result,indent=2));print(json.dumps(result));print('PER_CONTIG',json.dumps(contigs));print('PAIR_ASSOCIATIONS',json.dumps(links))
