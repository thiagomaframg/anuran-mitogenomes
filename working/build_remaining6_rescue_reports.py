#!/usr/bin/env python3
"""Consolidate existing rescue inventories and assessments; read-only inputs."""
import csv
import re
from pathlib import Path

ROOT = Path.cwd()
REPORTS = ROOT / "reports"

def read_tsv(name):
    p = REPORTS / name
    if not p.exists():
        return []
    with p.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write_tsv(name, fields, rows):
    with (REPORTS / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

def fasta_stats(path_text):
    if not path_text:
        return None
    p = Path(path_text)
    if not p.is_absolute():
        p = ROOT / p
    if not p.exists():
        return None
    seqs, current = [], []
    for line in p.read_text().splitlines():
        if line.startswith(">"):
            if current: seqs.append("".join(current))
            current = []
        elif line.strip():
            current.append("".join(line.split()).upper())
    if current: seqs.append("".join(current))
    if not seqs:
        return None
    return {"n": len(seqs), "total": sum(map(len, seqs)), "longest": max(map(len, seqs)),
            "non_acgt": sum(sum(ch not in "ACGT" for ch in s) for s in seqs)}

sample_meta = {
    "164": ("Chiasmocleis schubarti", "164_candidate_inventory.tsv", "164_candidate_read_support.tsv"),
    "211": ("Trachycephalus mesophaeus", "211_candidate_inventory.tsv", "211_candidate_read_support.tsv"),
    "230": ("Nyctimantis brunoi", "230_candidate_inventory.tsv", None),
    "283": ("Phyllodytes maculosus", "283_candidate_inventory.tsv", "283_candidate_read_support.tsv"),
    "284": ("Phyllodytes melanomystax", "284_candidate_inventory.tsv", "284_candidate_read_support.tsv"),
    "348": ("Chiasmocleis veracruz", "348_candidate_inventory.tsv", "348_structural_hypothesis_read_support.tsv"),
}

inventory = []
gene_rows = []
for sample, (species, inv_name, support_name) in sample_meta.items():
    inv = read_tsv(inv_name)
    support = read_tsv(support_name) if support_name else []
    support_by_id = {r.get("candidate", r.get("candidate_id", "")): r for r in support}
    for r in inv:
        cid = r.get("candidate_id", "")
        src = r.get("source", r.get("origin", ""))
        path = r.get("absolute_path", r.get("path", ""))
        bp = r.get("bp", r.get("total_fasta_bp", r.get("bp_total", "")))
        ncontigs = r.get("number_of_contigs", "")
        longest = r.get("main_contig_bp", "")
        fs = fasta_stats(path)
        if fs:
            bp = fs["total"]
            ncontigs = fs["n"]
            longest = fs["longest"]
            if not r.get("non_ACGT", r.get("non_ACGT_count", "")):
                r["non_ACGT"] = str(fs["non_acgt"])
        if not longest:
            lengths = r.get("individual_contig_lengths", "")
            if lengths:
                try: longest = max(int(x) for x in lengths.split(";"))
                except ValueError: longest = "NOT_DETERMINED"
        s = support_by_id.get(cid, {})
        zero_cov = s.get("zero_coverage_bp", "NOT_DETERMINED")
        if sample == "164" and cid == "C063": zero_cov = "12 (from C063 characterization)"
        bam_record = r.get("existing_BAM", r.get("BAM", ""))
        map_status = r.get("mapping_status", "")
        if not map_status:
            map_status = "EXISTING_BAM_RECORDED" if bam_record and bam_record not in {"NA", ""} else "NO_VALIDATED_BAM_RECORDED"
        inventory.append({
            "sample": sample, "species": species, "candidate_id": cid, "assembler_run": src,
            "fasta_path": path, "number_of_contigs": ncontigs, "total_bp": bp,
            "longest_contig_bp": longest or "NOT_DETERMINED",
            "circularization_claim": r.get("NOVOPlasty_circularization_claim", r.get("circularization_claim", "NOT_DETERMINED")),
            "read_validation_status": map_status or "NOT_DETERMINED",
            "mean_depth": s.get("mean_depth", r.get("mean_depth_existing", r.get("mean_depth", "NOT_DETERMINED"))),
            "breadth1": s.get("breadth1", r.get("breadth_1x_existing", r.get("breadth_1x", "NOT_DETERMINED"))),
            "breadth10": s.get("breadth10", r.get("breadth_10x_existing", r.get("breadth_10x", "NOT_DETERMINED"))),
            "zero_coverage_bp": zero_cov,
            "ambiguous_bases": r.get("non_ACGT", r.get("non_ACGT_count", "NOT_DETERMINED")),
            "structural_family": r.get("structural_hypothesis", r.get("exact_sequence_class", "NOT_DETERMINED")),
            "inventory_source": inv_name,
        })

# Add historical/filtered representations omitted as distinct rows from some candidate manifests.
extra_inventory = [
    ("164","Chiasmocleis schubarti","FILTERED_NOVO","historical filtered NOVOPlasty","pilot/CO784/Chiasmocleis_schubarti/novoplasty/filtered_run1Contigs_1_CO784_164_filtered.fasta",1,5085,5085,"NO","NOT_MAPPED","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","partial; not gene-audited"),
    ("164","Chiasmocleis schubarti","FILTERED_GETORGANELLE","historical filtered GetOrganelle","pilot/CO784/Chiasmocleis_schubarti/getorganelle/filtered_run2/filtered_animal_mt.K105.scaffolds.graph1.1.path_sequence.fasta",1,8513,8513,"NO","NOT_MAPPED","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","partial; not gene-audited"),
    ("211","Trachycephalus mesophaeus","HISTORICAL_MITOFINDER_CORE","historical MitoFinder-derived contig","pilot/Trachycephalus_mesophaeus/mitofinder_py2_assembly/results/mitofinder_contig.fasta",1,15953,15953,"NO","EXISTING_HISTORICAL_OUTPUT","51.17–66.00 on equivalent C054–C059 core family","0.996–1.000","0.954–1.000","0–71","0","37 canonical genes previously annotated"),
    ("230","Nyctimantis brunoi","HISTORICAL_CORE_16397","historical MitoFinder core","pilot/Nyctimantis_brunoi/annotation/mitofinder/annotation.fasta",1,16397,16397,"NO","HISTORICAL_OUTPUT","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","0","37 canonical genes historically documented"),
    ("230","Nyctimantis brunoi","OPTION1_18776","historical NOVOPlasty Option 1","pilot/Nyctimantis_brunoi/candidates/options/Option_1.fasta",1,18776,18776,"YES (filename only)","PARTIAL_EXISTING_MAPPING","116.177 extension","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","41 total ambiguous/non-ACGT in prior audit","repeat-mediated terminal extension"),
    ("230","Nyctimantis brunoi","FILTERED_NOVO","historical filtered NOVOPlasty","pilot/Nyctimantis_brunoi/novoplasty/filtered_run1Contigs_1_CO784_230_filtered.fasta",1,10959,10959,"NO","NOT_MAPPED","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","partial historical filtered representation"),
    ("230","Nyctimantis brunoi","FILTERED_GETORGANELLE","historical filtered GetOrganelle","pilot/Nyctimantis_brunoi/getorganelle/filtered_run2/filtered_animal_mt.K105.scaffolds.graph1.1.path_sequence.fasta",1,10959,10959,"NO","NOT_MAPPED","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","NOT_DETERMINED","partial historical filtered representation"),
]
for x in extra_inventory:
    (sample,species,cid,src,path,nc,bp,longest,circ,mstat,depth,b1,b10,zero,ambig,note)=x
    fs = fasta_stats(path)
    if fs:
        nc, bp, longest = fs["n"], fs["total"], fs["longest"]
        if ambig == "NOT_DETERMINED": ambig = str(fs["non_acgt"])
    inventory.append({"sample":sample,"species":species,"candidate_id":cid,"assembler_run":src,"fasta_path":path,"number_of_contigs":nc,"total_bp":bp,"longest_contig_bp":longest,"circularization_claim":circ,"read_validation_status":mstat,"mean_depth":depth,"breadth1":b1,"breadth10":b10,"zero_coverage_bp":zero,"ambiguous_bases":ambig,"structural_family":note,"inventory_source":"existing historical/context reports"})

# Include additional unfiltered run-output candidates not represented as rows in the final manifests.
aliases = {
 "164":["Chiasmocleis schubarti","Chiasmocleis_schubarti"],
 "211":["Trachycephalus mesophaeus","Trachycephalus_mesophaeus"],
 "230":["Nyctimantis brunoi","Nyctimantis_brunoi"],
 "283":["Phyllodytes maculosus","Phyllodytes_maculosus"],
 "284":["Phyllodytes melanomystax","Phyllodytes_melanomystax"],
 "348":["Chiasmocleis veracruz","Chiasmocleis_veracruz"],
}
known_paths=set()
for r in inventory:
    p=Path(r["fasta_path"])
    if not p.is_absolute(): p=ROOT/p
    known_paths.add(str(p.resolve()))
for sample,(species,_,_) in sample_meta.items():
    for p in (ROOT/"pilot").rglob("*.fasta"):
        ps=str(p)
        if not any(a in ps for a in aliases[sample]) or "unfiltered" not in ps.lower():
            continue
        if not any(mark in p.name for mark in ("Contigs_1", "Option", "Circularized")):
            continue
        if str(p.resolve()) in known_paths: continue
        fs=fasta_stats(str(p))
        if not fs: continue
        seed=next((part for part in p.parts if part.startswith("seed_")),"NOT_DETERMINED")
        km=re.search(r"k(\d+)",p.name)
        inventory.append({"sample":sample,"species":species,"candidate_id":"RUNFILE_"+p.stem,
          "assembler_run":"UNFILTERED_RUN_OUTPUT_NOT_IN_FINAL_MANIFEST","fasta_path":str(p.relative_to(ROOT)),
          "number_of_contigs":fs["n"],"total_bp":fs["total"],"longest_contig_bp":fs["longest"],
          "circularization_claim":"FILENAME_ONLY" if "Circularized" in p.name else "NO_DOCUMENTED_CLAIM",
          "read_validation_status":"NOT_IN_FINAL_CANDIDATE_MANIFEST","mean_depth":"NOT_DETERMINED",
          "breadth1":"NOT_DETERMINED","breadth10":"NOT_DETERMINED","zero_coverage_bp":"NOT_DETERMINED",
          "ambiguous_bases":fs["non_acgt"],"structural_family":"NOT_CLASSIFIED_IN_FINAL_MANIFEST",
          "inventory_source":"filesystem candidate FASTA discovered read-only"})

# Explicit gene-content evidence only; unknown calls are not treated as absences.
gene_rows += [
 {"sample":"164","representation":"shared_core_G01/G02/G03 block","bp":"15107","PCGs":"NOT_ESTABLISHED","rRNAs":"NOT_ESTABLISHED","tRNAs":"NOT_ESTABLISHED","canonical_genes":"NOT_ESTABLISHED","missing_or_partial":"NOT_DETERMINED","genes_in_uncertain_region":"NOT_DETERMINED","evidence":"Existing MitoFinder comparison calls vary; report labels conflict with the structural group manifest (e.g. G02/C063 versus G02/C009). G02/C009 result reports 37 calls, but cannot be assigned to shared core without resolving ID lineage.","status":"AMBIGUOUS_EVIDENCE_MAPPING"},
 {"sample":"164","representation":"G02/C009 per historical MitoFinder assessment","bp":"22011","PCGs":"13/13","rRNAs":"2/2","tRNAs":"22/22","canonical_genes":"37/37","missing_or_partial":"NONE_REPORTED","genes_in_uncertain_region":"NOT_DETERMINED","evidence":"MitoFinder report says G02/C009 COMPLETE_37, while structural_hypothesis_groups maps G02=C063 and G03=C009; retained as documented discrepancy, not assigned to core.","status":"DOCUMENTED_ID_CONFLICT"},
 {"sample":"164","representation":"C063 / G02 according to structural groups","bp":"22014 main contig","PCGs":"NOT_DETERMINED","rRNAs":"NOT_DETERMINED","tRNAs":"NOT_DETERMINED","canonical_genes":"NOT_DETERMINED","missing_or_partial":"NOT_DETERMINED","genes_in_uncertain_region":"NOT_DETERMINED","evidence":"MitoFinder report says G01/C063 yielded no mitochondrial contig; historical annotation not informative for this representation.","status":"NOT_ANNOTATED_IN_EXISTING_EVIDENCE"},
 {"sample":"211","representation":"HISTORICAL_MITOFINDER_CORE","bp":"15953","PCGs":"13/13","rRNAs":"2/2","tRNAs":"22/22","canonical_genes":"37/37","missing_or_partial":"NONE_REPORTED","genes_in_uncertain_region":"NONE in core; extension outside core unresolved","evidence":"Existing MitoFinder gene-content comparison: historical core and C048/C049/C001 main contigs recover 37 in the same order; core fully contained in longer candidates. Core termini are in the noncoding/repeat-associated region per structural assessment.","status":"DOCUMENTED_COMPLETE_37"},
 {"sample":"211","representation":"C001 terminal extension","bp":"1873 nominal extra","PCGs":"0 reported","rRNAs":"0 reported","tRNAs":"0 reported","canonical_genes":"NO_ADDITIONAL_CANONICAL_CALLS_REPORTED","missing_or_partial":"NONE attributable to extension in annotation comparison","genes_in_uncertain_region":"NO canonical genes reported in extension","evidence":"Existing assessment describes extension predominantly noncoding/repetitive or unresolved; no evidence extension adds canonical genes.","status":"NONCODING_REPEAT_EXTENSION_UNRESOLVED"},
 {"sample":"230","representation":"HISTORICAL_CORE_16397","bp":"16397","PCGs":"13/13","rRNAs":"2/2","tRNAs":"22/22","canonical_genes":"37/37","missing_or_partial":"NONE_REPORTED","genes_in_uncertain_region":"NOT_DETERMINED; repeat/noncoding region remains unresolved","evidence":"Historical annotation artifacts explicitly document complete canonical complement; not rerun.","status":"DOCUMENTED_COMPLETE_37"},
 {"sample":"230","representation":"C044","bp":"17686","PCGs":"13/13","rRNAs":"2/2","tRNAs":"NOT_CONFIRMED (MiTFi 0 technical hits)","canonical_genes":"15/37 formally recovered; tRNA complement unresolved, not absent","missing_or_partial":"22 tRNAs annotation-limited","genes_in_uncertain_region":"NOT_DETERMINED","evidence":"Existing diagnostic MitoFinder raw GFF recovers 13 PCGs + 2 rRNAs; invalid * residues prevented MiTFi tRNA calls.","status":"ANNOTATION_LIMITED"},
 {"sample":"230","representation":"OPTION1_18776","bp":"18776","PCGs":"13/13","rRNAs":"2/2","tRNAs":"NOT_CONFIRMED (MiTFi 0 technical hits)","canonical_genes":"15/37 formally recovered; tRNA complement unresolved, not absent","missing_or_partial":"22 tRNAs annotation-limited","genes_in_uncertain_region":"NOT_DETERMINED","evidence":"Existing diagnostic MitoFinder raw GFF recovers 13 PCGs + 2 rRNAs; invalid * residues prevented MiTFi tRNA calls.","status":"ANNOTATION_LIMITED"},
]
for sample, rep, bp, note in [
 ("283","C013 long candidate","22006","No existing gene annotation report for this rescue assessment; coverage is uneven and no shared-core boundary is established."),
 ("284","C021 long candidate","22008","No existing gene annotation report for this rescue assessment; sequence coverage is high but seven structural families and extension topology unresolved."),
 ("348","C037 long configuration","22014","No existing candidate gene annotation; tail has low relative depth and high-copy tandem-repeat context."),
 ("348","C078/C079 main contigs","15850/15860","No existing candidate gene annotation; main block has high depth, but auxiliary linkage/order/orientation are unresolved.")]:
    gene_rows.append({"sample":sample,"representation":rep,"bp":bp,"PCGs":"NOT_DETERMINED","rRNAs":"NOT_DETERMINED","tRNAs":"NOT_DETERMINED","canonical_genes":"NOT_DETERMINED","missing_or_partial":"NOT_DETERMINED","genes_in_uncertain_region":"NOT_DETERMINED","evidence":note,"status":"NOT_ANNOTATED_IN_EXISTING_EVIDENCE"})

# Keep every inventoried candidate visible in gene-content table; undocumented calls remain unknown.
known_reps = {(r["sample"], r["representation"]) for r in gene_rows}
for r in inventory:
    key = (r["sample"], r["candidate_id"])
    if key in known_reps:
        continue
    gene_rows.append({"sample":r["sample"],"representation":r["candidate_id"],"bp":r["total_bp"],
      "PCGs":"NOT_DETERMINED","rRNAs":"NOT_DETERMINED","tRNAs":"NOT_DETERMINED","canonical_genes":"NOT_DETERMINED",
      "missing_or_partial":"NOT_DETERMINED","genes_in_uncertain_region":"NOT_DETERMINED",
      "evidence":"No candidate-specific gene-content result found in the preserved final reports; not interpreted as biological absence.",
      "status":"NOT_ANNOTATED_IN_EXISTING_EVIDENCE"})

core_rows = [
 {"sample":"164","species":"Chiasmocleis schubarti","best_supported_core":"shared G01/G02/G03 mitochondrial block","core_bp":"15107","read_support":"strong internal/shared block; C063 overall mean 81.631x, breadth10 0.998338, zero 12; core-specific summary not separately tabulated","gene_complement":"NOT_ESTABLISHED for exact shared block","extension_bp":"C063 6907 bp outside shared block; other long classes have ~6897–6904 bp flanks","extension_evidence":"extension mean depth for C063 43.182x, breadth10 1.0, zero 0; repeat context ambiguous and transitions non-specific","extension_class":"REPETITIVE_TOPOLOGY_UNRESOLVED","architecture":"UNRESOLVED_WITH_PE150; six provisional structural groups; no primary","artemis_status":"ADDITIONAL_TARGETED_ANALYSIS_REQUIRED","why":"Resolve candidate/group-to-annotation ID discrepancy and map gene calls onto the shared 15107-bp block before claiming gene completeness.","next_targeted_analysis":"Reconcile original FASTA/GFF identities and existing gene annotations; then inspect which canonical genes lie on the shared block vs tails."},
 {"sample":"211","species":"Trachycephalus mesophaeus","best_supported_core":"H001 / C054-C059 core family","core_bp":"15953","read_support":"strong; equivalent core family means ~50.8–66.0x, breadth10 ~0.954–1.000, zero 0–71 depending candidate","gene_complement":"37/37 documented (13 PCGs, 2 rRNAs, 22 tRNAs)","extension_bp":"C001 nominal 1873 bp (split terminal representation); also 304 and 452–454 bp alternative extensions","extension_evidence":"C001 extension mean ~59.47x, breadth10 ~0.975, zero 0; read associations repeat-ambiguous; extension has no reported extra canonical genes","extension_class":"REPETITIVE_TOPOLOGY_UNRESOLVED","architecture":"complete gene-bearing core, extension topology ambiguous","artemis_status":"ARTEMIS_RESCUE_READY","why":"A continuous 15953-bp historical core has documented 37 genes and read support; no artificial joins required. Preserve extension uncertainty.","next_targeted_analysis":"None required before manual Artemis review of core; treat repeat-mediated terminal context as unresolved."},
 {"sample":"230","species":"Nyctimantis brunoi","best_supported_core":"historical MitoFinder core","core_bp":"16397","read_support":"core identified historically; direct quantitative core metrics not summarized in retained final assessment; structural comparisons show shared high-identity backbone","gene_complement":"37/37 documented (13 PCGs, 2 rRNAs, 22 tRNAs)","extension_bp":"C044 +1289 nominal; Option1 +2379 nominal","extension_evidence":"extension depth present (C044 ~137.032x; Option1 ~116.177x), but boundary spans occur in repeat context and do not phase architectures","extension_class":"REPETITIVE_TOPOLOGY_UNRESOLVED","architecture":"complete gene-bearing core; full noncoding/topology unresolved","artemis_status":"ARTEMIS_RESCUE_READY","why":"Historical core already has COMPLETE_37, making it a conservative contiguous Artemis input without resolving repetitive noncoding topology.","next_targeted_analysis":"None required to open core in Artemis; later manually inspect flanks/repetitive region, retaining no complete topology claim."},
 {"sample":"283","species":"Phyllodytes maculosus","best_supported_core":"no unique shared core established","core_bp":"NOT_ESTABLISHED","read_support":"C013 22,006 bp mean 60.478x, breadth10 0.597246, zero 130; low-depth regions are broad and coverage uneven","gene_complement":"NOT_DETERMINED for shared core or low-depth segments","extension_bp":"NOT_ESTABLISHED","extension_evidence":"C013 full representation not uniformly supported; 6 singleton classes; filtered NOVO 7727 and GO 5853 partial","extension_class":"LOW_SUPPORT / REPETITIVE_TOPOLOGY_UNRESOLVED","architecture":"UNRESOLVED_WITH_PE150","artemis_status":"NO_DEFENSIBLE_REPRESENTATION_YET","why":"No numeric high-confidence shared backbone and candidate gene content is not documented; low breadth prevents treating C013 as a whole-molecule input.","next_targeted_analysis":"Targeted gene-content and coverage localization across C013-C018/C073 to identify any contiguous adequately supported gene-bearing backbone."},
 {"sample":"284","species":"Phyllodytes melanomystax","best_supported_core":"candidate-specific mitochondrial backbone within long unfiltered family; boundary not established","core_bp":"NOT_ESTABLISHED","read_support":"C021 22,008 bp mean 98.799846x, breadth10 0.997728, zero 6; sequence support strong, seven provisional families","gene_complement":"NOT_DETERMINED in existing candidate-specific gene-content reports","extension_bp":"C021 nominally ~6.1 kb beyond typical ~15.9-kb backbone only as approximation; no unique boundary",
  "extension_evidence":"High coverage throughout does not establish copy/topological placement; repetitive extension linkage ambiguous","extension_class":"REPETITIVE_BUT_SUPPORTED sequence; topology unresolved","architecture":"UNRESOLVED_WITH_PE150","artemis_status":"ADDITIONAL_TARGETED_ANALYSIS_REQUIRED","why":"C021 is a strong candidate sequence, but no shared core boundary or gene annotation currently ties gene complement to an unambiguous representation.","next_targeted_analysis":"Diagnostic gene-content comparison of C021 and structural-group representatives, then determine whether all canonical genes are in a shared backbone."},
 {"sample":"348","species":"Chiasmocleis veracruz","best_supported_core":"shared main contig architecture (C078/C079 main; related H01/H03 blocks)","core_bp":"~15900","read_support":"very strong in main block; C078/C079 aggregate depth ~227.2–227.6x, breadth10 ~0.9967–0.9979, zero 0; main contig itself near 15.85–15.86 kb","gene_complement":"NOT_DETERMINED in existing candidate annotations","extension_bp":"C037 tail ~6035 bp; C078/C079 have separate auxiliary contigs; H03 has one auxiliary","extension_evidence":"C037 tail mean 11.82x vs shared block 236.60x, anchors repeated ~165–168 times. Auxiliary read pairs associate but no unique order/orientation/connection.","extension_class":"REPETITIVE_TOPOLOGY_UNRESOLVED","architecture":"three provisional representation families; no complete molecule established","artemis_status":"ADDITIONAL_TARGETED_ANALYSIS_REQUIRED","why":"A strong ~15.9-kb contiguous core is available, but existing artifacts do not establish whether it contains the full 37-gene complement.","next_targeted_analysis":"Diagnostic annotation/content audit of each independent main-contig representation, excluding auxiliary concatenation."},
]

write_tsv("co784_remaining6_rescue_inventory.tsv", ["sample","species","candidate_id","assembler_run","fasta_path","number_of_contigs","total_bp","longest_contig_bp","circularization_claim","read_validation_status","mean_depth","breadth1","breadth10","zero_coverage_bp","ambiguous_bases","structural_family","inventory_source"], inventory)
write_tsv("co784_remaining6_gene_content.tsv", ["sample","representation","bp","PCGs","rRNAs","tRNAs","canonical_genes","missing_or_partial","genes_in_uncertain_region","evidence","status"], gene_rows)
write_tsv("co784_remaining6_core_extension_analysis.tsv", list(core_rows[0].keys()), core_rows)

md = """# Resgate documental para curadoria manual no Artemis — seis amostras\n\nEscopo: consolidação de inventários, relatórios de arquitetura/read validation e conteúdo gênico já existente. Não houve montagem, remapeamento, anotação diagnóstica nova, rotação, concatenação ou modificação de FASTA/anotação. Os seis mitogenomas anteriormente chamados final-curated ficam fora desta etapa; seu estado é somente `READY_FOR_MANUAL_ARTEMIS_CURATION`.\n\n`COMPLETE_TOPOLOGY_UNRESOLVED` não impede usar um core conservador como entrada de revisão manual. Em contrapartida, os claims de circularização não foram usados para promover qualquer sequência.\n\n## Síntese\n\n| Sample | Espécie | Core mais defensável | bp | Genes documentados no core | Limitação | Artemis |\n|---|---|---:|---:|---|---|---|\n| 230 | Nyctimantis brunoi | core histórico MitoFinder | 16,397 | 37/37 | extensão repetitiva / topologia incompleta | ARTEMIS_RESCUE_READY |\n| 211 | Trachycephalus mesophaeus | H001 / família C054–C059 | 15,953 | 37/37 | extensões terminais repetitivas, sem genes adicionais demonstrados | ARTEMIS_RESCUE_READY |\n| 348 | Chiasmocleis veracruz | bloco principal compartilhado | ~15,900 | não determinado | cauda/tigs auxiliares sem conexão molecular resolvida | ADDITIONAL_TARGETED_ANALYSIS_REQUIRED |\n| 164 | Chiasmocleis schubarti | bloco compartilhado | 15,107 | não determinado com segurança | chamadas históricas contradizem o mapeamento dos IDs de grupos | ADDITIONAL_TARGETED_ANALYSIS_REQUIRED |\n| 284 | Phyllodytes melanomystax | backbone candidato em famílias longas | limite não estabelecido | não determinado | C021 tem forte suporte de sequência, mas 7 grupos e boundary de extensão não resolvido | ADDITIONAL_TARGETED_ANALYSIS_REQUIRED |\n| 283 | Phyllodytes maculosus | nenhum core compartilhado estabelecido | — | não determinado | breadth10 baixa/heterogênea e nenhum limite de backbone | NO_DEFENSIBLE_REPRESENTATION_YET |\n\n## Avaliação por amostra\n\n### 230 — Nyctimantis brunoi\n\n`BEST_SUPPORTED_CORE = historical MitoFinder core`; `CORE_BP = 16397`; a anotação histórica existente documenta 13 PCGs, 2 rRNAs e 22 tRNAs. C044 (17,686 bp) e Option 1 (18,776 bp) adicionam sequências com profundidade, mas as transições são repetitivas e não resolvem a topologia. A anotação diagnóstica preservada dos candidatos longos recupera 13 PCGs + 2 rRNAs; MiTFi teve zero tRNAs por limitação técnica associada a símbolos `*` nos FASTAs originais, portanto isso não é evidência biológica de ausência. O core histórico é uma representação contínua e defensável para Artemis sem afirmar mitogenoma/topologia completos.\n\n`ARTEMIS_RESCUE_STATUS = ARTEMIS_RESCUE_READY`\n`NEXT_TARGETED_ANALYSIS = NONE before manual Artemis review of the 16,397-bp core; retain repetitive noncoding/topology limitation.`\n\n### 211 — Trachycephalus mesophaeus\n\n`BEST_SUPPORTED_CORE = historical 15,953-bp H001 / core family C054–C059`. A anotação MitoFinder preservada recuperou 37 genes em H001 e nos main contigs comparados. As extensões de 304, 452–454 e 1,873 bp não demonstram genes canônicos adicionais; a extensão de C001 tem cobertura, porém os pares e anchors permanecem repeat-mediated/ambíguos. A sequência de core é contínua, fortemente apoiada e utilizável como alvo de curadoria manual, sem incorporar fragmentos H002/H003 ou extensão não resolvida.\n\n`ARTEMIS_RESCUE_STATUS = ARTEMIS_RESCUE_READY`\n`NEXT_TARGETED_ANALYSIS = NONE required before manual Artemis review of the 15,953-bp core.`\n\n### 348 — Chiasmocleis veracruz\n\n`BEST_SUPPORTED_CORE = shared main-contig block ≈15.9 kb`. Os main contigs C078/C079 têm profundidade alta e são quase idênticos; seus auxiliares não têm ordem/orientação/conexão única demonstrada. H01/C037–C040 contém cauda de ~6,035 bp com média ~11.82× contra ~236.60× no bloco compartilhado e anchors repetidos muitas vezes. O conteúdo gênico do core não aparece nos relatórios existentes: não é defensável dizer ainda que contenha 37 genes.\n\n`ARTEMIS_RESCUE_STATUS = ADDITIONAL_TARGETED_ANALYSIS_REQUIRED`\n`NEXT_TARGETED_ANALYSIS = diagnosticar conteúdo gênico dos main contigs separadamente; manter todos auxiliares isolados, sem concatenação.`\n\n### 164 — Chiasmocleis schubarti\n\n`BEST_SUPPORTED_CORE = shared block 15,107 bp`. A cobertura/read support do backbone é forte, mas o relatório de anotação associa `G02/C009` ao complemento 37 enquanto a tabela de grupos liga G02 a C063 e C009 a outro grupo. Além disso, C063 teve chamada de anotação sem contig mitocondrial no relatório final. Como a identidade de candidato/GFF não é consistente, os 37 genes não podem ser atribuídos com segurança ao shared core. A extensão de ~6.9 kb é repeat-mediated e as transições não são específicas.\n\n`ARTEMIS_RESCUE_STATUS = ADDITIONAL_TARGETED_ANALYSIS_REQUIRED`\n`NEXT_TARGETED_ANALYSIS = reconciliar sequências/hash/GFF por candidate ID e sobrepor as coordenadas das chamadas existentes ao bloco comum de 15,107 bp.`\n\n### 284 — Phyllodytes melanomystax\n\nC021 (22,008 bp) tem forte suporte de sequência (média 98.80×; breadth10 0.997728; 6 bases zero), mas os relatórios preservam sete famílias não equivalentes e não delimitam core/extension de modo único. Os candidatos filtrados são parciais. Não há anotação gênica candidata específica nos relatórios finais da amostra. Portanto a cobertura não basta para identificar o trecho gene-bearing compartilhado.\n\n`ARTEMIS_RESCUE_STATUS = ADDITIONAL_TARGETED_ANALYSIS_REQUIRED`\n`NEXT_TARGETED_ANALYSIS = auditoria diagnóstica de gene-content em C021 e representantes dos grupos; definir se o backbone e o conteúdo gênico são compartilhados antes de escolher input Artemis.`\n\n### 283 — Phyllodytes maculosus\n\nC013 (22,006 bp) tem média ~60.48× mas breadth10 somente 0.597246 e 130 bases sem cobertura; outros candidatos longos têm breadth10 igualmente baixa. Seis candidatos unfiltered são classes singleton nos relatórios existentes; não há core compartilhado quantitativamente estabelecido nem anotação gênica existente que mostre quais genes caem em trechos sustentados. Os filtered 7,727/5,853 bp são parciais.\n\n`ARTEMIS_RESCUE_STATUS = NO_DEFENSIBLE_REPRESENTATION_YET`\n`NEXT_TARGETED_ANALYSIS = localizar cobertura e conteúdo gênico nos segmentos contíguos existentes para ver se algum backbone defensável emerge; não tratar C013 completo como suporte uniforme.`\n\n## Priorização operacional\n\n1. **230** — core de 16,397 bp e 37 genes já documentados; mais direto para Artemis.\n2. **211** — core de 15,953 bp e 37 genes documentados; extensão excluída conservadoramente.\n3. **348** — bloco principal forte e ~15.9 kb; falta somente estabelecer conteúdo gênico do bloco sem unir auxiliaries.\n4. **164** — core 15,107 bp forte, mas há discrepância rastreável entre IDs de grupo e chamadas gênicas.\n5. **284** — sequência de C021 tem excelente breadth, mas 7 grupos e nenhum core/gene complement estabelecido nos relatórios disponíveis.\n6. **283** — baixa breadth global em candidatos longos e shared core não determinado.\n\n`READY_FOR_ARTEMIS_NOW = [230, 211]`\n`POSSIBLE_AFTER_TARGETED_ANALYSIS = [348, 164, 284]`\n`NO_DEFENSIBLE_REPRESENTATION = [283]`\n`RECOMMENDED_NEXT_SAMPLE = 230`\n\n## Limites e ressalvas de inventário\n\nO TSV de inventário consolida todos os candidate IDs listados nos manifests finais existentes e adiciona representações históricas/filtered explicitamente citadas nos relatórios. Alguns manifests agregam vários arquivos/run outputs e não expõem uma linha por cada execução raw; tais arquivos não foram reclassificados como hipóteses independentes aqui. Valores sem medição ou sem anotação existente estão explicitamente `NOT_DETERMINED`, não inferidos.\n"""
(REPORTS / "co784_remaining6_artemis_rescue_assessment.md").write_text(md)
print(f"inventory_rows={len(inventory)} gene_content_rows={len(gene_rows)} core_assessments={len(core_rows)}")
