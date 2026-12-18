#!/usr/bin/env python3
"""Write sequence-first sample-164 diagnostic reports; never edits source assemblies."""
from pathlib import Path
import csv, hashlib
from Bio import SeqIO

ROOT=Path.cwd(); REPORTS=ROOT/"reports"; TMP=ROOT/"working/164_sequence_first"
def read_tsv(p):
    with p.open() as f: return list(csv.DictReader(f,delimiter="\t"))
def norm(s): return "".join(str(s).upper().split())
def sha(s): return hashlib.sha256(norm(s).encode()).hexdigest()

# Sequence identity table from every contig in the explicit candidate inventory.
inv=read_tsv(REPORTS/"164_candidate_inventory.tsv")
execs=read_tsv(REPORTS/"164_mitofinder_execution.tsv")
ann_by_path={r["FASTA_path"]:r for r in execs}
contigs=[]
for row in inv:
    p=ROOT/row["path"]
    if not p.exists(): continue
    recs=list(SeqIO.parse(p,"fasta"))
    for i,rec in enumerate(recs):
        s=norm(rec.seq)
        contigs.append({"reported_candidate_ID":row["candidate_id"],"actual_path":str(p),
          "actual_header":rec.id,"contig_number":i+1,"contigs_in_file":len(recs),"bp":len(s),
          "sequence_SHA256":sha(s),"ambiguous_bases":sum(x not in "ACGT" for x in s),
          "is_main_contig":"YES" if rec.id==row["main_contig_id"] else "NO",
          "historical_annotation_IDs":(ann_by_path.get(row["path"],{}).get("group","")+":"+
             ann_by_path.get(row["path"],{}).get("selected_run","")+":"+
             ann_by_path.get(row["path"],{}).get("status","")) if row["path"] in ann_by_path else "NONE"})

filtered=[
 ("FILTERED_NOVO","pilot/CO784/Chiasmocleis_schubarti/novoplasty/filtered_run1Contigs_1_CO784_164_filtered.fasta"),
 ("FILTERED_GETORGANELLE","pilot/CO784/Chiasmocleis_schubarti/getorganelle/filtered_run2/filtered_animal_mt.K105.scaffolds.graph1.1.path_sequence.fasta")]
for label,path in filtered:
 p=ROOT/path
 if p.exists():
  recs=list(SeqIO.parse(p,"fasta"))
  main_idx=max(range(len(recs)),key=lambda j:len(recs[j].seq)) if recs else -1
  for i,rec in enumerate(recs):
   s=norm(rec.seq)
   contigs.append({"reported_candidate_ID":label,"actual_path":str(p),"actual_header":rec.id,
    "contig_number":i+1,"contigs_in_file":len(recs),"bp":len(s),"sequence_SHA256":sha(s),
    "ambiguous_bases":sum(x not in "ACGT" for x in s),"is_main_contig":"YES" if i==main_idx else "NO",
    "historical_annotation_IDs":"historical filtered output; no trustworthy complete gene annotation"})

hash_members={}
for r in contigs: hash_members.setdefault(r["sequence_SHA256"],[]).append(r["reported_candidate_ID"]+":"+r["actual_header"])
with (REPORTS/"164_candidate_identity_reconciliation.tsv").open("w") as f:
    cols=["reported_candidate_ID","actual_path","actual_header","contig_number","contigs_in_file","bp","sequence_SHA256","ambiguous_bases","is_main_contig","equivalent_sequences","historical_annotation_IDs"]
    w=csv.DictWriter(f,fieldnames=cols,delimiter="\t",lineterminator="\n"); w.writeheader()
    for r in contigs:
        r["equivalent_sequences"]=";".join(sorted(set(hash_members[r["sequence_SHA256"]])))
        w.writerow(r)

# Pairwise structure evidence is copied only from recorded comparisons and
# enriched with unambiguous main-sequence hashes from the reconciled inventory.
hash_by_c={r["candidate_id"]:r["main_contig_sha256"] for r in inv}
pairrows=read_tsv(REPORTS/"164_main_contig_pairwise.tsv")
with (REPORTS/"164_backbone_comparison.tsv").open("w") as f:
    cols=["candidate_A","candidate_A_sequence_SHA256","candidate_B","candidate_B_sequence_SHA256","aligned_bp","identity","A_coverage","B_coverage","relationship","interpretation"]
    w=csv.DictWriter(f,fieldnames=cols,delimiter="\t",lineterminator="\n"); w.writeheader()
    for r in pairrows:
        a,b=r["candidate_A"],r["candidate_B"]
        note="Existing main-contig alignment; candidate IDs are labels, sequence identity is the hash key."
        if {a,b}=={"C065","C071"}:
            note="Reported strict shared block 15,107 bp at 99.62%; C071-length representative is 15,165 bp, but sequence-level gene scan finds only CYTB, tRNA-Glu and partial ND6."
        if {a,b}=={"C009","C065"}:
            note="Distinct long architecture; high identity over only a partial alignment, not evidence that their annotations can be transferred."
        w.writerow({"candidate_A":a,"candidate_A_sequence_SHA256":hash_by_c.get(a,"NOT_IN_CURRENT_CANDIDATE_TABLE"),
          "candidate_B":b,"candidate_B_sequence_SHA256":hash_by_c.get(b,"NOT_IN_CURRENT_CANDIDATE_TABLE"),
          "aligned_bp":r["aligned_bp"],"identity":r["identity"],"A_coverage":r["A_coverage"],
          "B_coverage":r["B_coverage"],"relationship":r["relationship"],"interpretation":note})

# Sequence-homology observations for a representative of the 15,107-bp strict block.
genes=[
"ATP6","ATP8","COX1","COX2","COX3","CYTB","ND1","ND2","ND3","ND4","ND4L","ND5","ND6",
"rrnS","rrnL","tRNA-Ala","tRNA-Arg","tRNA-Asn","tRNA-Asp","tRNA-Cys","tRNA-Gln","tRNA-Glu","tRNA-Gly","tRNA-His","tRNA-Ile","tRNA-Leu","tRNA-Leu2","tRNA-Lys","tRNA-Met","tRNA-Phe","tRNA-Pro","tRNA-Ser","tRNA-Ser2","tRNA-Thr","tRNA-Trp","tRNA-Tyr","tRNA-Val"]
present={"CYTB":("PRESENT_COMPLETE_HOMOLOGY","510-1646 (+)","BLASTX vs existing vertebrate-mito protein reference; 379 aa HSP, 82.85% identity"),
         "ND6":("PARTIAL","5-439 (-); additional C-terminal segment not established in the shared block","BLASTX: 148 aa HSP of 167-aa reference; candidate boundary/continuity unresolved"),
         "tRNA-Glu":("PRESENT_PROVISIONAL","440-508 (-)","tRNAscan-SE 2.0.12 vertebrate mitochondrial model; anticodon TTC; score 93.1")}
with (REPORTS/"164_core_gene_content.tsv").open("w") as f:
    cols=["gene","present_in_strict_shared_backbone","present_in_unlinked_auxiliary_contig","completeness","strand","coordinates_in_representative","annotation_source_evidence","inside_shared_block","inside_C063_extension","duplicated","structurally_ambiguous","missing_gene_classification"]
    w=csv.DictWriter(f,fieldnames=cols,delimiter="\t",lineterminator="\n");w.writeheader()
    for gene in genes:
        if gene in present:
            status,coords,evidence=present[gene]
            w.writerow({"gene":gene,"present_in_strict_shared_backbone":"YES","present_in_unlinked_auxiliary_contig":"YES in separate candidate contigs; not joined","completeness":status,
              "strand":"-" if "(-)" in coords else "+","coordinates_in_representative":coords,
              "annotation_source_evidence":evidence,"inside_shared_block":"YES","inside_C063_extension":"NOT_ESTABLISHED",
              "duplicated":"NOT_DETECTED","structurally_ambiguous":"YES" if gene=="ND6" else "NO/LOW",
              "missing_gene_classification":"PARTIAL" if gene=="ND6" else "NOT_MISSING"})
        else:
            w.writerow({"gene":gene,"present_in_strict_shared_backbone":"NO","present_in_unlinked_auxiliary_contig":"YES by homology/model calls in auxiliary contigs of C063/C065/C066/C071 FASTAs; unlinked and candidate-dependent","completeness":"NOT_DETECTED_IN_BACKBONE",
              "strand":"NA","coordinates_in_representative":"NA","annotation_source_evidence":"No BLASTX hit (PCG), no BLASTN rRNA hit, or no tRNAscan call in representative C071/main-block sequence; gene identities are present in alternative candidate annotations, so this is not biological absence.",
              "inside_shared_block":"NO","inside_C063_extension":"NOT_ESTABLISHED","duplicated":"NOT_ESTABLISHED",
              "structurally_ambiguous":"YES","missing_gene_classification":"ANNOTATION_UNRESOLVED"})

# Candidate-specific extension/representation evidence. Coordinates are not
# invented where the old alignment is only block-level.
extrows=[
 {"candidate_or_representation":"C063 main (seq SHA 8c81e954…)","candidate_bp":22014,"core_bp":15107,"extension_bp":6907,"extension_coordinates":"NOT_ESTABLISHED nucleotide-by-nucleotide; prior report describes long-group flanks","extension_read_support":"Existing localized report: mean 43.182x, median 44x, breadth10=1.000, zero=0 for region assigned as extension; whole-contig mean 81.6312x, breadth10=0.998338, zero=12","extension_gene_content":"No additional canonical gene can be assigned confidently to the extension from available sequence-first hits; main contig diagnostic finds CYTB plus partial ND6 only","repeat_content":"AMBIGUOUS_REPEAT_CONTEXT per existing report","homology_to_backbone":"Existing comparison reports 15,107-bp shared block; exact boundaries/orientation retained as prior result, not recomputed by coordinate clipping","auxiliary_contig_gene_content":"Separate 14,688-bp C063 auxiliary contig: homology to 11 PCGs (COX1,COX2,COX3,ATP6,ND1,ND2,ND3,ND4,ND4L,ND5,ND6), rrnS+rrnL, and 19 tRNA types by diagnostic scan; not a continuous join and still lacks some canonical calls.","existing_BAM_intercontig_linkage":"C063 BAM: 32 inter-contig QNAMEs; 22 with MAPQ>=30 on both mates between main Contig02+282 and auxiliary Contig01+5830152, concentrated at main positions 6-73 and auxiliary 14152-14549. Edge-adjacency signal only; gap/sequence continuity and insert-compatible structural join not established.","interpretation":"REPETITIVE_STRUCTURE_DEPENDENT / ANNOTATION_UNRESOLVED","required_for_37_genes":"YES for a full complement from this assembly, but auxiliary order/orientation/junction unresolved"},
 {"candidate_or_representation":"C009 single contig (seq SHA 35be1dab…)","candidate_bp":22011,"core_bp":15376,"extension_bp":6635,"extension_coordinates":"gene-bearing GFF span 807-16182; unannotated terminal flanks 1-806 and 16183-22011 (combined 6,635 bp)","extension_read_support":"whole-candidate existing mean 135.9737x, breadth10=0.999137; no segment-specific value transferred","extension_gene_content":"no canonical features in the two outer flanks under raw GFF; GFF has 13 PCG+2 rRNA+22 tRNA inside the internal span","repeat_content":"terminal extension/topology remains unresolved; no locus-specific repeat claim made here","homology_to_backbone":"only partial candidate-to-candidate alignment; not the strict C065/C071 shared block","interpretation":"COMPLETE_GENE_BEARING_ALTERNATIVE; STRUCTURAL_RELATION_TO_SHARED_BLOCK_UNRESOLVED","required_for_37_genes":"NO within this candidate's existing annotation; this does not validate the disputed common backbone"},
 {"candidate_or_representation":"C064 main (seq SHA 2cbbaf70…)","candidate_bp":14811,"core_bp":14811,"extension_bp":0,"extension_coordinates":"NA","extension_read_support":"No valid existing BAM recorded for exact main-contig hash","extension_gene_content":"MitoFinder raw GFF 34 calls (11 PCG, 2 rRNA, 21 tRNA); sequence-first BLASTX independently finds full CYTB and a partial ND6 HSP; tRNAscan finds tRNA-Glu at 452-520 (-). CYTB/ND6/tRNA-Glu signals overlap or abut other annotated intervals / linear ends, so not safely integrated as complete features.","repeat_content":"local positional/feature conflict; topology of ND6 split across sequence ends unresolved","homology_to_backbone":"strong gene-bearing alternative but not identical to representative shared block","interpretation":"ANNOTATION_UNRESOLVED; ND6_PARTIAL; CYTB_FEATURE_CONFLICT","required_for_37_genes":"NO by raw identity count alone; YES/UNRESOLVED for a valid continuous feature architecture"}
]
with (REPORTS/"164_extension_gene_content.tsv").open("w") as f:
 cols=list(extrows[0]);w=csv.DictWriter(f,fieldnames=cols,delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(extrows)

prep=[{"sample":"164","species":"Chiasmocleis schubarti","selected_shared_backbone_representative":"C071 main contig Contig04+282","representative_bp":"15165","strict_shared_backbone_bp":"15107 (C065↔C071 existing alignment)","sequence_sha256":"2ea12a817532366240f4a390202cb1227c9e49b0b75439fa499e861616fddc88","read_support":"READ_SUPPORT_IDENTITY_UNRESOLVED for C071 hash; do not transfer C063 metrics","ambiguous_bases":"5 in C071 representative; count inside strict block not established","PCGs":"2 detected identities (CYTB complete homology; ND6 partial)","rRNAs":"0/2","tRNAs":"1/22 (tRNA-Glu provisional)","canonical_gene_identities":"3/37 incl partial ND6","genes_absent_classification":"34 ANNOTATION_UNRESOLVED in common block; ND6 PARTIAL","canonical_genes_dependent_on_unresolved_structure":"ATP6,ATP8,COX1,COX2,COX3,ND1,ND2,ND3,ND4,ND4L,ND5,ND6(full continuity),rrnS,rrnL,tRNA-Ala,tRNA-Arg,tRNA-Asn,tRNA-Asp,tRNA-Cys,tRNA-Gln,tRNA-Gly,tRNA-His,tRNA-Ile,tRNA-Leu,tRNA-Leu2,tRNA-Lys,tRNA-Met,tRNA-Phe,tRNA-Pro,tRNA-Ser,tRNA-Ser2,tRNA-Thr,tRNA-Trp,tRNA-Tyr,tRNA-Val","C063_extension_required_for_37_genes":"NO (none specifically localized there); gene-bearing auxiliary contigs are separate and linkage unresolved","auxiliary_contigs_add_required_canonical_genes":"YES; separate contigs hold additional PCG/rRNA/tRNA homologies, without proven order/orientation/linkage","existing_BAM_intercontig_linkage":"C063: 22 HQ QNAME pairs; C065: 4; C069: 4; candidate adjacency signal, not a sequence join","PCG_internal_stops":"not assessable as a 13-CDS set; no complete 13-PCG annotation on this backbone","canonical_genes_truncated_by_boundary":"ND6 partial at linear edge; other genes are not detected rather than proven boundary-truncated","Artemis_status":"ADDITIONAL_TARGETED_ANALYSIS_REQUIRED","Artemis_FASTA":"NOT_CREATED","Artemis_GenBank":"NOT_CREATED","reason":"No sequence-verified shared continuous backbone with 37 valid genes; alternative C009 carries a 37-feature GFF but is a distinct, nonconvergent architecture; C064 has feature conflicts and terminally split ND6."}]
with (REPORTS/"164_Artemis_core_preparation.tsv").open("w") as f:
 cols=list(prep[0]);w=csv.DictWriter(f,fieldnames=cols,delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(prep)

md='''# Sample 164 — sequência-base e possibilidade de preparação para Artemis\n\n## Conclusão\n\n`164_ARTEMIS_RESCUE_STATUS = ADDITIONAL_TARGETED_ANALYSIS_REQUIRED`. Nenhum arquivo Artemis foi criado. A identidade documental dos principais candidatos foi reconciliada por caminho, cabeçalho, comprimento e SHA256 normalizado, mas isso não resolve qual arquitetura é a melhor representação conservadora.\n\nO bloco estritamente compartilhado reportado anteriormente tem 15.107 bp (alinhamento C065–C071, 99,62%). O representante sequencial C071/Contig04+282 tem 15.165 bp e SHA256 `2ea12a817532366240f4a390202cb1227c9e49b0b75439fa499e861616fddc88`; o hash de C071 é do contig inteiro, não do trecho recortado de 15.107 bp. Diagnóstico independente nesse representante encontra CYTB (homologia proteica extensa), tRNA-Glu (tRNAscan-SE) e apenas parte de ND6; não encontra rrnS/rrnL nem os outros genes canônicos. Por isso, o bloco de 15,1 kb não pode receber por transferência a anotação de outro candidato.\n\n## Reconciliação das anotações antigas\n\n* O contig C009 (hash `35be1dab…`, 22.011 bp, um contig) corresponde diretamente ao input dos outputs G02. O raw GFF contém 13 PCGs, 2 rRNAs e 22 tRNAs; todas as 13 traduções verificadas em code 2 não têm internal stops. Suporte global associado ao BAM desse mesmo candidato: mean 135,9737×, breadth10 0,999137. Há 6.635 bp de flancos terminais sem feature no raw GFF. C009 é uma alternativa gene-bearing relevante, mas sua arquitetura não é equivalente ao bloco comum C065–C071 e não a promovemos automaticamente.\n* C063/hash `8c81e954…` é outra sequência (22.014 bp); o BAM e as métricas C063 pertencem a esse hash, não a C071. A anotação G01 não identificou contig mitocondrial. A análise diagnóstica em C063 não recuperou o complemento completo.\n* C071/hash `2ea12a81…` é a sequência de entrada G04; os logs MitoFinder G04 não identificaram contig mitocondrial. Isso não é prova de ausência biológica, mas concorda com o diagnóstico independente de conteúdo incompleto no backbone comum.\n* C064/hash `2cbbaf70…` tem raw GFF com 34 features (11 PCGs, 2 rRNAs, 21 tRNAs). Busca independente detecta CYTB, ND6 parcial e tRNA-Glu adicional, mas os sinais estão em conflito/contiguidade com features existentes e ND6 alcança as extremidades lineares. Sem BAM válido para esse hash, não há base para integrar esses sinais como uma arquitetura contínua validada.\n\n## Genes do bloco compartilhado\n\nDetecção atual: CYTB completo por homologia; tRNA-Glu provisório; ND6 parcial. rrnS, rrnL e os demais 34 identificadores gênicos estão ausentes do bloco compartilhado observado, mas presentes em anotações de alternativas. Classificação por identidade ausente no bloco: `ANNOTATION_UNRESOLVED`, não ausência biológica. ND6 é `PARTIAL`. A extensão C063 de 6.907 bp tem valores regionais de cobertura registrados em relatório anterior (mean 43,182×, median 44×, breadth10 1,0, zero 0); seus limites foram reportados como flancos de grupo, sem coordenadas nucleotídicas suficientes para transferir features. Nenhum gene canônico adicional foi atribuído com segurança a essa extensão.\n\n`CANONICAL_GENES_DEPENDENT_ON_UNRESOLVED_STRUCTURE` inclui a localização/conectividade dos 34 genes ausentes do bloco comum e a continuidade completa de ND6. Isso descreve dependência da escolha entre arquiteturas candidatas, não ausência biológica na amostra.\n\n## Próxima análise necessária\n\nFazer uma análise direcionada de linkage/diagnóstico read-backed — sem nova montagem — ancorada nos hashes de C009, C064, C065/C063 e C071: (1) localizar os reads originais que suportam as regiões de discordância; (2) testar com âncoras únicas, pares e spanning reads a conexão entre o bloco gene-bearing do C009/C064 e o bloco comum de 15,1 kb, especialmente as junções terminais de ND6 e os sinais sobrepostos de CYTB/tRNA-Glu; (3) separar mapeamento multimapping/repetitivo de suporte específico de arquitetura; (4) só então decidir se C009 pode ser apresentado como sequência contínua de trabalho para Artemis, ou se falta recuperar um contig/ligação não resolvido. Não usar métricas C063 para outro hash e não concatenar auxiliares.\n\nTopologia completa e circularização seguem não estabelecidas. Nenhum candidato foi alterado; nenhuma sequência foi criada por concatenação, recorte, rotação ou consenso nesta etapa.\n'''
(REPORTS/"164_Artemis_readiness.md").write_text(md)
print("reports_written",len(contigs))
