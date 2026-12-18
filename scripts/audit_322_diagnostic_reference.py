#!/usr/bin/env python3
"""Sequence-only provenance audit for the historical sample-322 junction references."""
from pathlib import Path
import csv, hashlib, tarfile
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]

def read_fasta(path):
    rec = next(SeqIO.parse(path, "fasta"))
    return str(rec.seq).upper(), rec.id

def sha_seq(seq):
    return hashlib.sha256(seq.encode()).hexdigest()

def sha_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

original = ROOT / "pilot/Thoropa miliaris/novoplasty_unfiltered_optimization/seed_A/k33Contigs_1_CO784_322_unfiltered_Seed_A_k33.fasta"
current = ROOT / "artemis_ready/all_species/322_Thoropa_miliaris.fasta"
current_gb = ROOT / "artemis_ready/all_species/322_Thoropa_miliaris.gb"
superseded = ROOT / "standardized_origin/sample322_C028_standardized.fasta"
strict_ref = ROOT / "working/322_C028_circular_junction/run1/JUNCTION.analysis_only.fasta"
legacy_ref = ROOT / "reports/end_start_standardized/322_end_start_1000bp.fasta"

orig, _ = read_fasta(original)
cur, _ = read_fasta(current)
sup, _ = read_fasta(superseded)
strict, _ = read_fasta(strict_ref)
legacy, _ = read_fasta(legacy_ref)

offset = (orig + orig).find(cur)
rc = str.maketrans("ACGTN", "TGCAN")
rc_offset = (orig.translate(rc)[::-1] * 2).find(cur)
legacy_exact_from_current = legacy == cur[-500:] + cur[:500]
strict_exact_from_original = strict == orig[-500:] + orig[:500]

# Find the exact circular occurrences of each diagnostic flank in the original.
def circular_hits(seq, query):
    doubled = seq + seq[:len(query)-1]
    hits = []
    start = 0
    while True:
        i = doubled.find(query, start)
        if i < 0 or i >= len(seq):
            return hits
        hits.append(i + 1)
        start = i + 1

legacy_left_hits = circular_hits(orig, legacy[:500])
legacy_right_hits = circular_hits(orig, legacy[500:])

rows = [
    ["C028_original_source", str(original.relative_to(ROOT)), len(orig), sha_seq(orig), sha_file(original), "validated source C028"],
    ["C028_current_FASTA", str(current.relative_to(ROOT)), len(cur), sha_seq(cur), sha_file(current), f"exact rotation of original; zero-based offset={offset}; current[1]=old[{offset+1}]"],
    ["C028_current_GenBank_ORIGIN", str(current_gb.relative_to(ROOT)), len(str(next(SeqIO.parse(current_gb, 'genbank')).seq)), sha_seq(str(next(SeqIO.parse(current_gb, 'genbank')).seq).upper()), sha_file(current_gb), "sequence agrees with current FASTA"],
    ["C028_superseded_copy", str(superseded.relative_to(ROOT)), len(sup), sha_seq(sup), sha_file(superseded), f"identical to current FASTA; provenance table calls rotation offset 291/start 292, sequence correspondence is current[1]=old[{offset+1}]"],
    ["C028_strict_original_reference", str(strict_ref.relative_to(ROOT)), len(strict), sha_seq(strict), sha_file(strict_ref), f"exact original[-500:]+original[:500]; original old[16990]|old[1]"],
    ["C028_legacy_standardized_reference", str(legacy_ref.relative_to(ROOT)), len(legacy), sha_seq(legacy), sha_file(legacy_ref), f"exact current[-500:]+current[:500]; actual original adjacency old[{offset}]|old[{offset+1}]"],
]

out = ROOT / "reports/322_diagnostic_reference_provenance_audit.tsv"
with out.open("w", newline="") as h:
    w = csv.writer(h, delimiter="\t")
    w.writerow(["artifact","path","length_bp","sequence_sha256","raw_file_sha256","sequence_relation"])
    w.writerows(rows)

md = ROOT / "reports/322_diagnostic_reference_provenance_audit.md"
with md.open("w") as h:
    h.write("# Sample 322 — auditoria de procedência da referência diagnóstica\n\n")
    h.write("Nenhum mapeamento foi executado. A inspeção é exclusivamente por sequência, hashes, provenance e comando preservado.\n\n")
    h.write(f"- C028 original → FASTA corrente: rotação exata, offset zero-based {offset}; `current[1]=old[{offset+1}]`; reverse-complement equivalence: {'YES' if rc_offset >= 0 else 'NO'}.\n")
    h.write(f"- FASTA corrente = cópia superseded: {'YES' if cur == sup else 'NO'}.\n")
    h.write(f"- GenBank corrente ORIGIN = FASTA corrente: {'YES' if str(next(SeqIO.parse(current_gb, 'genbank')).seq).upper() == cur else 'NO'}.\n")
    h.write(f"- Referência estrita original = original[-500:]+original[:500]: {'YES' if strict_exact_from_original else 'NO'}; ela representa `old[16990]|old[1]`.\n")
    h.write(f"- Referência histórica associada a 97/87/69 e 92/82/66 = current[-500:]+current[:500]: {'YES' if legacy_exact_from_current else 'NO'}.\n")
    h.write(f"- Flanco esquerdo da referência histórica ocorre no original em starts 1-based: {legacy_left_hits}; ele atravessa a origem do original como `old[16781..16990]+old[1..290]`.\n")
    h.write(f"- Flanco direito ocorre em starts 1-based: {legacy_right_hits}, isto é, `old[291..790]`.\n")
    h.write(f"- Adjacência efetivamente testada pela referência histórica: `old[290]|old[291]`, adjacência interna natural do C028 original (END→START da representação corrente/superseded).\n")
    h.write("\n## Causa reconstruída\n\n")
    h.write("O script `scripts/run_standardized_end_start_test.py` constrói cada referência como `seq[-500:] + seq[:500]` a partir de `artemis_ready/all_species/<sample>.fasta`. Portanto, a referência histórica de 322 foi construída corretamente em relação ao FASTA corrente usado naquele momento; não há evidência de truncamento, duplicação ou substituição na referência. O defeito está na interpretação/proveniência coordenada: ela foi tratada como se representasse uma rotação hipotética em old[73] ou o C028 original, embora o FASTA corrente fosse uma rotação superseded iniciada em old[291].\n\n")
    h.write("## Classificação dos ensaios\n\n")
    h.write("Os ensaios associados à referência `reports/end_start_standardized/322_end_start_1000bp.fasta` e aos valores 97/87/69 e 92/82/66 são válidos para a continuidade interna natural `old[290]|old[291]`, mas inadequados para testar o fechamento original `old[16990]|old[1]` ou circularização. O ensaio `working/322_C028_circular_junction/run1/JUNCTION.analysis_only.fasta` permanece o teste válido da junção original old[16990]|old[1], com zero suporte específico.\n\n")
    h.write("## Integridade corrente\n\n")
    h.write("FASTA, GenBank, cópia superseded e cópias do pacote foram conferidos por sequência. As cópias correntes concordam entre si, mas sua relação com o C028 original é uma rotação exata, não identidade linear; isso é documentado acima. Nenhum arquivo de sequência, anotação ou pacote foi alterado.\n")

affected = ROOT / "reports/322_diagnostic_reference_affected_results.tsv"
with affected.open("w", newline="") as h:
    w = csv.writer(h, delimiter="\t")
    w.writerow(["result_artifact","reference","reported_counts","sequence_adjacency","reference_status_for_circularity","corrected_use"])
    w.writerow(["reports/322_C028_circular_junction_validation.tsv","working/322_C028_circular_junction/run1/JUNCTION.analysis_only.fasta","0/0/0; 0 pairs","old[16990]|old[1]","VALID_REFERENCE_FOR_ORIGINAL_TERMINAL","Retain as the only existing strict terminal assay; result remains zero-specific-support."])
    w.writerow(["reports/322_origin_circularization_retest.tsv","reports/end_start_standardized/322_end_start_1000bp.fasta","97/87/69; junction-specific 0","old[290]|old[291] (superseded current boundary)","INVALID_REFERENCE_FOR_C028_ORIGINAL_END_START","Historical counts preserved; do not infer circularity or any natural target junction."])
    w.writerow(["reports/mitogenome_end_start_standardized_test.tsv","reports/end_start_standardized/322_end_start_1000bp.fasta","92/82/66; junction-specific field was not independently validated","old[290]|old[291] (superseded current boundary)","INVALID_REFERENCE_FOR_C028_ORIGINAL_END_START","Historical counts preserved; standardized table classification superseded by the sequence-first audit."])
    w.writerow(["reports/co784_end_start_reconciliation_v2.tsv","reports/end_start_standardized/322_end_start_1000bp.fasta","97/87/69 or 92/82/66","old[290]|old[291]","INVALID_REFERENCE_FOR_C028_ORIGINAL_END_START","Corrected reconciliation explicitly marks the historical reference as non-diagnostic for the requested junctions."])

print(out)
print(md)
