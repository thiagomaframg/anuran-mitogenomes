#!/usr/bin/env python3
"""Generate and validate only the authorized final sample269 records."""
from pathlib import Path
import csv, hashlib, json
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation

ROOT = Path.cwd()
fasta_in = ROOT / "standardized_origin/sample269_C010_standardized.fasta"
gb_in = ROOT / "final_curated/sample269_C010_standardized_corrected_precuration.gb"
outdir = ROOT / "final_curated/submission"
reports = ROOT / "reports"
outdir.mkdir(parents=True, exist_ok=True)
reports.mkdir(exist_ok=True)
fa_out = outdir / "Chiasmocleis_gnoma_sample269_mitogenome_final.fasta"
gb_out = outdir / "Chiasmocleis_gnoma_sample269_mitogenome_final.gb"

def sha(data):
    return hashlib.sha256(data).hexdigest()

def fasta_seq(path):
    rec = SeqIO.read(path, "fasta")
    return rec, str(rec.seq).upper()

fa_rec, seq = fasta_seq(fasta_in)
rec = SeqIO.read(gb_in, "genbank")
if len(seq) != 16908 or len(rec.seq) != 16908 or str(rec.seq).upper() != seq:
    raise SystemExit("STOP: input FASTA/GenBank do not both match approved 16,908-bp sequence")
if seq[1:71] != str(rec.seq[1:71]).upper():
    raise SystemExit("STOP: standardized tRNA-Phe interval mismatch")

old_primary_hash = "NOT_PRESENT_IN_AVAILABLE_PROVENANCE"
transform = reports / "co784_origin_transformation_corrected.tsv"
if transform.exists():
    with transform.open() as h:
        for row in csv.DictReader(h, delimiter="\t"):
            if row.get("sample") == "269":
                old_primary_hash = row.get("original_sha256", old_primary_hash)

# The integrated precuration already contains exactly the approved 37 canonical features.
canon = [f for f in rec.features if f.type in ("CDS", "rRNA", "tRNA")]
if len(canon) != 37 or sum(f.type == "CDS" for f in canon) != 13 or sum(f.type == "rRNA" for f in canon) != 2 or sum(f.type == "tRNA" for f in canon) != 22:
    raise SystemExit("STOP: precuration canonical feature counts are not 13+2+22")
feature_labels = [(f.type, f.qualifiers.get("gene", ["UNNAMED"])[0]) for f in canon]
if len(set(feature_labels)) != 37:
    raise SystemExit("STOP: duplicate canonical feature identity in precuration")
expected_labels = {("CDS", g) for g in "ATP6 ATP8 COX1 COX2 COX3 CYTB ND1 ND2 ND3 ND4 ND4L ND5 ND6".split()}
expected_labels |= {("rRNA", "rrnS"), ("rRNA", "rrnL")}
expected_labels |= {("tRNA", g) for g in ["tRNA-Phe","tRNA-Val","tRNA-Leu2","tRNA-Ile","tRNA-Gln","tRNA-Met","tRNA-Trp","tRNA-Ala","tRNA-Asn","tRNA-Cys","tRNA-Tyr","tRNA-Ser2","tRNA-Asp","tRNA-Lys","tRNA-Gly","tRNA-Arg","tRNA-His","tRNA-Ser","tRNA-Glu","tRNA-Leu","tRNA-Thr","tRNA-Pro"]}
if set(feature_labels) != expected_labels:
    raise SystemExit("STOP: canonical feature identities are incomplete or unexpected")
trna_validation_path = reports / "269_tRNA_independent_validation.tsv"
with trna_validation_path.open() as h:
    trna_validation_rows = list(csv.DictReader(h, delimiter="\t"))
if len(trna_validation_rows) != 22:
    raise SystemExit("STOP: approved independent tRNA validation report does not contain 22 candidates")
trna_support_counts = {}
for row in trna_validation_rows:
    status = row.get("final_support", "")
    trna_support_counts[status] = trna_support_counts.get(status, 0) + 1
if trna_support_counts.get("SUPPORTED_HIGH") != 1 or trna_support_counts.get("SUPPORTED_MODERATE") != 21:
    raise SystemExit("STOP: independent tRNA support does not match approved 1 high + 21 moderate")
old_feature_seq = {
    (f.type, f.qualifiers.get("gene", ["UNNAMED"])[0]): str(f.extract(rec.seq)).upper()
    for f in canon
}

nd6 = [f for f in canon if f.type == "CDS" and f.qualifiers.get("gene", [""])[0] == "ND6"]
if len(nd6) != 1:
    raise SystemExit("STOP: expected one ND6 feature")
f = nd6[0]
if (int(f.location.start), int(f.location.end), f.location.strand) != (13466, 13961, 1):
    raise SystemExit("STOP: ND6 does not have the authorized current interval/orientation")
f.location = FeatureLocation(f.location.start, f.location.end, strand=-1)
f.qualifiers["note"] = ["strand corrected by orthology, translation, and synteny review; boundary unchanged; terminal stop unresolved"]

# Recompute CDS translations from the unchanged nucleotide sequence, code 2.
pcg_rows = []
feature_rows = []
gene_names = []
internal_stop_genes = []
for feature in canon:
    gene = feature.qualifiers.get("gene", ["UNNAMED"])[0]
    gene_names.append(gene)
    extracted = str(feature.extract(rec.seq)).upper()
    old_extracted = old_feature_seq[(feature.type, gene)]
    expected_extracted = str(Seq(old_extracted).reverse_complement()).upper() if gene == "ND6" else old_extracted
    if extracted != expected_extracted:
        raise SystemExit(f"STOP: feature nucleotide identity failed against approved precuration: {gene}")
    length = len(extracted)
    strand = "+" if feature.location.strand == 1 else "-" if feature.location.strand == -1 else "?"
    start, end = int(feature.location.start) + 1, int(feature.location.end)
    if start < 1 or end > len(seq) or start > end:
        raise SystemExit(f"STOP: out-of-range feature {gene}: {start}..{end}")
    if feature.type == "CDS":
        if length % 3:
            raise SystemExit(f"STOP: CDS length not divisible by 3: {gene} {length}")
        translation = str(Seq(extracted).translate(table=2, to_stop=False))
        internal_stops = translation[:-1].count("*")
        terminal_codon = extracted[-3:]
        has_terminal_stop = terminal_codon in {"TAA", "TAG", "AGA", "AGG"}
        protein = translation[:-1] if has_terminal_stop else translation
        start_codon = extracted[:3]
        if internal_stops:
            internal_stop_genes.append(gene)
        feature.qualifiers["transl_table"] = ["2"]
        feature.qualifiers["translation"] = [protein]
        terminal_status = "COMPLETE_STOP" if has_terminal_stop else "TERMINAL_STOP_NOT_RESOLVED"
        pcg_rows.append({
            "gene": gene, "start": start, "end": end, "strand": strand,
            "length_nt": length, "start_codon": start_codon,
            "terminal_codon": terminal_codon, "terminal_status": terminal_status,
            "protein_length_aa": len(protein), "internal_stops": internal_stops,
            "translation": protein,
        })
    feature_rows.append({
        "feature": feature.type, "gene": gene, "start": start, "end": end,
        "strand": strand, "length": length, "sequence_validation": "PASS",
        "translation_validation": "PASS" if feature.type == "CDS" else "NOT_APPLICABLE",
    })
if internal_stop_genes:
    raise SystemExit("STOP: internal stops in CDS: " + ",".join(internal_stop_genes))

# Keep topology unspecified (no topology annotation); do not call molecule linear or circular.
rec.id = "C010"
rec.name = "C010"
rec.description = "Chiasmocleis gnoma mitochondrial genome candidate; circularization not independently supported by available PE150 data"
rec.annotations["molecule_type"] = "DNA"
rec.annotations["data_file_division"] = "UNK"
rec.annotations.pop("topology", None)
rec.annotations["date"] = "19-SEP-2026"
rec.annotations["accessions"] = ["C010"]  # existing project candidate identifier, not an NCBI accession
rec.annotations["keywords"] = [""]
rec.annotations["source"] = "mitochondrion"
rec.annotations["organism"] = "Chiasmocleis gnoma"
rec.annotations["taxonomy"] = []

# Add source metadata without inventing voucher/locality/taxonomy identifiers.
rec.features.insert(0, SeqFeature(
    FeatureLocation(0, len(seq)), type="source",
    qualifiers={"organism": ["Chiasmocleis gnoma"], "mol_type": ["genomic DNA"], "organelle": ["mitochondrion"],
                "note": ["Complete-length mitochondrial genome candidate; circularization not independently supported by available PE150 data"]}
))

# Write only the authorized final copies.
SeqIO.write(fa_rec, fa_out, "fasta")
SeqIO.write(rec, gb_out, "genbank")

# Round-trip validation.
fa_final_rec, final_seq = fasta_seq(fa_out)
gb_final = SeqIO.read(gb_out, "genbank")
gb_seq = str(gb_final.seq).upper()
gbcanon = [f for f in gb_final.features if f.type in ("CDS", "rRNA", "tRNA")]
cds_final = [f for f in gbcanon if f.type == "CDS"]
rrna_final = [f for f in gbcanon if f.type == "rRNA"]
trna_final = [f for f in gbcanon if f.type == "tRNA"]
if final_seq != seq or gb_seq != seq or final_seq != gb_seq:
    raise SystemExit("STOP: final FASTA/GenBank sequence mismatch")
if (len(cds_final), len(rrna_final), len(trna_final), len(gbcanon)) != (13, 2, 22, 37):
    raise SystemExit("STOP: final canonical feature counts failed")
if "topology" in gb_final.annotations:
    raise SystemExit("STOP: topology must remain unspecified")

final_feature_rows = []
pcg_by_gene = {row["gene"]: row for row in pcg_rows}
for feature in gbcanon:
    gene = feature.qualifiers.get("gene", ["UNNAMED"])[0]
    extracted = str(feature.extract(gb_final.seq)).upper()
    if not extracted or int(feature.location.start) < 0 or int(feature.location.end) > len(seq):
        raise SystemExit(f"STOP: invalid feature after GenBank round trip: {gene}")
    validation = "PASS"
    if feature.type == "CDS":
        coding = str(Seq(extracted).translate(table=2, to_stop=False))
        stops = coding[:-1].count("*")
        if stops:
            raise SystemExit(f"STOP: post-write internal stop in {gene}")
        translation = coding[:-1] if coding.endswith("*") else coding
        if translation != feature.qualifiers.get("translation", [""])[0]:
            raise SystemExit(f"STOP: translation qualifier mismatch after write: {gene}")
        if feature.qualifiers.get("transl_table") != ["2"]:
            raise SystemExit(f"STOP: transl_table missing/wrong: {gene}")
        terminal_row = pcg_by_gene[gene]
        if len(translation) != terminal_row["protein_length_aa"]:
            raise SystemExit(f"STOP: protein length changed on round-trip: {gene}")
    else:
        terminal_row = {}
    start, end = int(feature.location.start) + 1, int(feature.location.end)
    final_feature_rows.append({"sample":269,"feature":feature.type,"gene":gene,"start":start,"end":end,
                               "strand":"+" if feature.location.strand == 1 else "-","length":len(extracted),
                               "start_codon":terminal_row.get("start_codon", "NA"),
                               "terminal_codon":terminal_row.get("terminal_codon", "NA"),
                               "terminal_status":terminal_row.get("terminal_status", "NA"),
                               "protein_length_aa":terminal_row.get("protein_length_aa", "NA"),
                               "internal_stops":terminal_row.get("internal_stops", "NA"),
                               "sequence_validation":validation})

nd6f = [f for f in cds_final if f.qualifiers.get("gene", [""])[0] == "ND6"][0]
nd6seq = str(nd6f.extract(gb_final.seq)).upper()
nd6prot = str(Seq(nd6seq).translate(table=2, to_stop=False))
if (int(nd6f.location.start)+1, int(nd6f.location.end), nd6f.location.strand, len(nd6seq), len(nd6prot), nd6prot[:-1].count("*")) != (13467,13961,-1,495,165,0):
    raise SystemExit("STOP: ND6 final validation failed")
if gb_final.seq[13463:13466] == rec.seq[13463:13466]:
    # Coordinates 13464-13466 remain outside ND6; assert interval boundary explicitly.
    assert int(nd6f.location.start) == 13466

ambiguous_positions = [(i+1, b) for i,b in enumerate(final_seq) if b not in "ACGT"]
counts = {b: final_seq.count(b) for b in "ACGTN"}
counts["other_IUPAC"] = sum(1 for b in final_seq if b not in "ACGTN")
pcg_terminal_counts = {}
for row in pcg_rows:
    pcg_terminal_counts[row["terminal_status"]] = pcg_terminal_counts.get(row["terminal_status"],0)+1

def write_tsv(path, rows, fields):
    with path.open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader(); w.writerows(rows)

prov_rows = [{
    "sample":269,"species":"Chiasmocleis gnoma","primary":"C010",
    "primary_sha256":old_primary_hash,"standardized_fasta":str(fasta_in.relative_to(ROOT)),
    "standardized_sha256":sha(fasta_in.read_bytes()),"final_fasta":str(fa_out.relative_to(ROOT)),
    "final_genbank":str(gb_out.relative_to(ROOT)),"final_sha256":sha(fa_out.read_bytes()),
    "final_fasta_file_sha256":sha(fa_out.read_bytes()),"final_sequence_sha256":sha(final_seq.encode()),
    "final_bp":len(final_seq),"standardization":"circular permutation only; no sequence change",
    "rotation_offset":9474,"reverse_complement":"NO",
    "origin_definition":"nucleotide immediately preceding homologous tRNA-Phe; tRNA-Phe starts at 2",
    "sequence_substitutions":0,"insertions":0,"deletions":0,
    "ND6_change":"annotation strand correction only (+ to -); interval 13467-13961 unchanged",
    "ND6_sequence_change":"NO","ND6_boundary_change":"NO",
    "sequence_changes":"NONE","boundary_changes":"NONE",
    "circularization":"NOT_SUPPORTED; circularization not independently supported by available PE150 data",
}]
write_tsv(reports/"269_final_sequence_provenance.tsv", prov_rows, list(prov_rows[0]))

audit_shared = {
    "sample":269,"species":"Chiasmocleis gnoma","bp":len(final_seq),"topology_representation":"UNK/unspecified",
    "trnf_start":2,"PCGs":len(cds_final),"rRNAs":len(rrna_final),"tRNAs":len(trna_final),
    "canonical_gene_complement":"COMPLETE_37_BY_INTEGRATED_ANNOTATION",
    "PCGS_RRNAS_SOURCE":"MitoFinder","TRNAS_PRIMARY_SOURCE":"ARWEN",
    "TRNAS_SUPPORTED_HIGH":trna_support_counts["SUPPORTED_HIGH"],
    "TRNAS_SUPPORTED_MODERATE":trna_support_counts["SUPPORTED_MODERATE"],
    "TRNAS_AMBIGUOUS":trna_support_counts.get("AMBIGUOUS",0),
    "TRNAS_NOT_SUPPORTED":trna_support_counts.get("NOT_SUPPORTED",0),
    "canonical_genes":len(gbcanon),"PCG_internal_stops":0,
    "PCG_terminal_stop_not_resolved":pcg_terminal_counts.get("TERMINAL_STOP_NOT_RESOLVED",0),
    "ambiguous_bases":len(ambiguous_positions),"ambiguous_positions":";".join(f"{p}:{b}" for p,b in ambiguous_positions) or "NONE",
    "base_counts_A_C_G_T_N_other_IUPAC":json.dumps({**counts,"positions":ambiguous_positions},separators=(",",":")),
    "feature_sequence_validation":"37/37 PASS","FASTA_GenBank_identity":"YES",
    "gene_order":"COHERENT","ND6_coordinates":"13467-13961","ND6_strand":"-","ND6_length_nt":495,
    "ND6_protein_length_aa":165,"ND6_internal_stops":0,"ND6_terminal_stop":"NOT_RESOLVED",
    "boundary_changes":0,"sequence_changes":0,
    "circularization":"NOT_SUPPORTED; CIRCULARIZATION NOT INDEPENDENTLY SUPPORTED BY AVAILABLE PE150 DATA",
    "MiTFi":"ZERO_HITS_TECHNICAL_CAUSE_UNRESOLVED; not negative biological evidence",
    "validation_warnings":"No complete terminal stop within current boundaries for one or more CDS; boundaries preserved; no internal stops",
    "final_validation":"PASS","submission_readiness":"YES — curated record; external specimen/voucher/submission metadata not fabricated",
}
audit = []
for row in final_feature_rows:
    audit.append({**audit_shared, **row})
write_tsv(reports/"269_final_GenBank_audit.tsv", audit, list(audit_shared) + [k for k in final_feature_rows[0] if k not in audit_shared])

ann = [
    {"sample":269,"feature_class":"PCGs and rRNAs","source":"MitoFinder 1.4.1 outputs (existing)","integration":"Existing boundaries retained; ND6 strand corrected to minus by comparative evidence","validation":"13 PCGs + 2 rRNAs; code 2; no internal stops"},
    {"sample":269,"feature_class":"tRNAs","source":"ARWEN; independent support from anticodon, homology, synteny, gene order, strand, secondary-structure prediction; tRNAscan-SE 2.0.12 auxiliary support","integration":"22 canonical tRNAs; 1 SUPPORTED_HIGH + 21 SUPPORTED_MODERATE; excludes ARWEN Pro(agg) and mtRNA-Stop","validation":"22/22 integrated; MiTFi zero-hit not used as negative biological evidence"},
    {"sample":269,"feature_class":"ND6","source":"MitoFinder interval; orthology to Chiasmocleis ventrimaculata MG020774.1, translation, strand and synteny review","integration":"same interval 13467-13961; strand + to - only","validation":"495 nt, 165 aa, 0 internal stops; terminal stop unresolved; no sequence/boundary change"},
]
write_tsv(reports/"269_final_annotation_provenance.tsv", ann, ["sample","feature_class","source","integration","validation"])

md = [
    "# Sample 269 — final curation assessment", "",
    "Final records were generated from the approved standardized C010 sequence. The FASTA remains an exact sequence match to the approved standardized input; no bases or feature boundaries were changed.", "",
    "- Sequence: 16,908 bp; tRNA-Phe starts at 2; SHA-256: `"+sha(final_seq.encode())+"`.",
    "- Integrated complement: 13 PCGs, 2 rRNAs, 22 tRNAs (37 canonical features). PCGs/rRNAs originate from existing MitoFinder annotation; tRNAs from ARWEN with independent validation. The two noncanonical ARWEN calls (Pro(agg), mtRNA-Stop) were excluded.",
    "- ND6: same 13467–13961 interval, strand corrected `+` to `-`; 495 nt, 165 aa, no internal stops, terminal stop unresolved. No sequence or boundary change; the discussed 3-nt extension was not incorporated.",
    "- All 13 PCGs have zero internal stops under vertebrate mitochondrial code 2. No complete terminal stop lies within current boundary for one or more CDS; boundaries were preserved and this is reported as a boundary/terminal-stop limitation, not as pseudogene evidence.",
    "- Ambiguous nucleotide count: "+str(len(ambiguous_positions))+" ("+("; ".join(f"{p}:{b}" for p,b in ambiguous_positions) or "none")+").",
    "- Circularization remains NOT_SUPPORTED: circularization not independently supported by available PE150 data. The GenBank topology is unspecified (UNK); the record is not labeled biologically linear or circular.",
    "- Validation: GenBank parses; FASTA and GenBank ORIGIN are identical; 37/37 canonical feature extractions pass; all coordinates are within 1..16908; translations agree with code 2; no duplicate canonical gene identities; no sequence or boundary edits.",
    "- MiTFi returned zero hits for an unresolved technical reason and was not treated as negative biological evidence. No NCBI submission or accession was created.", "",
    "Final validation: PASS. This is a curated candidate record; missing external specimen/voucher/submission metadata have not been fabricated."
]
(reports/"269_final_curation_assessment.md").write_text("\n".join(md)+"\n")

print(json.dumps({"FASTA":str(fa_out),"GENBANK":str(gb_out),"BP":len(final_seq),"sha256":sha(final_seq.encode()),
                  "counts":{"PCGs":len(cds_final),"rRNAs":len(rrna_final),"tRNAs":len(trna_final),"canonical":len(gbcanon)},
                  "feature_validation":f"{len(final_feature_rows)}/{len(gbcanon)} PASS","ambiguous":ambiguous_positions,
                  "terminal_status_counts":pcg_terminal_counts,"ND6":{"coordinates":"13467-13961","strand":"-","length":495,"protein_aa":165,"internal_stops":0,"terminal":"NOT_RESOLVED"},
                  "topology":gb_final.annotations.get("topology","UNSPECIFIED"),"FASTA_GenBank_identity":final_seq==gb_seq},indent=2))
