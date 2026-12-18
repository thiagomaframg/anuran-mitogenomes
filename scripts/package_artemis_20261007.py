#!/usr/bin/env python3
"""Build a non-destructive Artemis curation delivery package.

Only copies of existing artifacts are written. No sequence or annotation source
file is modified, and no sequence is synthesized or concatenated.
"""
from pathlib import Path
import csv, hashlib, shutil, tarfile, tempfile
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "artemis_ready" / "mitogenomas_12amostras_curadoria_Artemis_20261007"
if OUT.exists():
    raise SystemExit(f"Refusing to overwrite existing delivery directory: {OUT}")

def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()

def seq_sha(seq: str) -> str:
    return hashlib.sha256(seq.upper().encode()).hexdigest()

def feature_signature(feat):
    return (feat.type, str(feat.location), repr(sorted((k, tuple(v)) for k, v in feat.qualifiers.items())))

def cds_checks(source_record, copied_record):
    src = [f for f in source_record.features if f.type == "CDS"]
    dst = [f for f in copied_record.features if f.type == "CDS"]
    if len(src) != len(dst):
        return "NO", "NO", "NO"
    nt_ok = qual_ok = translated_ok = True
    for sf, df in zip(src, dst):
        s_nt = str(sf.extract(source_record).seq).upper()
        d_nt = str(df.extract(copied_record).seq).upper()
        nt_ok &= s_nt == d_nt
        qual_ok &= sf.qualifiers.get("translation", []) == df.qualifiers.get("translation", [])
        try:
            table = int(sf.qualifiers.get("transl_table", [2])[0])
            start = int(sf.qualifiers.get("codon_start", [1])[0]) - 1
            s_tr = sf.extract(source_record).seq[start:].translate(table=table, cds=False, to_stop=False)
            d_tr = df.extract(copied_record).seq[start:].translate(table=table, cds=False, to_stop=False)
            translated_ok &= s_tr == d_tr
        except Exception:
            translated_ok = False
    return ("YES" if nt_ok else "NO", "YES" if qual_ok else "NO", "YES" if translated_ok else "NO")

def read_single_fasta(path: Path):
    recs = list(SeqIO.parse(path, "fasta"))
    if len(recs) != 1:
        raise ValueError(f"Expected one FASTA record in {path}, found {len(recs)}")
    return recs[0]

rows = [
    ("79", "Sphaenorhynchus palustris", "079_Sphaenorhynchus_palustris.fasta", "079_Sphaenorhynchus_palustris.gb", "current rotated to 12S", "complete"),
    ("164", "Chiasmocleis schubarti", "164_Chiasmocleis_schubarti.fasta", "164_Chiasmocleis_schubarti.gb", "current approved orientation", "partial / topology unresolved"),
    ("211", "Trachycephalus mesophaeus", "211_Trachycephalus_mesophaeus.fasta", "211_Trachycephalus_mesophaeus.gb", "current historical core", "partial / topology unresolved"),
    ("230", "Nyctimantis brunoi", "230_Nyctimantis_brunoi.fasta", "230_Nyctimantis_brunoi.gb", "current historical core", "partial / topology unresolved"),
    ("269", "Chiasmocleis gnoma", "269_Chiasmocleis_gnoma.fasta", "269_Chiasmocleis_gnoma.gb", "current approved orientation", "complete-length representation; topology unresolved"),
    ("284", "Phyllodytes melanomystax", "284_Phyllodytes_melanomystax.fasta", "284_Phyllodytes_melanomystax.gb", "current approved orientation", "partial / topology unresolved"),
    ("322", "Thoropa miliaris", "", "", "original-order recommendation", "partial / topology unresolved"),
    ("341", "Dasypops schirchi", "341_Dasypops_schirchi.fasta", "341_Dasypops_schirchi.gb", "current rotated to 12S", "complete"),
    ("342", "Stereocyclops incrassatus", "342_Stereocyclops_incrassatus.fasta", "342_Stereocyclops_incrassatus.gb", "current rotated to 12S", "complete"),
    ("348", "Chiasmocleis veracruz", "348_Chiasmocleis_veracruz.fasta", "348_Chiasmocleis_veracruz.gb", "current reverse-complemented C079; not rotated", "partial / topology unresolved"),
    ("355", "Stereocyclops histrio", "355_Stereocyclops_histrio.fasta", "355_Stereocyclops_histrio.gb", "current rotated to 12S", "complete"),
]

OUT.mkdir(parents=True)
(OUT / "sample283_fragments" / "annotations").mkdir(parents=True)
(OUT / "reports").mkdir(parents=True)
source_dir = ROOT / "artemis_ready" / "all_species"
manifest = []
validation = []
delivered = []

def copy_checked(src: Path, dst: Path):
    if not src.exists():
        raise FileNotFoundError(src)
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)
    return dst

for sample, species, fasta_name, gb_name, orientation, status in rows:
    if sample == "322":
        src_fa = ROOT / "artemis_ready/sample322_original_order/Thoropa_miliaris_sample322_original_order_for_Artemis.fasta"
        src_gb = ROOT / "artemis_ready/sample322_original_order/Thoropa_miliaris_sample322_original_order_for_Artemis.gb"
        out_fa = OUT / "322_Thoropa_miliaris_original_order.fasta"
        out_gb = OUT / "322_Thoropa_miliaris_original_order.gb"
    else:
        src_fa = source_dir / fasta_name
        src_gb = source_dir / gb_name
        out_fa = OUT / fasta_name
        out_gb = OUT / gb_name
    copy_checked(src_fa, out_fa); copy_checked(src_gb, out_gb)
    delivered += [out_fa, out_gb]
    fa = read_single_fasta(out_fa)
    gb = SeqIO.read(out_gb, "genbank")
    fa_seq, gb_seq = str(fa.seq).upper(), str(gb.seq).upper()
    coord_ok = True
    feature_count = len(gb.features)
    for feat in gb.features:
        if feat.type == "source":
            continue
        for part in feat.location.parts:
            if int(part.start) < 0 or int(part.end) > len(gb_seq):
                coord_ok = False
    sig_fa = seq_sha(fa_seq); sig_gb = seq_sha(gb_seq)
    copied_feature_translation_preserved = src_gb.read_bytes() == out_gb.read_bytes()
    src_gb_rec = SeqIO.read(src_gb, "genbank")
    feature_inventory_identical = [feature_signature(f) for f in src_gb_rec.features] == [feature_signature(f) for f in gb.features]
    cds_nt, cds_qual, cds_translated = cds_checks(src_gb_rec, gb)
    validation.append({"sample":sample,"species":species,"fasta":out_fa.name,"genbank":out_gb.name,
                       "fasta_bp":len(fa_seq),"genbank_bp":len(gb_seq),
                       "sequence_identical":"YES" if fa_seq == gb_seq else "NO",
                       "fasta_sha256_normalized":sig_fa,"genbank_sha256_normalized":sig_gb,
                       "coordinates_valid":"YES" if coord_ok else "NO",
                       "feature_count":feature_count,
                       "feature_inventory_identical":"YES" if feature_inventory_identical else "NO",
                       "source_genbank_byte_identical":"YES" if copied_feature_translation_preserved else "NO",
                       "cds_nt_extraction_preserved":cds_nt,
                       "cds_translation_qualifiers_preserved":cds_qual,
                       "cds_translations_recomputed_identical":cds_translated})
    manifest.append({"sample":sample,"species":species,"contig":gb.id,"length_bp":len(fa_seq),
                     "orientation_or_origin":orientation,"source_fasta":str(src_fa.relative_to(ROOT)),
                     "source_genbank":str(src_gb.relative_to(ROOT)),"fasta":out_fa.name,"genbank":out_gb.name,
                     "sequence_sha256":sig_fa,"genbank_available":"YES","status":status})

# 283: extract only the six documented SPAdes rescue contigs plus C013.
inv_path = ROOT / "reports/283_mitochondrial_contig_inventory.tsv"
inventory = list(csv.DictReader(inv_path.open(), delimiter="\t"))
wanted = ["C013", "NODE_1", "NODE_2", "NODE_3", "NODE_7", "NODE_11", "NODE_14"]
spades_path = ROOT / "working/283_missing_gene_rescue/spades/contigs.fasta"
spades = {r.id: r for r in SeqIO.parse(spades_path, "fasta")}
for r in inventory:
    cid = r["CONTIG_ID"]
    if cid not in wanted:
        continue
    if cid == "C013":
        src = ROOT / r["PATH"]
        rec = read_single_fasta(src)
    else:
        src = spades_path
        if r["HEADER"] not in spades:
            raise KeyError(f"Missing {r['HEADER']} in {spades_path}")
        rec = spades[r["HEADER"]]
    out = OUT / "sample283_fragments" / f"283_Phyllodytes_maculosus_{cid}.fasta"
    out.write_text(f">{rec.id} sample283 {cid}; separate mitochondrial contig; no concatenation\n{str(rec.seq)}\n")
    delivered.append(out)
    manifest.append({"sample":"283","species":"Phyllodytes maculosus","contig":cid,"length_bp":len(rec.seq),
                     "orientation_or_origin":"separate contig; no concatenation","source_fasta":str(src.relative_to(ROOT)),
                     "source_genbank":"NOT_AVAILABLE","fasta":str(out.relative_to(OUT)),"genbank":"NOT_AVAILABLE",
                     "sequence_sha256":seq_sha(str(rec.seq)),"genbank_available":"NO",
                     "status":"fragmented; identity/annotation as documented"})
    validation.append({"sample":"283","species":"Phyllodytes maculosus","fasta":str(out.relative_to(OUT)),"genbank":"NOT_AVAILABLE",
                       "fasta_bp":len(rec.seq),"genbank_bp":"NA","sequence_identical":"NA",
                       "fasta_sha256_normalized":seq_sha(str(rec.seq)),"genbank_sha256_normalized":"NA",
                       "coordinates_valid":"NA (no GenBank)","feature_count":"NA","source_genbank_byte_identical":"NA",
                       "feature_inventory_identical":"NA (no GenBank)","cds_nt_extraction_preserved":"NA (no GenBank)",
                       "cds_translation_qualifiers_preserved":"NA (no GenBank)","cds_translations_recomputed_identical":"NA (no GenBank)"})

# Available diagnostic annotations for the 283 fragments, copied without modification.
for src_rel, dst_name in [
    ("working/283_diagnostic/C013.trnascan.gff", "C013_tRNAscan-SE.gff"),
    ("working/283_diagnostic/C013.arwen.out", "C013_ARWEN.txt"),
    ("working/283_missing_gene_rescue/spades_arwen.txt", "SPAdes_contigs_ARWEN.txt"),
    ("working/283_missing_gene_rescue/spades_trnascan.txt", "SPAdes_contigs_tRNAscan-SE.txt"),
]:
    src = ROOT / src_rel
    if src.exists():
        copy_checked(src, OUT / "sample283_fragments" / "annotations" / dst_name)

# Copy the existing priority fiches as a report, not a new annotation.
copy_checked(ROOT / "reports/trna_priority_artemis_fiches.md", OUT / "reports/trna_priority_artemis_fiches.md")

with (OUT / "MANIFEST.tsv").open("w", newline="") as h:
    fields = ["sample","species","contig","length_bp","orientation_or_origin","source_fasta","source_genbank","fasta","genbank","sequence_sha256","genbank_available","status"]
    w=csv.DictWriter(h, fieldnames=fields, delimiter="\t"); w.writeheader(); w.writerows(manifest)
with (OUT / "VALIDATION.tsv").open("w", newline="") as h:
    fields=list(validation[0]); w=csv.DictWriter(h,fieldnames=fields,delimiter="\t"); w.writeheader(); w.writerows(validation)

readme = """# Artemis manual-curation delivery — 12 samples

This is a non-authoritative delivery copy. Source FASTA/GenBank files remain in
their original locations and were not modified. No contigs were concatenated,
no gaps were filled, and no new biological boundaries were inferred.

## Files to open

Samples 79, 341, 342 and 355 use the current exact validated rotations to 12S.
Sample 348 uses current C079 after reverse-complementation for comparative
orientation; it was not rotated and its topology remains unresolved. Sample 322
uses the separately preserved `original_order` copy recommended for manual
inspection; it is not a new assembly and remains topologically unresolved.
Samples 164, 211, 230, 269 and 284 use the current approved representations.

| sample | species | FASTA | GenBank / annotation |
|---:|---|---|---|
| 79 | Sphaenorhynchus palustris | `079_Sphaenorhynchus_palustris.fasta` | `079_Sphaenorhynchus_palustris.gb` |
| 164 | Chiasmocleis schubarti | `164_Chiasmocleis_schubarti.fasta` | `164_Chiasmocleis_schubarti.gb` |
| 211 | Trachycephalus mesophaeus | `211_Trachycephalus_mesophaeus.fasta` | `211_Trachycephalus_mesophaeus.gb` |
| 230 | Nyctimantis brunoi | `230_Nyctimantis_brunoi.fasta` | `230_Nyctimantis_brunoi.gb` |
| 269 | Chiasmocleis gnoma | `269_Chiasmocleis_gnoma.fasta` | `269_Chiasmocleis_gnoma.gb` |
| 284 | Phyllodytes melanomystax | `284_Phyllodytes_melanomystax.fasta` | `284_Phyllodytes_melanomystax.gb` |
| 322 | Thoropa miliaris | `322_Thoropa_miliaris_original_order.fasta` | `322_Thoropa_miliaris_original_order.gb` |
| 341 | Dasypops schirchi | `341_Dasypops_schirchi.fasta` | `341_Dasypops_schirchi.gb` |
| 342 | Stereocyclops incrassatus | `342_Stereocyclops_incrassatus.fasta` | `342_Stereocyclops_incrassatus.gb` |
| 348 | Chiasmocleis veracruz | `348_Chiasmocleis_veracruz.fasta` | `348_Chiasmocleis_veracruz.gb` |
| 355 | Stereocyclops histrio | `355_Stereocyclops_histrio.fasta` | `355_Stereocyclops_histrio.gb` |

For 283, open the seven FASTAs under `sample283_fragments/` individually;
there is no corresponding GenBank for C013 or NODE_1/NODE_2/NODE_3/NODE_7/
NODE_11/NODE_14. Their available diagnostic annotation text/GFF is in the
`sample283_fragments/annotations/` directory.

Sample 283 is intentionally fragmented: C013, NODE_1, NODE_2, NODE_3, NODE_7,
NODE_11 and NODE_14 are delivered as separate FASTAs. There is no authoritative
GenBank corresponding to any of these seven contigs in the project records.
Available diagnostic tRNAscan-SE/ARWEN text/GFF files are copied under
`sample283_fragments/annotations/`; they are not converted into synthetic
GenBank records. The contigs must not be concatenated.

## Preserved curation issues

- 79 tRNA-Pro remains 69 nt at `complement(18062..18130)`.
- 269 Ser-GCT remains provisionally 69 nt; limits are unresolved.
- 211 and 230 Ser-GCT remain provisionally 67 nt.
- 283 His identity remains uncertain and is not silently renamed.
- Source qualifiers use more than one convention for the two serine tRNAs
  (`tRNA-Ser`/`tRNA-Ser2`, `trnS1`/`trnS2`, and in some records explicit GCT or
  TGA anticodon text). These Ser-GCT/Ser-TGA naming differences are preserved;
  no qualifier was silently changed. Use the priority fiches and the source
  anticodon qualifiers together during Artemis review.
- Completeness and topology statuses are preserved. Rotation or reverse
  complementation is not additional evidence of circularization.

`VALIDATION.tsv` records FASTA/GenBank identity, lengths, coordinate checks and
the byte-identical preservation of GenBank features/translations for the 11
paired records. `MANIFEST.tsv` records provenance and normalized sequence
checksums. The source path for every sequence is retained there.
"""
(OUT / "README_Artemis.txt").write_text(readme)

# Checksums for every delivered file except the checksum file itself and archive.
sum_path = OUT / "SHA256SUMS.txt"
files = sorted(p for p in OUT.rglob("*") if p.is_file() and p != sum_path)
with sum_path.open("w") as h:
    for p in files:
        h.write(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(OUT).as_posix()}\n")

# Build a self-contained tarball containing the delivery directory.
archive = ROOT / "artemis_ready" / "mitogenomas_12amostras_curadoria_Artemis_20261007.tar.gz"
with tarfile.open(archive, "w:gz") as tf:
    tf.add(OUT, arcname=OUT.name)

# Test archive extraction and checksum manifest.
with tempfile.TemporaryDirectory(prefix="artemis_pkg_test_") as td:
    with tarfile.open(archive, "r:gz") as tf:
        tf.extractall(td)
    extracted = Path(td) / OUT.name
    if not (extracted / "README_Artemis.txt").exists():
        raise RuntimeError("Archive extraction missing README")
    for line in (extracted / "SHA256SUMS.txt").read_text().splitlines():
        if not line.strip(): continue
        digest, rel = line.split("  ", 1)
        got = hashlib.sha256((extracted / rel).read_bytes()).hexdigest()
        if got != digest:
            raise RuntimeError(f"Checksum failure after extraction: {rel}")

print(f"OUT={OUT}")
print(f"ARCHIVE={archive}")
print(f"FASTA={sum(1 for p in delivered if p.suffix == '.fasta')}")
print(f"GENBANK={sum(1 for p in delivered if p.suffix == '.gb')}")
print("SEQUENCES=18 (11 single-molecule + 7 separate sample283 contigs)")
print("ARCHIVE_TEST=PASS")
