#!/usr/bin/env python3
"""Extract one documented rrnL/16S locus per sample for the local BLAST audit."""
from pathlib import Path
import csv, hashlib
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "rrnL_core_nt_blast_20261007"
OUT.mkdir(parents=True, exist_ok=True)

sources = {
    "79": ("Sphaenorhynchus palustris", ROOT/"artemis_ready/all_species/079_Sphaenorhynchus_palustris.gb", "complete representation"),
    "164": ("Chiasmocleis schubarti", ROOT/"artemis_ready/all_species/164_Chiasmocleis_schubarti.gb", "partial / topology unresolved"),
    "211": ("Trachycephalus mesophaeus", ROOT/"artemis_ready/all_species/211_Trachycephalus_mesophaeus.gb", "historical core; partial / topology unresolved"),
    "230": ("Nyctimantis brunoi", ROOT/"artemis_ready/all_species/230_Nyctimantis_brunoi.gb", "historical core; partial / topology unresolved"),
    "269": ("Chiasmocleis gnoma", ROOT/"artemis_ready/all_species/269_Chiasmocleis_gnoma.gb", "complete-length representation; topology unresolved"),
    "283": ("Phyllodytes maculosus", ROOT/"pilot/Phyllodytes maculosus/novoplasty_unfiltered_optimization/seed_B/k33Contigs_1_CO784_283_unfiltered_Seed_B_k33.fasta", "C013 locus; fragmented overall representation"),
    "284": ("Phyllodytes melanomystax", ROOT/"artemis_ready/all_species/284_Phyllodytes_melanomystax.gb", "partial / topology unresolved"),
    "322": ("Thoropa miliaris", ROOT/"artemis_ready/sample322_original_order/Thoropa_miliaris_sample322_original_order_for_Artemis.gb", "original-order curation copy; topology unresolved"),
    "341": ("Dasypops schirchi", ROOT/"artemis_ready/all_species/341_Dasypops_schirchi.gb", "complete representation"),
    "342": ("Stereocyclops incrassatus", ROOT/"artemis_ready/all_species/342_Stereocyclops_incrassatus.gb", "complete representation"),
    "348": ("Chiasmocleis veracruz", ROOT/"artemis_ready/all_species/348_Chiasmocleis_veracruz.gb", "C079 reverse-complemented; topology unresolved"),
    "355": ("Stereocyclops histrio", ROOT/"artemis_ready/all_species/355_Stereocyclops_histrio.gb", "complete representation"),
}

def is_rrnl(f):
    text = " ".join(x for vals in f.qualifiers.values() for x in vals).lower()
    return any(k in text for k in ("rrnl", "16s", "16s ribosomal", "large subunit"))

def feature_label(f):
    vals = []
    for key in ("gene", "product", "note"):
        vals.extend(f.qualifiers.get(key, []))
    return ";".join(vals)

prov = []
records = []
for sample, (species, path, condition) in sources.items():
    if sample == "283":
        rec = SeqIO.read(path, "fasta")
        start, end, strand = 1517, 3088, "+"  # report-backed C013 rrnL homology locus, 1-based inclusive
        seq = str(rec.seq)[start-1:end]
        feature_desc = "C013 diagnostic rrnL locus from reports/283_gene_read_support.tsv; no final GenBank"
        associated = "diagnostic rRNA homology; OR398489.1 reference-supported"
        source_file = str(path.relative_to(ROOT))
        header = rec.id
        complete = "PRESENT_COMPLETE_LOCUS;OVERALL_FRAGMENTED"
    else:
        rec = SeqIO.read(path, "genbank")
        candidates = [f for f in rec.features if is_rrnl(f) and f.type in ("rRNA", "gene")]
        if not candidates:
            raise RuntimeError(f"No rrnL/16S feature in {path}")
        # Collapse gene+rRNA wrappers at the same locus; choose rRNA as the
        # extraction record when available, while recording all associated rows.
        grouped = {}
        for f in candidates:
            key = (str(f.location), int(f.location.strand or 0))
            grouped.setdefault(key, []).append(f)
        if len(grouped) != 1:
            raise RuntimeError(f"Ambiguous rrnL loci in {path}: {list(grouped)}")
        group = next(iter(grouped.values()))
        chosen = sorted(group, key=lambda f: (0 if f.type == "rRNA" else 1, str(f.location)))[0]
        seq = str(chosen.extract(rec).seq)
        start = int(chosen.location.start) + 1
        end = int(chosen.location.end)
        strand = "+" if chosen.location.strand != -1 else "-"
        feature_desc = f"{chosen.type}:{str(chosen.location)}:{feature_label(chosen)}"
        associated = " | ".join(f"{f.type}:{str(f.location)}:{feature_label(f)}" for f in group)
        source_file = str(path.relative_to(ROOT))
        header = rec.id
        complete = "LOCUS_FEATURE_PRESENT;" + ("WRAPPER_ASSOCIATED" if len(group) > 1 else "SINGLE_FEATURE")
    qid = f"sample{sample}_rrnL"
    outrec = f">{qid} {species} | source={source_file} | coords={start}..{end}({strand}) | condition={condition}\n{seq}\n"
    records.append(outrec)
    prov.append({"sample":sample,"species":species,"query_id":qid,"source_file":source_file,"source_header":header,
                 "length_bp":len(seq),"coordinates_1based":f"{start}..{end}","strand":strand,
                 "condition":condition,"feature_selection":feature_desc,"associated_records":associated,
                 "completeness":complete,"sequence_sha256":hashlib.sha256(seq.upper().encode()).hexdigest()})

(OUT/"rrnL_queries.fasta").write_text("".join(records))
with (OUT/"rrnL_query_provenance.tsv").open("w", newline="") as h:
    fields=list(prov[0]); w=csv.DictWriter(h,fieldnames=fields,delimiter="\t"); w.writeheader(); w.writerows(prov)
(OUT/"extraction_notes.md").write_text("""# rrnL/16S query extraction\n\nOne locus was extracted per sample in biological 5'→3' orientation. Gene/rRNA wrapper records at identical coordinates were collapsed for sequence extraction and all associated records were retained in `rrnL_query_provenance.tsv`. Sample 322 uses the original-order curation copy. Sample 283 uses the C013 diagnostic rrnL homology interval 1517..3088 from the existing gene-support report; contigs were not concatenated. No source FASTA or annotation was modified.\n""")
print(OUT)
