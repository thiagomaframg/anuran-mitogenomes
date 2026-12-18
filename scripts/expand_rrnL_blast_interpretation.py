#!/usr/bin/env python3
"""Interpret the existing rrnL BLASTn output without rerunning BLAST."""
from pathlib import Path
import csv, re, hashlib
from collections import defaultdict
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "rrnL_core_nt_blast_20261007"
raw_fields = "qseqid sseqid saccver staxids sscinames pident length qlen qstart qend sstart send evalue bitscore qcovs qcovhsp stitle".split()

expected = {
    "79": ("Sphaenorhynchus palustris", "sample79_rrnL"),
    "164": ("Chiasmocleis schubarti", "sample164_rrnL"),
    "211": ("Trachycephalus mesophaeus", "sample211_rrnL"),
    "230": ("Nyctimantis brunoi", "sample230_rrnL"),
    "269": ("Chiasmocleis gnoma", "sample269_rrnL"),
    "283": ("Phyllodytes maculosus", "sample283_rrnL"),
    "284": ("Phyllodytes melanomystax", "sample284_rrnL"),
    "322": ("Thoropa miliaris", "sample322_rrnL"),
    "341": ("Dasypops schirchi", "sample341_rrnL"),
    "342": ("Stereocyclops incrassatus", "sample342_rrnL"),
    "348": ("Chiasmocleis veracruz", "sample348_rrnL"),
    "355": ("Stereocyclops histrio", "sample355_rrnL"),
}

def parse_species(title):
    m = re.match(r"^([A-Z][A-Za-z-]+) ([a-z][A-Za-z-]+)(?:\s|$)", title or "")
    return f"{m.group(1)} {m.group(2)}" if m else "UNRESOLVED"

def literal_species(row):
    s = (row.get("sscinames") or "").strip()
    return s if s and s.upper() not in ("N/A", "NA") else parse_species(row.get("stitle", ""))

def key(row):
    return (-float(row["bitscore"]), -float(row["qcovs"]), -float(row["pident"]), -int(row["length"]))

def write(path, rows, fields):
    with path.open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader(); w.writerows(rows)

rows = []
with (OUT / "rrnL_blast_raw.tsv").open() as h:
    for line in h:
        vals = line.rstrip("\n").split("\t")
        if len(vals) != len(raw_fields):
            continue
        d = dict(zip(raw_fields, vals))
        for k in ("pident", "bitscore", "qcovs", "qcovhsp"):
            d[k] = float(d[k])
        for k in ("length", "qlen", "qstart", "qend", "sstart", "send"):
            d[k] = int(d[k])
        rows.append(d)

byq = defaultdict(list)
for r in rows:
    byq[r["qseqid"]].append(r)

collapsed_by_q = {}
for q, qrows in byq.items():
    bysub = defaultdict(list)
    for r in qrows:
        bysub[r["saccver"] or r["sseqid"]].append(r)
    best = []
    for acc, hsps in bysub.items():
        b = sorted(hsps, key=key)[0].copy()
        b["subject_hsp_count"] = len(hsps)
        b["literal_species"] = literal_species(b)
        b["harmonized_species"] = b["literal_species"]
        b["harmonization_source"] = "NONE"
        if b["saccver"] == "AY843567.1" and b["literal_species"] == "Aparasphenodon brunoi":
            b["harmonized_species"] = "Nyctimantis brunoi"
            b["harmonization_source"] = "references/reference_manifest.tsv; references/ncbi_summaries.json"
        best.append(b)
    best.sort(key=key)
    for i, b in enumerate(best, 1):
        b["global_rank"] = i
    collapsed_by_q[q] = best

species_fields = raw_fields + ["global_rank", "literal_species", "harmonized_species", "harmonization_source", "partial_alignment", "expected_species"]
species_rows = []
for sample, (exp, qid) in expected.items():
    best = collapsed_by_q.get(qid, [])
    seen = set()
    rank = 0
    for b in best:
        sp = b["harmonized_species"]
        if sp == "UNRESOLVED" or sp in seen:
            continue
        seen.add(sp); rank += 1
        if rank <= 5:
            o = b.copy(); o["rank"] = rank
            o["partial_alignment"] = "YES" if float(b["qcovs"]) < 100 else "NO"
            o["expected_species"] = exp
            species_rows.append(o)
write(OUT / "rrnL_blast_top5_species_harmonized.tsv", species_rows, species_fields + ["rank"])

status_rows = []
for sample, (exp, qid) in expected.items():
    best = collapsed_by_q.get(qid, [])
    matches = [b for b in best if b["harmonized_species"] == exp]
    if not matches:
        status, note = "NOT_FOUND_IN_RETURNED_RESULTS", "Expected species not present among collapsed returned subjects. This does not establish absence from the database."
        o = {"sample": sample, "species": exp, "status": status, "global_rank": "", "literal_species": "", "accession": "", "bitscore": "", "pident": "", "length": "", "qlen": (best[0]["qlen"] if best else ""), "qcovs": "", "qstart": "", "qend": "", "evalue": "", "notes": note}
    else:
        b = matches[0]
        top5_species = [x["harmonized_species"] for x in species_rows if x["qseqid"] == qid]
        status = "PRESENT_IN_TOP5" if exp in top5_species else "PRESENT_OUTSIDE_TOP5"
        note = "Literal record name harmonized only where documented." if b["harmonization_source"] != "NONE" else ""
        o = {"sample": sample, "species": exp, "status": status, "global_rank": b["global_rank"], "literal_species": b["literal_species"], "accession": b["saccver"], "bitscore": b["bitscore"], "pident": b["pident"], "length": b["length"], "qlen": b["qlen"], "qcovs": b["qcovs"], "qstart": b["qstart"], "qend": b["qend"], "evalue": b["evalue"], "notes": note}
    status_rows.append(o)
write(OUT / "rrnL_expected_species_all_returned.tsv", status_rows, list(status_rows[0]))

comparison = []
for qid, group, n in [("sample269_rrnL", "Scaphiophryne", 10), ("sample269_rrnL", "Chiasmocleis", 20)]:
    i = 0
    for b in collapsed_by_q[qid]:
        if b["literal_species"].startswith(group + " "):
            i += 1
            if i <= n:
                o = b.copy(); o["group"] = group; comparison.append(o)
comp_fields = ["group", "global_rank", "literal_species", "saccver", "bitscore", "pident", "length", "qlen", "qstart", "qend", "qcovs", "sstart", "send", "evalue", "stitle"]
write(OUT / "sample269_rrnL_Scaphiophryne_vs_Chiasmocleis.tsv", comparison, comp_fields)

prov_path = OUT / "rrnL_query_provenance.tsv"
prov = list(csv.DictReader(prov_path.open(), delimiter="\t"))
p269 = next(x for x in prov if x["sample"] == "269")
gb = ROOT / p269["source_file"]
fa = OUT / "rrnL_queries.fasta"
gbrec = SeqIO.read(gb, "genbank")
farec = next(r for r in SeqIO.parse(fa, "fasta") if r.id == "sample269_rrnL")
gbseq = str(next(f for f in gbrec.features if f.type == "rRNA" and "rrnL" in " ".join(sum(f.qualifiers.values(), []))).extract(gbrec).seq)
check = [{"sample": "269", "source_genbank": p269["source_file"], "source_fasta": "reports/rrnL_core_nt_blast_20261007/rrnL_queries.fasta", "feature": "rRNA rrnL", "coordinates": p269["coordinates_1based"], "strand": p269["strand"], "length_bp": p269["length_bp"], "genbank_fasta_identical": "YES" if gbseq == str(farec.seq) else "NO", "query_sha256": p269["sequence_sha256"], "provenance_status": "DIRECT_FEATURE_EXTRACTION"}]
write(OUT / "sample269_rrnL_extraction_check.tsv", check, list(check[0]))

(OUT / "sample269_rrnL_interpretation.md").write_text("""# Sample 269 rrnL audit\n\nThe query is the single rRNA rrnL feature at 1129..2626 (1-based inclusive 1130..2626), positive strand, 1497 bp, extracted from `artemis_ready/all_species/269_Chiasmocleis_gnoma.gb`; the corresponding FASTA query is identical and has the recorded SHA256 in `sample269_rrnL_extraction_check.tsv`.\n\n`Scaphiophryne boribory` MG020782.1 is the strongest global subject in the returned collapsed ranking (pident 86.508%, aligned length 1512, qcovs 100%, bitscore 1769, q1..1497). The best full-query Chiasmocleis subject is MG020774.1 (pident 85.000%, aligned length 1500, qcovs 100%, bitscore 1660). Several Chiasmocleis records have higher identity but shorter partial alignments: KM509112.1, MT992096.1, JN604510.1, GQ891752.1 and KM509109.1 cover approximately q1..1354/1359 (88–91% query) and therefore do not outrank the full-length subject by global bit score.\n\nThe common query interval q1..1359 is present in the full Scaphiophryne HSP and in the partial Chiasmocleis HSPs. The stored BLAST outfmt contains whole-HSP identity, not a separately recomputed identity restricted to q1..1359; no new BLAST or alignment was run. Thus regional identity is not claimed beyond the reported HSP values.\n\nThis comparison separates global bit-score ranking from homologous-interval comparison.\n""")
print("Wrote expanded rrnL interpretation tables")
