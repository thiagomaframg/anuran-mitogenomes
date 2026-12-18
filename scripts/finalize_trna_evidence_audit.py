#!/usr/bin/env python3
"""Consolidate the tRNA evidence audit without changing final annotations."""
from pathlib import Path
import csv, re, hashlib
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
REPORTS = ROOT / "reports"
WORK = ROOT / "working" / "targeted_trnascan_20261006"

samples = {
    79: ("Sphaenorhynchus palustris", "artemis_ready/all_species/079_Sphaenorhynchus_palustris.gb"),
    164: ("Chiasmocleis schubarti", "artemis_ready/all_species/164_Chiasmocleis_schubarti.gb"),
    211: ("Trachycephalus mesophaeus", "artemis_ready/all_species/211_Trachycephalus_mesophaeus.gb"),
    230: ("Nyctimantis brunoi", "artemis_ready/all_species/230_Nyctimantis_brunoi.gb"),
    269: ("Chiasmocleis gnoma", "artemis_ready/all_species/269_Chiasmocleis_gnoma.gb"),
    283: ("Phyllodytes maculosus", None),
    284: ("Phyllodytes melanomystax", "artemis_ready/all_species/284_Phyllodytes_melanomystax.gb"),
    322: ("Thoropa miliaris", "artemis_ready/sample322_original_order/Thoropa_miliaris_sample322_original_order_for_Artemis.gb"),
    341: ("Dasypops schirchi", "artemis_ready/all_species/341_Dasypops_schirchi.gb"),
    342: ("Stereocyclops incrassatus", "artemis_ready/all_species/342_Stereocyclops_incrassatus.gb"),
    348: ("Chiasmocleis veracruz", "artemis_ready/all_species/348_Chiasmocleis_veracruz.gb"),
    355: ("Stereocyclops histrio", "artemis_ready/all_species/355_Stereocyclops_histrio.gb"),
}

def sha(path):
    h = hashlib.sha256()
    h.update(Path(path).read_bytes())
    return h.hexdigest()

def ident(q):
    q = (q or "").lower().replace("trna-", "").replace("trn", "")
    q = q.replace("leu-u ur", "leu1").replace("leu-uur", "leu1").replace("leu-cun", "leu2")
    q = q.replace("ser-ucn", "ser1").replace("ser-agn", "ser2")
    aliases = {"rrns":"12S", "rrnl":"16S", "leu1":"Leu1", "leu2":"Leu2", "ser1":"Ser1", "ser2":"Ser2"}
    return aliases.get(q, q[:1].upper()+q[1:])

def feature_identity(f):
    vals=[]
    for k in ("gene", "product", "label", "note"):
        vals += f.qualifiers.get(k, [])
    for v in vals:
        if re.search(r"trna|tRNA|Phe|Val|Leu|Ile|Gln|Met|Trp|Ala|Asn|Cys|Tyr|Ser|Asp|Lys|Gly|Arg|His|Glu|Thr|Pro", v, re.I):
            return ident(v)
    return "UNKNOWN"

def loc(f):
    s = int(f.location.start)+1; e = int(f.location.end)
    strand = "+" if f.location.strand != -1 else "-"
    return s,e,strand

# Current annotation inventory (one row per current tRNA feature; wrappers are marked).
inv = []
for sample,(species,gb) in samples.items():
    if not gb: continue
    rec = SeqIO.read(ROOT/gb, "genbank")
    for i,f in enumerate(rec.features,1):
        if f.type not in ("tRNA", "gene"): continue
        name = feature_identity(f)
        if name == "UNKNOWN" or name in ("Source",): continue
        vals = [str(x) for x in f.qualifiers.get("gene",[])+f.qualifiers.get("product",[])]
        if not any("trna" in x.lower() or re.search(r"Phe|Val|Leu|Ile|Gln|Met|Trp|Ala|Asn|Cys|Tyr|Ser|Asp|Lys|Gly|Arg|His|Glu|Thr|Pro",x,re.I) for x in vals):
            continue
        s,e,st=loc(f)
        inv.append([str(sample),species,name,"CURRENT_ANNOTATION",gb,s,e,st,e-s+1,"ANNOTATION_RECORD","typed_tRNA" if f.type=="tRNA" else "gene_wrapper"])

# Existing comparison is retained, but provenance is explicitly labelled.
comparison = REPORTS / "co784_trna_comparison.tsv"
rows=[]
if comparison.exists():
    with comparison.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            method=r.get("method",""); src=r.get("source","")
            if "ARWEN" in method.upper() or "tRNAscan" in method:
                cls="INDEPENDENT_PREDICTION"
            elif "selected" in method.lower() or src.endswith(".gb"):
                cls="ANNOTATION_OR_DERIVED_RECORD"
            else:
                cls="DERIVED_OR_TRANSFERRED"
            r["evidence_independence"]=cls
            rows.append(r)

out = REPORTS / "co784_trna_comparison_v2.tsv"
if rows:
    fields=list(rows[0].keys())
    with out.open("w",newline="") as fh:
        w=csv.DictWriter(fh,fieldnames=fields,delimiter="\t"); w.writeheader(); w.writerows(rows)

# Parse directed tRNAscan outputs; doubled 79 is reduced modulo its parental length.
target=[]
for p in sorted(WORK.glob("*.out")):
    sample=int(p.name.split("_")[0])
    n = {s:len(SeqIO.read(ROOT/gb,"genbank")) for s,(sp,gb) in samples.items() if gb}.get(sample)
    with p.open() as fh:
        for line in fh:
            if not line.strip() or line.startswith("Sequence") or line.startswith("Name") or line.startswith("---"): continue
            cols=line.rstrip("\n").split("\t")
            if len(cols)<8 or not cols[1].strip().isdigit(): continue
            begin,end=int(cols[2]),int(cols[3]); typ=cols[4].strip(); anti=cols[5].strip(); score=cols[8].strip() if len(cols)>8 else ""
            strand="+" if begin<=end else "-"; lo,hi=min(begin,end),max(begin,end)
            if n and n*1 < hi:
                # diagnostic doubled sequence: keep only calls wholly in first copy or modulo calls.
                lo=((lo-1)%n)+1; hi=((hi-1)%n)+1
                if lo>hi: lo,hi=hi,lo
            target.append([str(sample),samples[sample][0],typ,lo,hi,strand,hi-lo+1,anti,score,str(p),"tRNAscan-SE 2.0.12 -M vert -I","INDEPENDENT_PREDICTION"])

with (REPORTS/"trna_targeted_prediction_summary.tsv").open("w",newline="") as fh:
    w=csv.writer(fh,delimiter="\t"); w.writerow(["sample","species","identity","start","end","strand","length","anticodon","score","source","command_model","evidence_class"]); w.writerows(target)

# One explicit lineage inventory: current records, historical independent outputs,
# and directed outputs are separate rows and are never counted as replicates.
with (REPORTS/"trna_evidence_lineage_inventory.tsv").open("w",newline="") as fh:
    w=csv.writer(fh,delimiter="\t")
    w.writerow(["sample","species","identity","method_or_record","source","start","end","strand","length","evidence_class","relationship"])
    for r in inv:
        w.writerow([r[0],r[1],r[2],r[3],r[4],r[5],r[6],r[7],r[8],r[9],r[10]])
    for r in target:
        w.writerow([r[0],r[1],r[2],"tRNAscan-SE 2.0.12",r[9],r[3],r[4],r[5],r[6],r[11],"independent directed prediction"])
    for r in rows:
        w.writerow([r.get("sample"),r.get("species"),r.get("identity"),r.get("method"),r.get("source"),r.get("start"),r.get("end"),r.get("strand"),r.get("length"),r.get("evidence_independence"),"historical/derived comparison row"])

# De-duplicate 79 doubled records for a compact comparison.
uniq=[]; seen=set()
for r in target:
    key=tuple(r[:8])
    if key not in seen: seen.add(key); uniq.append(r)

def write_tsv(path, header, data):
    with path.open("w",newline="") as fh:
        w=csv.writer(fh,delimiter="\t"); w.writerow(header); w.writerows(data)

# 79 Asp reconciliation, with explicit coordinate normalization old C003 -> current 12S origin.
asp = [
 ["CURRENT_ANNOTATION", "artemis_ready/all_species/079_Sphaenorhynchus_palustris.gb", "6884..6952", "+", "69", "GAGGTATTAGTTAAATAATAACATCATTTTGTCAAGATGAAATTATGAATTAACATTCATATACCTCT", "one canonical Asp feature in current record", "ANNOTATION_RECORD"],
 ["TARGETED_tRNAscan-SE", "working/targeted_trnascan_20261006/79_Sphaenorhynchus_palustris.out", "6884..6952", "+", "69", "GAGGTATTAGTTAAATAATAACATCATTTTGTCAAGATGAAATTATGAATTAACATTCATATACCTCT", "score 71.7; anticodon GTC; exact overlap with current Asp", "INDEPENDENT_PREDICTION"],
 ["PRIOR_tRNAscan-SE", "historical prior result cited in audit", "old 6955..7023 -> current 6884..6952", "+", "69", "GAGGTATTAGTTAAATAATAACATCATTTTGTCAAGATGAAATTATGAATTAACATTCATATACCTCT", "old C003 coordinate converted with current position 1 = old 72", "INDEPENDENT_PREDICTION"],
 ["ARWEN_alt_1", "reports/79_arwen_trna_comparison.tsv", "old 7713..7781 -> current 7642..7710", "+", "69", "not independently extracted from the current record; alternative ARWEN sequence retained in source report", "alternative call; overlaps current Lys context; not a second confirmed Asp locus", "INDEPENDENT_PREDICTION"],
 ["ARWEN_alt_2", "reports/79_arwen_trna_comparison.tsv", "old 18129..18193 -> current 18058..18122", "-", "65", "not independently extracted from the current record; alternative ARWEN sequence retained in source report", "alternative boundary-associated call; not a second confirmed Asp locus", "INDEPENDENT_PREDICTION"],
]
write_tsv(REPORTS/"79_trna_Asp_reconciliation.tsv", ["record","source","normalized_location","strand","length","sequence_or_sequence_status","interpretation","evidence_class"], asp)

# 283 His audit: inspect exact sequence and ambiguity independently of the tRNAscan anticodon field.
c013=SeqIO.read(ROOT/"working/283_diagnostic/C013_exact_copy.fasta","fasta")
his=str(c013.seq)[9647:9715]
write_tsv(REPORTS/"283_trna_His_audit.tsv", ["sample","identity","location","sequence","sequence_ambiguous_bases","anticodon_field","score","method","source","classification","action"], [[283,"His","9648..9715",his,"NONE (A/C/G/T only)","NNN / undetermined",28.5,"tRNAscan-SE 2.0.12 -M vert -I","working/283_diagnostic/C013.trnascan.out","IDENTITY_UNCERTAIN","inspect C013 His-like locus in Artemis; do not promote NNN to His without comparative/structural support"]])

# Concise prioritisation table.
priority = [
 [79,"tRNA-Pro","complement(join(18133..18199,1..2)) in pre-rotation; continuous after 12S rotation","69 nt; tRNAscan-SE circular-context score 78.7; structural support retained","CONCORDANT","preserve 69 nt; inspect origin-adjacent stem in Artemis"],
 [79,"tRNA-Asp","6884..6952 (+); old 6955..7023 maps here","targeted tRNAscan exact overlap; ARWEN extra calls are alternatives, not proven loci","DIVERGENCE_TO_REVIEW","inspect ARWEN alternative loci and adjacent Lys/terminal context; no duplication claim"],
 [164,"all tRNAs","current C009 annotation; targeted tRNAscan output","22 tRNAs predicted; compare transferred annotation boundaries","DIVERGENCE_TO_REVIEW","inspect all boundaries in Artemis; topology unresolved"],
 [211,"all tRNAs","gene-wrapper annotation; targeted tRNAscan output","22 tRNAs predicted; wrappers are not independent typed features","DIVERGENCE_TO_REVIEW","inspect wrapper-to-sequence correspondence"],
 [230,"all tRNAs","core annotation; targeted tRNAscan output","22 tRNAs predicted; historical annotation plus independent diagnostic prediction","DIVERGENCE_TO_REVIEW","inspect boundaries/overlaps; do not infer topology"],
 [269,"Ser1","existing ARWEN/tRNAscan comparison","boundary disagreement in prior report","DIVERGENCE_TO_REVIEW","inspect Ser1/His/ND5 neighborhood"],
 [283,"His","9648..9715 in C013","no N bases, but anticodon NNN and score 28.5; no confident identity","IDENTITY_UNCERTAIN","inspect sequence/structure and homology; C013 is not Artemis-ready"],
 [284,"all tRNAs","C021 annotation and existing tRNAscan","repeat-associated representation; structural boundaries need review","DIVERGENCE_TO_REVIEW","inspect repeat transitions and tRNA termini"],
 [322,"tRNA-Pro","224..292 complement in original-order copy","targeted tRNAscan exact locus; original-order copy recommended","CONCORDANT","inspect Pro in original-order Artemis copy; topology remains unresolved"],
 [341,"all tRNAs","current annotation plus existing validation","no new directed run required; existing methods retained","CONCORDANT","manual inspection of any boundary discrepancy"],
 [342,"all tRNAs","current annotation plus existing validation","no new directed run required; existing methods retained","CONCORDANT","manual inspection of any boundary discrepancy"],
 [348,"all tRNAs","C079 current reverse-complemented representation","no new run; tRNA evidence is diagnostic and topology unresolved","DIVERGENCE_TO_REVIEW","inspect 12S orientation and all tRNA termini without inferring terminal joins"],
 [355,"all tRNAs","current annotation plus existing validation","no new directed run required; existing methods retained","CONCORDANT","manual inspection of any boundary discrepancy"],
]
write_tsv(REPORTS/"co784_trna_manual_priority_v2.tsv", ["sample","trna_scope","annotated_or_current_location","structural_comparative_evidence","classification","artemis_action"], priority)

md = REPORTS/"co784_trna_evidence_audit_v2.md"
md.write_text("""# tRNA evidence audit (sequence-first, no final annotation changes)

## Independent evidence and provenance

Current GenBank/GFF records are annotation records, not independent predictions.
MiTFi, ARWEN, and tRNAscan-SE outputs are counted as independent only when their own output files are identifiable.
GenBank, GFF, exported FASTA and derived comparison tables from one run are one evidence lineage, not multiple confirmations.

## Sample 79, tRNA-Asp

The current record contains one Asp locus (6884..6952, +). The historical tRNAscan-SE call 6955..7023 maps exactly to this locus after the documented 12S-origin coordinate shift (current = old - 71, modulo 18199). Directed tRNAscan-SE independently predicts the same 69-nt locus (score 71.7; GTC). ARWEN's calls at old 7713..7781 and 18129..18193 are alternative predictions in other sequence contexts; they are not two demonstrated genomic loci. The canonical inventory therefore remains one Asp identity, within the canonical 22 tRNAs.

## Sample 283, tRNA-His

The C013 sequence at 9648..9715 contains only A/C/G/T; NNN is not caused by ambiguous bases. It is the tRNAscan-SE anticodon field/placeholder (`Undetermined anticodon`) for a weak 68-nt call (score 28.5). The identity is therefore uncertain and remains provisional; no final annotation was changed.

## Directed tRNAscan-SE

Version 2.0.12, vertebrate mitochondrial mode (`-M vert -I`) was run only on priority representations lacking an equivalent adequate result (79, 164, 211, 230, 322). Sample 79 used a doubled diagnostic sequence solely to expose circular context; duplicate calls were collapsed modulo the parental length. Commands and input hashes are in `reports/targeted_trnascan_commands.tsv`; raw outputs and structure files are in `working/targeted_trnascan_20261006/`. Existing 283/284/348 outputs were reused.

## 322 and preservation rules

The original-order 322 representation remains the recommended manual-curation copy. Its tRNA-Pro is continuous at complement(224..292); no final annotation was modified. The 79 tRNA-Pro remains 69 nt with its previously supported circular-context structure.

## Files

- `reports/trna_evidence_lineage_inventory.tsv`
- `reports/co784_trna_comparison_v2.tsv`
- `reports/co784_trna_manual_priority_v2.tsv`
- `reports/trna_targeted_prediction_summary.tsv`
- `reports/79_trna_Asp_reconciliation.tsv`
- `reports/283_trna_His_audit.tsv`
- `reports/trna_inspection/` (sequence/context exports)
""")

print(f"wrote {out}, targeted={len(target)}, unique_targeted={len(uniq)}")
