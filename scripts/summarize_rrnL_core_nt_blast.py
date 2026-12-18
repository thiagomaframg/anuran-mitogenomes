#!/usr/bin/env python3
"""Collapse rrnL BLAST HSPs into subject and distinct-species summaries."""
from pathlib import Path
import csv, re
from collections import defaultdict

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports" / "rrnL_core_nt_blast_20261007"
raw = OUT / "rrnL_blast_raw.tsv"
fields = "qseqid sseqid saccver staxids sscinames pident length qlen qstart qend sstart send evalue bitscore qcovs qcovhsp stitle".split()
rows=[]
with raw.open() as h:
    for line in h:
        vals=line.rstrip("\n").split("\t")
        if len(vals) != len(fields):
            continue
        d=dict(zip(fields,vals))
        for k in ("pident","length","qlen","qstart","qend","sstart","send","bitscore","qcovs","qcovhsp"):
            d[k]=float(d[k]) if k in ("pident","bitscore","qcovs","qcovhsp") else int(d[k])
        rows.append(d)

def sortkey(d):
    return (-d["bitscore"], -d["qcovs"], -d["pident"], -d["length"])

def title_species(title):
    # Only accept an unambiguous binomial at the beginning of the locally
    # stored title; otherwise retain taxid-only unresolved status.
    m=re.match(r"^([A-Z][A-Za-z-]+) ([a-z][A-Za-z-]+)(?:\s|$)", title or "")
    return f"{m.group(1)} {m.group(2)}" if m else "UNRESOLVED"

def resolved_species(d):
    s=(d.get("sscinames") or "").strip()
    if s and s.upper() not in ("N/A","NA","NOT_AVAILABLE"):
        return s, "sscinames"
    t=title_species(d.get("stitle",""))
    return t, "local_stitle_binomial" if t != "UNRESOLVED" else "taxid/title_unresolved"

byq=defaultdict(list)
for d in rows: byq[d["qseqid"]].append(d)

def write_tsv(path, data, outfields):
    with path.open("w",newline="") as h:
        w=csv.DictWriter(h,fieldnames=outfields,delimiter="\t",extrasaction="ignore"); w.writeheader(); w.writerows(data)

subject_rows=[]; species_rows=[]; ties=[]
for q, qrows in sorted(byq.items()):
    subjects=defaultdict(list)
    for d in qrows: subjects[d["saccver"] or d["sseqid"]].append(d)
    best=[]
    for acc, hsps in subjects.items():
        b=sorted(hsps,key=sortkey)[0].copy(); b["subject_hsp_count"]=len(hsps); b["collapsed_subject"]="YES"
        sp, src=resolved_species(b); b["resolved_species"]=sp; b["species_resolution_source"]=src
        best.append(b)
    best.sort(key=sortkey)
    for rank,b in enumerate(best[:5],1):
        b["rank"]=rank; subject_rows.append(b)
    # best accession per resolved species, excluding unresolved names.
    species_best={}
    for b in best:
        if b["resolved_species"] == "UNRESOLVED": continue
        species_best.setdefault(b["resolved_species"], b)
    sb=sorted(species_best.values(), key=sortkey)
    for rank,b in enumerate(sb[:5],1):
        b=b.copy(); b["rank"]=rank; species_rows.append(b)
    for i in range(len(best)-1):
        a,b=best[i],best[i+1]
        if (a["bitscore"],a["qcovs"],a["pident"]) == (b["bitscore"],b["qcovs"],b["pident"]):
            ties.append({"qseqid":q,"rank_a":i+1,"accession_a":a["saccver"],"species_a":a["resolved_species"],"accession_b":b["saccver"],"species_b":b["resolved_species"],"bitscore":a["bitscore"],"qcovs":a["qcovs"],"pident":a["pident"]})

outfields=fields+["rank","subject_hsp_count","collapsed_subject","resolved_species","species_resolution_source"]
write_tsv(OUT/"rrnL_blast_top5_records.tsv",subject_rows,outfields)
write_tsv(OUT/"rrnL_blast_top5_species.tsv",species_rows,outfields)
write_tsv(OUT/"rrnL_blast_ties.tsv",ties,["qseqid","rank_a","accession_a","species_a","accession_b","species_b","bitscore","qcovs","pident"])

with (OUT/"rrnL_blast_summary.md").open("w") as h:
    h.write("# rrnL/16S BLASTn summary\n\n")
    h.write("Database: local `/data/databases/core_nt_set26/core_nt` (metadata in `blastdb_info.txt`).\n\n")
    h.write("BLASTn used `-task blastn -evalue 1e-6 -num_threads 64 -max_target_seqs 500`.\n")
    h.write("Rows were ranked by descending best-HSP bit score, then qcovs, pident and HSP length. Multiple HSPs for one accession were collapsed to the single best HSP; `subject_hsp_count` records how many raw HSP rows were collapsed. Distinct-species results use local `sscinames` where available, otherwise an unambiguous binomial at the beginning of the local `stitle`; unresolved taxid/title records are retained only in the record table and excluded from species counts.\n\n")
    for q in sorted(byq):
        sp=[x for x in species_rows if x['qseqid']==q]
        h.write(f"- `{q}`: {len(sp)} resolved species in top-five table; {len(byq[q])} raw HSP rows.\n")
    h.write(f"\nRelevant ranking ties are recorded in `rrnL_blast_ties.tsv` ({len(ties)} adjacent ties).\n")
