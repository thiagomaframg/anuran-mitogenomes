#!/usr/bin/env python3
"""Read-only BAM analysis for the predefined structural transitions of sample 211.

No assembly, FASTA, or existing BAM is modified.  Output reports are derived only.
"""
import csv, os, re, statistics, subprocess
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SAMTOOLS = "/opt/apps/GeneMark-ETP/tools/samtools"

def fasta(path):
    records, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            records[name] = ""
        else:
            records[name] += line.strip()
    return records

def cigar_blocks(pos, cigar):
    """One-based inclusive M/=/X reference blocks; indels split blocks."""
    p, start, blocks = pos, pos, []
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        n = int(n)
        if op in "M=X": p += n
        elif op in "DN":
            if p > start: blocks.append((start, p - 1))
            p += n; start = p
        elif op in "ISH": pass
    if p > start: blocks.append((start, p - 1))
    return blocks

def read_sam(bam, contig):
    cmd = [SAMTOOLS, "view", bam, contig]
    rows = []
    for line in subprocess.check_output(cmd, text=True).splitlines():
        f = line.split("\t")
        if len(f) < 11: continue
        flag, pos, mq = int(f[1]), int(f[3]), int(f[4])
        if flag & 4: continue
        rows.append(dict(q=f[0], flag=flag, pos=pos, mq=mq, cigar=f[5],
                         tlen=int(f[8]), blocks=cigar_blocks(pos, f[5])))
    return rows

def depth_metrics(bam, contig, intervals):
    ds = []
    for a, b in intervals:
        out = subprocess.check_output([SAMTOOLS, "depth", "-aa", "-Q", "20", "-q", "20",
                                       "-r", f"{contig}:{a}-{b}", bam], text=True)
        ds += [int(x.split("\t")[2]) for x in out.splitlines() if x]
    if not ds: return {k:"NA" for k in ("mean_depth","median_depth","min_depth","max_depth","breadth_1x","breadth_5x","breadth_10x","breadth_20x","zero_coverage_bp")}
    n = len(ds)
    return dict(mean_depth=f"{sum(ds)/n:.3f}", median_depth=f"{statistics.median(ds):.3f}",
                min_depth=min(ds), max_depth=max(ds), breadth_1x=f"{sum(x>=1 for x in ds)/n:.6f}",
                breadth_5x=f"{sum(x>=5 for x in ds)/n:.6f}", breadth_10x=f"{sum(x>=10 for x in ds)/n:.6f}",
                breadth_20x=f"{sum(x>=20 for x in ds)/n:.6f}", zero_coverage_bp=sum(x==0 for x in ds))

def boundary_metrics(bam, contig, boundary):
    rows = read_sam(bam, contig)
    eligible = [r for r in rows if not (r["flag"] & 0x900) and r["mq"] >= 20]
    # A single uninterrupted aligned block must contain 20 nt either side.
    span = [r for r in eligible if any(a <= boundary-19 and b >= boundary+20 for a,b in r["blocks"])]
    span30 = [r for r in eligible if any(a <= boundary-29 and b >= boundary+30 for a,b in r["blocks"])]
    q20 = {r["q"] for r in span}; q30 = {r["q"] for r in span30}
    byq = defaultdict(list)
    for r in eligible: byq[r["q"]].append(r)
    proper = discord = 0; tlens = []
    for q, rs in byq.items():
        paired = [r for r in rs if r["flag"] & 1]
        left = any(any(a <= boundary-1 <= b for a,b in r["blocks"]) for r in paired)
        right = any(any(a <= boundary+1 <= b for a,b in r["blocks"]) for r in paired)
        if not (left and right): continue
        if any(r["flag"] & 2 for r in paired):
            proper += 1
            tlens += [abs(r["tlen"]) for r in paired if r["tlen"]]
        else: discord += 1
    clips = 0; secondary = supplementary = 0
    for r in rows:
        if r["flag"] & 0x100: secondary += 1
        if r["flag"] & 0x800: supplementary += 1
        if re.match(r"^\d+S", r["cigar"]) or re.search(r"\d+S$", r["cigar"]):
            ends = [x for block in r["blocks"] for x in block]
            if ends and min(abs(ends[0]-boundary), abs(ends[-1]-boundary)) <= 20: clips += 1
    return dict(spanning_reads_20bp=len(q20), spanning_reads_30bp=len(q30),
                supporting_proper_pairs=proper, discordant_pairs=discord,
                softclipped_reads_near_boundary=clips, secondary_alignments=secondary,
                supplementary_alignments=supplementary,
                proper_pair_insert_median=(statistics.median(tlens) if tlens else "NA"))

def write_tsv(path, fields, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", extrasaction="ignore")
        w.writeheader(); w.writerows(rows)

def main():
    # Coordinates are derived from pre-existing minimap2/nucmer core alignments.
    tests = [
      dict(region_id="R001", candidate="C001", contig="Contig1", bam="pilot/Trachycephalus mesophaeus/read_validation/C001/C001.sorted.bam", intervals=[(1,307),(16261,17826)], boundaries=[("LEFT",307),("RIGHT",16260)], label="C001 1,873-bp split terminal extra"),
      dict(region_id="R002", candidate="C049", contig="C049_contig005", bam="pilot/Trachycephalus mesophaeus/read_validation/C049/C049.sorted.bam", intervals=[(1,304)], boundaries=[("LEFT",304)], label="C049/C052 304-bp terminal extra"),
      dict(region_id="R003", candidate="C048", contig="C048_contig006", bam="pilot/Trachycephalus mesophaeus/read_validation/C048/C048.sorted.bam", intervals=[(1,304),(16258,16405)], boundaries=[("LEFT",304),("RIGHT",16257)], label="C048/C050/C051 452-454-bp split terminal extra"),
    ]
    support, extensions = [], []
    for t in tests:
        d = depth_metrics(t["bam"], t["contig"], t["intervals"])
        bm = []
        for side, b in t["boundaries"]:
            m = boundary_metrics(t["bam"], t["contig"], b)
            m.update(region_id=t["region_id"], candidate_id=t["candidate"], contig=t["contig"], boundary=side, boundary_coordinate=b)
            support.append(m); bm.append(m)
        # Support is conservative: both available linear transitions need direct support;
        # R002's second transition is a circular END->START question and is intentionally not inferred.
        # Discordance and clipping are evidence about structure, not noise to discard.
        discordant_heavy = any(x["discordant_pairs"] > max(5, x["supporting_proper_pairs"] * 0.10) for x in bm)
        if t["region_id"] == "R002": status = "PARTIALLY_SUPPORTED_EXTENSION" if bm[0]["spanning_reads_20bp"] else "UNSUPPORTED_EXTENSION"
        elif all(x["spanning_reads_20bp"] >= 3 and x["supporting_proper_pairs"] >= 1 for x in bm) and not discordant_heavy: status = "SUPPORTED_EXTENSION"
        elif any(x["spanning_reads_20bp"] for x in bm): status = "PARTIALLY_SUPPORTED_EXTENSION"
        elif any(x["spanning_reads_20bp"] for x in bm): status = "PARTIALLY_SUPPORTED_EXTENSION"
        else: status = "UNSUPPORTED_EXTENSION"
        extensions.append(dict(region_id=t["region_id"], candidate_id=t["candidate"], extra_region=t["label"], **d,
                               extension_status=status, notes="Only linear structural transitions tested; no END→START junction inference."))
    fields = ["region_id","candidate_id","contig","boundary","boundary_coordinate","spanning_reads_20bp","spanning_reads_30bp","supporting_proper_pairs","discordant_pairs","softclipped_reads_near_boundary","secondary_alignments","supplementary_alignments","proper_pair_insert_median"]
    write_tsv(ROOT/"reports/211_discriminating_region_read_support.tsv", fields, support)
    efields = ["region_id","candidate_id","extra_region","mean_depth","median_depth","min_depth","max_depth","breadth_1x","breadth_5x","breadth_10x","breadth_20x","zero_coverage_bp","extension_status","notes"]
    write_tsv(ROOT/"reports/211_extension_validation.tsv", efields, extensions)

if __name__ == "__main__": main()
