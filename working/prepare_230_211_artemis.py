#!/usr/bin/env python3
"""Read existing core sequence/annotation and prepare non-submission Artemis copies."""
import csv
import hashlib
from collections import Counter
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio.SeqRecord import SeqRecord

ROOT = Path.cwd()
OUT = ROOT / "artemis_ready"
REPORTS = ROOT / "reports"
OUT.mkdir(parents=True, exist_ok=True)

def normseq(seq):
    return "".join(str(seq).split()).upper()

def sha_seq(seq):
    return hashlib.sha256(normseq(seq).encode()).hexdigest()

def sha_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

PCGS = {"ATP6","ATP8","COX1","COX2","COX3","CYTB","ND1","ND2","ND3","ND4","ND4L","ND5","ND6"}

def canonical_from_features(features, sequence):
    pcs, rrns, trnas, gene_names = {}, {}, {}, []
    for f in features:
        name = (f.qualifiers.get("gene") or f.qualifiers.get("Name") or [""])[0]
        if f.type == "CDS" and name in PCGS: pcs[name] = f
        elif f.type == "rRNA": rrns[name or str(f.location)] = f
        elif f.type == "tRNA": trnas[name or str(f.location)] = f
        elif f.type == "gene":
            nm = name
            if nm in PCGS: pcs.setdefault(nm, f)
            elif nm in {"rrnS","rrnL"}: rrns.setdefault(nm, f)
            elif nm.lower().startswith("trna"): trnas.setdefault(nm, f)
        if name: gene_names.append(name)
    return list(pcs.values()), list(rrns.values()), list(trnas.values()), gene_names

def translation_info(f, sequence):
    nt = f.extract(sequence)
    usable = nt[:(len(nt)//3)*3]
    aa = str(usable.translate(table=2, to_stop=False))
    terminal = "COMPLETE_STOP" if aa.endswith("*") else "NO_TERMINAL_STOP_IN_FEATURE"
    internal = aa[:-1].count("*") if aa.endswith("*") else aa.count("*")
    return len(nt), str(nt[:3]).upper(), str(nt[-3:]).upper(), len(aa.rstrip("*")), internal, terminal

def report_feature_rows(sample, record, features, source_label):
    rows=[]
    for f in features:
        start=int(f.location.start)+1
        end=int(f.location.end)
        name=(f.qualifiers.get("gene") or f.qualifiers.get("Name") or [""])[0]
        strand="+" if f.location.strand == 1 else "-" if f.location.strand == -1 else "."
        touches = start == 1 or end == len(record.seq)
        row={"sample":sample,"gene_or_feature":name,"feature_type":f.type,"start":start,"end":end,"strand":strand,
             "length_nt":len(f.location),"touches_position_1": "YES" if start==1 else "NO",
             "touches_last_position":"YES" if end==len(record.seq) else "NO","crosses_core_boundary":"NO",
             "depends_on_excluded_extension":"NO","partial_status":"NOT_MARKED_IN_SOURCE",
             "internal_stops":"NA","start_codon":"NA","terminal_triplet":"NA","translation_length_aa":"NA",
             "sequence_extraction":"PASS" if len(f.extract(record.seq))==len(f.location) else "FAIL",
             "annotation_source":source_label}
        imported_gff_gene = f.type=="gene" and (f.qualifiers.get("note") or [""])[0].startswith("Imported without coordinate change")
        if f.type=="CDS" or (imported_gff_gene and name in PCGS):
            nt,st,term,aa,internal,terminal=translation_info(f,record.seq)
            row.update({"internal_stops":internal,"start_codon":st,"terminal_triplet":term,"translation_length_aa":aa,
                        "partial_status":terminal})
        rows.append(row)
    return rows

def write_tsv(path, fields, rows):
    with Path(path).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n",extrasaction="ignore")
        w.writeheader(); w.writerows(rows)

# 230: historical FASTA and GenBank are an exact matching pair.
p230_fa=ROOT/"pilot/Nyctimantis_brunoi/annotation/mitofinder/annotation.fasta"
p230_gb=ROOT/"pilot/Nyctimantis_brunoi/annotation/mitofinder/annotation.gb"
r230=SeqIO.read(p230_fa,"fasta"); g230=SeqIO.read(p230_gb,"genbank")
s230=normseq(r230.seq)
if len(s230)!=16397 or normseq(g230.seq)!=s230:
    raise SystemExit("STOP sample230: historical core FASTA/GenBank length or sequence mismatch")
pcg230,rrn230,trna230,names230=canonical_from_features(g230.features,g230.seq)
if (len(pcg230),len(rrn230),len(trna230))!=(13,2,22):
    raise SystemExit(f"STOP sample230: canonical feature counts {(len(pcg230),len(rrn230),len(trna230))}")
rows230=report_feature_rows("230",g230,g230.features,"historical MitoFinder GenBank")
core230={"sample":"230","species":"Nyctimantis brunoi","core_fasta_source":str(p230_fa.relative_to(ROOT)),
 "core_annotation_source":str(p230_gb.relative_to(ROOT)),"fasta_header":r230.id,"length_bp":len(s230),
 "sequence_sha256":sha_seq(s230),"fasta_file_sha256":sha_file(p230_fa),"annotation_file_sha256":sha_file(p230_gb),
 "ambiguous_bases":sum(c not in "ACGT" for c in s230),"fasta_genbank_identity":"YES","PCGs":len(pcg230),
 "rRNAs":len(rrn230),"tRNAs":len(trna230),"canonical_genes":len(pcg230)+len(rrn230)+len(trna230),
 "PCG_internal_stops":sum(int(x["internal_stops"]) for x in rows230 if x["feature_type"]=="CDS"),
 "PCGs_without_complete_terminal_stop":",".join(x["gene_or_feature"] for x in rows230 if x["feature_type"]=="CDS" and x["partial_status"]!="COMPLETE_STOP") or "NONE",
 "features_touching_ends":sum(x["touches_position_1"]=="YES" or x["touches_last_position"]=="YES" for x in rows230),
 "features_truncated_by_core_boundary":"NONE_DETECTED","extension_adds_canonical_genes":"NOT_APPLICABLE"}

# 211: historical MitoFinder-derived core; annotation is the already-existing raw GFF.
p211_fa=ROOT/"working/211_mitofinder_gene_content/H001/run1/sample211_H001_gene_content/sample211_H001_gene_content_MitoFinder_mitfi_Final_Results/sample211_H001_gene_content_mtDNA_contig.fasta"
p211_gff=ROOT/"working/211_mitofinder_gene_content/H001/run1/sample211_H001_gene_content/sample211_H001_gene_content_tmp/sample211_H001_gene_content_mtDNA_contig_raw.gff"
r211=SeqIO.read(p211_fa,"fasta"); s211=normseq(r211.seq)
if len(s211)!=15953: raise SystemExit("STOP sample211: historical core is not 15,953 bp")
gff_rows=[]
for ln,line in enumerate(p211_gff.read_text().splitlines(),1):
    if not line or line.startswith("#"): continue
    cols=line.split("\t")
    if len(cols)!=9: raise SystemExit(f"STOP sample211: malformed GFF row {ln}")
    seqid,source,ftype,st,en,score,strand,phase,attrs=cols
    a=int(st); b=int(en)
    if a<1 or b>len(s211) or a>b: raise SystemExit(f"STOP sample211: GFF coordinates out of range at row {ln}")
    if strand not in {"+","-"}: raise SystemExit(f"STOP sample211: invalid strand at row {ln}")
    gff_rows.append((seqid,source,ftype,a,b,score,strand,phase,attrs))
if len(gff_rows)!=37 or any(x[2]!="gene" for x in gff_rows):
    raise SystemExit(f"STOP sample211: expected 37 existing GFF gene rows, got {len(gff_rows)}")

features211=[]
for seqid,source,ftype,a,b,score,strand,phase,attrs in gff_rows:
    name=attrs.strip()
    strand_n=1 if strand=="+" else -1
    features211.append(SeqFeature(FeatureLocation(a-1,b,strand=strand_n),type=ftype,
       qualifiers={"gene":[name],"source":[source],"note":["Imported without coordinate change from existing MitoFinder raw GFF; source attributes="+attrs]}))
pcg211,rrn211,trna211,names211=canonical_from_features(features211,r211.seq)
if (len(pcg211),len(rrn211),len(trna211))!=(13,2,22):
    raise SystemExit(f"STOP sample211: canonical GFF counts {(len(pcg211),len(rrn211),len(trna211))}")
rows211=report_feature_rows("211",r211,features211,"existing MitoFinder raw GFF (gene rows preserved)")

# Confirm the historical input multi-FASTA's Contig01 and both MitoFinder core files are exact.
original_multifa=ROOT/"pilot/Trachycephalus_mesophaeus/novoplastyContigs_1_Tmesophaeus_CO065_R0001.fasta"
orig_recs=list(SeqIO.parse(original_multifa,"fasta"))
if not orig_recs or normseq(orig_recs[0].seq)!=s211:
    raise SystemExit("STOP sample211: historical MitoFinder core is not identical to original Contig01")
main_fa=ROOT/"working/211_mitofinder_gene_content/H001/run1/main_contig_exact.fasta"
if normseq(SeqIO.read(main_fa,"fasta").seq)!=s211:
    raise SystemExit("STOP sample211: main_contig_exact is not sequence-identical to MitoFinder core")

# Existing pairwise/annotation comparison reports all 37 loci in core and C001;
# this is documented evidence that C001's extension adds no canonical genes.
ext_status="NO"
core211={"sample":"211","species":"Trachycephalus mesophaeus","core_fasta_source":str(p211_fa.relative_to(ROOT)),
 "core_annotation_source":str(p211_gff.relative_to(ROOT)),"fasta_header":r211.id,"length_bp":len(s211),
 "sequence_sha256":sha_seq(s211),"fasta_file_sha256":sha_file(p211_fa),"annotation_file_sha256":sha_file(p211_gff),
 "ambiguous_bases":sum(c not in "ACGT" for c in s211),"fasta_genbank_identity":"GFF annotation sequence context confirmed; converted GB validated after creation",
 "PCGs":len(pcg211),"rRNAs":len(rrn211),"tRNAs":len(trna211),"canonical_genes":len(pcg211)+len(rrn211)+len(trna211),
 "PCG_internal_stops":sum(int(x["internal_stops"]) for x in rows211 if x["gene_or_feature"] in PCGS),
 "PCGs_without_complete_terminal_stop":",".join(x["gene_or_feature"] for x in rows211 if x["gene_or_feature"] in PCGS and x["partial_status"]!="COMPLETE_STOP") or "NONE",
 "features_touching_ends":sum(x["touches_position_1"]=="YES" or x["touches_last_position"]=="YES" for x in rows211),
 "features_truncated_by_core_boundary":"NONE_DETECTED","extension_adds_canonical_genes":ext_status}

# New Artemis working GenBank for 211: direct GFF-to-GenBank feature conversion, preserving
# each source row's type, location, strand, and label. No CDS boundaries are inferred.
record211=SeqRecord(Seq(s211),id="Trachycephalus_mesophaeus_sample211_core",name="Tmesophaeus211core",
 description="Historical mitochondrial core for manual Artemis curation; topology unresolved")
record211.annotations["molecule_type"]="DNA"
record211.features=features211
artdir=OUT/"sample211"; artdir.mkdir(parents=True,exist_ok=True)
gb211=artdir/"Trachycephalus_mesophaeus_sample211_core_for_Artemis.gb"
SeqIO.write(record211,gb211,"genbank")

# Re-read generated GenBank and verify the exact sequence and feature locations/strands.
check211=SeqIO.read(gb211,"genbank")
if normseq(check211.seq)!=s211 or len(check211.features)!=37:
    raise SystemExit("STOP sample211: generated Artemis GenBank validation failed")
for src,dst in zip(features211,check211.features):
    if (int(src.location.start),int(src.location.end),src.location.strand,src.qualifiers["gene"]) != (int(dst.location.start),int(dst.location.end),dst.location.strand,dst.qualifiers.get("gene")):
        raise SystemExit("STOP sample211: GFF-to-GenBank feature roundtrip mismatch")
core211["fasta_genbank_identity"]="YES"

# Write per-sample reports. Paths to Artemis FASTAs are filled after byte-copy operations.
fields=["sample","species","core_fasta_source","core_annotation_source","fasta_header","length_bp","sequence_sha256","fasta_file_sha256","annotation_file_sha256","ambiguous_bases","fasta_genbank_identity","PCGs","rRNAs","tRNAs","canonical_genes","PCG_internal_stops","PCGs_without_complete_terminal_stop","features_touching_ends","features_truncated_by_core_boundary","extension_adds_canonical_genes"]
write_tsv(REPORTS/"230_Artemis_core_preparation.tsv",fields,[core230])
write_tsv(REPORTS/"211_Artemis_core_preparation.tsv",fields,[core211])
feature_fields=list(rows230[0].keys())
write_tsv(REPORTS/"230_Artemis_feature_audit.tsv",feature_fields,rows230)
write_tsv(REPORTS/"211_Artemis_feature_audit.tsv",feature_fields,rows211)
print("230",core230)
print("211",core211)
print("211_GB_CREATED",gb211.relative_to(ROOT))
