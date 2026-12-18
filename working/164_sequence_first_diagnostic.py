#!/usr/bin/env python3
"""Sequence-first diagnostics for sample 164; source FASTAs are read-only."""
from pathlib import Path
import csv, hashlib, subprocess, sys
from Bio import SeqIO

ROOT = Path.cwd()
OUT = ROOT / "working/164_sequence_first"
OUT.mkdir(parents=True, exist_ok=True)

def norm(seq):
    return "".join(str(seq).upper().split())

def sha(seq):
    return hashlib.sha256(norm(seq).encode()).hexdigest()

# Collect every reconciled unfiltered optimization FASTA for sample 164.
manifest = ROOT / "reports/co784_unfiltered_fasta_inventory.tsv"
with manifest.open() as fh:
    rows = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("sample") == "164"]

records = []
for r in rows:
    path = ROOT / r["file_path"]
    if not path.exists():
        continue
    seqs = list(SeqIO.parse(path, "fasta"))
    if not seqs:
        continue
    # Main-contig designation is assigned mechanically as longest FASTA record.
    seqs.sort(key=lambda x: len(x.seq), reverse=True)
    for i, rec in enumerate(seqs):
        s = norm(rec.seq)
        records.append({"candidate": r.get("inferred_job_name", path.stem),
                        "path": str(path), "header": rec.id, "length": len(s),
                        "sha256": sha(s), "ambiguous": sum(c not in "ACGT" for c in s),
                        "is_main": i == 0, "sequence": s})

# Add the two filtered assemblies, all contigs kept separate.
filtered_paths = [
    ROOT / "pilot/CO784/Chiasmocleis_schubarti/novoplasty/filtered_run1Contigs_1_CO784_164_filtered.fasta",
    ROOT / "pilot/CO784/Chiasmocleis_schubarti/getorganelle/filtered_run2/filtered_animal_mt.K105.scaffolds.graph1.1.path_sequence.fasta",
]
for path in filtered_paths:
    if path.exists():
        for i, rec in enumerate(SeqIO.parse(path, "fasta")):
            s = norm(rec.seq)
            records.append({"candidate": "FILTERED_" + path.stem, "path": str(path),
                            "header": rec.id, "length": len(s), "sha256": sha(s),
                            "ambiguous": sum(c not in "ACGT" for c in s),
                            "is_main": i == 0, "sequence": s})

# Keep candidate identity explicit in diagnostic FASTA ids.
main = [r for r in records if r["is_main"]]
with (OUT / "main_candidates.fasta").open("w") as fh:
    for i, r in enumerate(main):
        fh.write(f">Q{i:02d}|{r['candidate']}|{r['header']}|bp={r['length']}|sha256={r['sha256']}\n")
        s = r["sequence"]
        for j in range(0, len(s), 80): fh.write(s[j:j+80] + "\n")
with (OUT / "main_candidate_manifest.tsv").open("w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["query_id","reported_candidate","path","header","bp","sequence_sha256","ambiguous_bases"])
    for i,r in enumerate(main):
        w.writerow([f"Q{i:02d}",r["candidate"],r["path"],r["header"],r["length"],r["sha256"],r["ambiguous"]])

# Filtered/long candidate main contig comparisons via BLASTN all-v-all (rotation not assumed).
subprocess.run(["makeblastdb","-in",str(OUT/"main_candidates.fasta"),"-dbtype","nucl","-out",str(OUT/"main_db")],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
with (OUT/"main_pairwise_blast.tsv").open("w") as fh:
    subprocess.run(["blastn","-query",str(OUT/"main_candidates.fasta"),"-db",str(OUT/"main_db"),
                    "-task","blastn","-dust","no","-evalue","1e-20","-max_target_seqs","100",
                    "-outfmt","6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore"],
                   check=True,stdout=fh)

# Existing C009 MitoFinder features are exact-coordinate anchors for gene homology.
gff = ROOT / "working/164_mitofinder_gene_content/G02/run2/sample164_G02_C009_gene_content/sample164_G02_C009_gene_content_tmp/sample164_G02_C009_gene_content_mtDNA_contig_raw.gff"
source_fasta = ROOT / "pilot/Chiasmocleis schubarti/novoplasty_unfiltered_optimization/seed_A/k21Contigs_1_CO784_164_unfiltered_Seed_A_k21.fasta"
source = max(SeqIO.parse(source_fasta,"fasta"), key=lambda x:len(x.seq))
srcseq = norm(source.seq)
features=[]
for line in gff.read_text().splitlines():
    if not line or line.startswith("#"): continue
    f=line.split("\t"); start=int(f[3]); end=int(f[4]); strand=f[6]; gene=f[8]
    s=srcseq[start-1:end]
    if strand=="-":
        from Bio.Seq import Seq
        s=str(Seq(s).reverse_complement())
    features.append((gene,s,start,end,strand))
with (OUT/"C009_MitoFinder_gene_queries.fasta").open("w") as fh:
    for gene,s,*_ in features: fh.write(f">{gene}\n{s}\n")

# Candidate protein homology and tRNA predictions use read-only main-contig sequences.
subprocess.run(["blastx","-query",str(OUT/"main_candidates.fasta"),
                "-subject",str(ROOT/"working/164_mitofinder_gene_content/G02/run2/sample164_G02_C009_gene_content/sample164_G02_C009_gene_content_tmp/translated_genes_for_database.fasta"),
                "-evalue","1e-5","-seg","yes","-max_target_seqs","100",
                "-outfmt","6 qseqid sseqid pident length mismatch gaps qstart qend sstart send evalue bitscore"],
               check=True,stdout=(OUT/"main_blastx.tsv").open("w"))
subprocess.run(["blastn","-query",str(OUT/"C009_MitoFinder_gene_queries.fasta"),
                "-subject",str(OUT/"main_candidates.fasta"),"-task","blastn","-dust","no",
                "-evalue","1e-12","-max_target_seqs","100",
                "-outfmt","6 qseqid sseqid pident length mismatch gaps qstart qend sstart send evalue bitscore"],
               check=True,stdout=(OUT/"gene_vs_main_blastn.tsv").open("w"))

with (OUT/"trnascan_commands.tsv").open("w") as log:
    for i,r in enumerate(main):
        qid=f"Q{i:02d}"
        one=OUT/f"{qid}.fasta"
        with one.open("w") as fh:
            fh.write(f">{qid}\n{r['sequence']}\n")
        out=OUT/f"{qid}.trnascan.out"
        struct=OUT/f"{qid}.trnascan.struct"
        proc=subprocess.run(["tRNAscan-SE","-M","vert","-o",str(out),"-f",str(struct),str(one)],
                            text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        log.write(f"{qid}\t{r['candidate']}\t{proc.returncode}\t{out}\t{struct}\n")

print(f"main_contigs={len(main)}")
print(f"diagnostics={OUT}")
