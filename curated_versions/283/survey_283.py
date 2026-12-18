"""283: onde está cada gene nos contigs existentes, usando 284 (P. melanomystax, curada) como consulta.
Só leitura das entradas; não concatena nem edita sequências. Executar na raiz do mitogenome_pipeline."""
import csv, subprocess, hashlib
from pathlib import Path
from Bio import SeqIO
W = Path("curated_versions/283")
frag = Path("artemis_ready/mitogenomas_12amostras_curadoria_Artemis_20261007/sample283_fragments")
names = ["C013", "NODE_1", "NODE_2", "NODE_3", "NODE_7", "NODE_11", "NODE_14"]
seqs = {}
with open(W / "283_contigs.fasta", "w") as fh:
    for n in names:
        p = frag / f"283_Phyllodytes_maculosus_{n}.fasta"
        r = list(SeqIO.parse(p, "fasta")); assert len(r) == 1
        seqs[n] = str(r[0].seq).upper()
        fh.write(f">{n}\n{seqs[n]}\n")
        print(n, len(seqs[n]), "sha256(seq)", hashlib.sha256(seqs[n].encode()).hexdigest()[:12])
cur = {x["sample"]: x["current_file"] for x in csv.DictReader(open("curated_versions/CURRENT_VERSIONS.tsv"), delimiter="\t")}
ref = SeqIO.read(cur["284"], "genbank")
print("\nref 284:", " | ".join(f"{f.qualifiers['gene'][0]} {int(f.location.start)+1}..{int(f.location.end)}" for f in ref.features if f.type in ("CDS", "tRNA", "rRNA")))
(W / "ref284_prot.faa").write_text("".join(f">{f.qualifiers['gene'][0]}\n{f.qualifiers['translation'][0]}\n" for f in ref.features if f.type == "CDS"))
(W / "ref284_rrna.fna").write_text("".join(f">{f.qualifiers['gene'][0]}\n{f.extract(ref.seq)}\n" for f in ref.features if f.type == "rRNA"))
fmt = "6 qseqid sseqid pident length qstart qend qlen sstart send evalue bitscore"
for prog, q, extra in [("tblastn", "ref284_prot.faa", ["-db_gencode", "2", "-seg", "no"]), ("blastn", "ref284_rrna.fna", ["-task", "blastn"])]:
    out = subprocess.run([prog, "-query", str(W / q), "-subject", str(W / "283_contigs.fasta"), "-outfmt", fmt, "-evalue", "1e-5", *extra],
                         capture_output=True, text=True, check=True).stdout
    (W / f"{prog}.tsv").write_text(fmt[2:].replace(" ", "\t") + "\n" + out)
    hits = [l.split("\t") for l in out.splitlines()]
    print(f"\n{prog}: gene contig id% qstart-qend/qlen sstart-send")
    for h in sorted(hits, key=lambda h: (h[1], min(int(h[7]), int(h[8])))):
        if int(h[3]) >= 25:
            print(f"  {h[1]:8s} {int(h[7]):6d}-{int(h[8]):<6d} {h[0]:5s} {h[4]}-{h[5]}/{h[6]} id {float(h[2]):.0f}")
