"""283: candidatos de início/fim de cada CDS nos dois blocos, a partir do hit de tblastn (proteínas da 284)."""
import subprocess
from Bio import SeqIO
from Bio.Seq import Seq
W = "curated_versions/283/"
seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse("mitocurator_runs/283_manual/two_blocks.fa", "fasta")}
ref = {r.id: len(r.seq) for r in SeqIO.parse(W + "ref284_prot.faa", "fasta")}
genes = {"C013": ["COX1", "ATP8", "ATP6", "COX3", "ND4L", "ND4", "ND5", "ND6"], "L8026": ["ND1", "ND2", "COX2", "ND3", "ND6", "CYTB"]}
trna = {}
for b, c in (("A", "C013"), ("B", "L8026")):
    for line in open(W + f"mitfi_{b}.txt"):
        if line.startswith(">"):
            p = line[1:].split("|")
            if float(p[3]) >= 30:
                trna.setdefault(c, []).append((int(p[1]), int(p[2]), p[6], p[8]))
hits = subprocess.run(["tblastn", "-query", W + "ref284_prot.faa", "-subject", "mitocurator_runs/283_manual/two_blocks.fa", "-db_gencode", "2",
                       "-seg", "no", "-evalue", "1e-3", "-outfmt", "6 qseqid sseqid sstart send qstart qend pident bitscore"],
                      capture_output=True, text=True, check=True).stdout.split("\n")
STARTS, STOPS = {"ATG", "ATA", "ATT", "ATC", "GTG", "TTG"}, {"TAA", "TAG", "AGA", "AGG"}
rc = lambda s: str(Seq(s).reverse_complement())
for c, gl in genes.items():
    for g in gl:
        h = max((x.split("\t") for x in hits if x.startswith(g + "\t" + c)), key=lambda x: float(x[7]))
        s, e, qs, qe = map(int, h[2:6])
        minus = s > e
        seq = rc(seqs[c]) if minus else seqs[c]
        n = len(seq)
        a, b = (n - s, n - e + 1) if minus else (s - 1, e)  # 0-based, meio-aberto, na fita do gene
        conv = lambda i, j: f"{n - j + 1}..{n - i}" if minus else f"{i + 1}..{j}"
        stop = next((i for i in range(a, n - 2, 3) if seq[i:i + 3] in STOPS), None)
        starts, i = [], a - (qs - 1) * 3 + 45
        while i >= 0 and i > a - (qs - 1) * 3 - 90:
            if seq[i:i + 3] in STOPS and i < a:
                break
            if seq[i:i + 3] in STARTS and abs((a - i) // 3 - (qs - 1)) <= 15:
                starts.append(i)
            i -= 3
        exp = a - (qs - 1) * 3
        starts = sorted(starts, key=lambda i: abs(i - exp))[:4]
        print(f"\n{c} {g} {'(-)' if minus else '(+)'} hit {min(s,e)}..{max(s,e)} ref {qs}-{qe}/{ref[g]} id {float(h[6]):.0f}")
        print("   starts:", ", ".join(f"{seq[i:i+3]} {n - i if minus else i + 1} (aa até fim do hit+: {(stop - i)//3})" for i in starts))
        print(f"   1o stop em fase: {seq[stop:stop+3]} {conv(stop, stop+3)}; fim do hit+: {seq[b:b+12]}")
    print(f"\n{c} tRNAs:", " | ".join(f"{t[2]}{'' if t[3]=='plus' else '(-)'} {t[0]}..{t[1]}" for t in sorted(trna[c])))
