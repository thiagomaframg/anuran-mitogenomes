"""Revisão dos 7 tRNAs da 269 que diferem do MiTFi. Só lê os arquivos; não altera anotações.
Critérios: pareamento do braço aceptor (7 pb), ARWEN, tRNAscan-SE e posição dos ortólogos.
Executar na raiz do mitogenome_pipeline: python curated_versions/revisao_trna269_20261203/review_trna269.py"""
import csv, re, subprocess
from pathlib import Path
from Bio import SeqIO
from Bio.Align import PairwiseAligner

out = Path("curated_versions/revisao_trna269_20261203")
cur = {r["sample"]: r["current_file"] for r in csv.DictReader(open("curated_versions/CURRENT_VERSIONS.tsv"), delimiter="\t")}
recs = {n: SeqIO.read(p, "genbank") for n, p in cur.items()}
g = recs["269"].seq.upper()
rows = [r for r in csv.DictReader(open("curated_versions/padronizado_20261203/trna_identidade.tsv"), delimiter="\t")
        if r["sample"] == "269" and (r["start"], r["end"]) != (r["mitfi_start"], r["mitfi_end"])]

(out / "269.fasta").write_text(f">s269\n{g}\n")
subprocess.run(["arwen", "-gcvert", "-w", "-o", str(out / "arwen.txt"), str(out / "269.fasta")], check=True, capture_output=True)
subprocess.run(["tRNAscan-SE", "-M", "vert", "-Q", "-o", str(out / "trnascan.txt"), str(out / "269.fasta")], check=True, capture_output=True)
arwen = []
for line in (out / "arwen.txt").read_text().splitlines():
    m = re.search(r"(c?)\[(\d+),(\d+)\]", line)
    if m:
        arwen.append((int(m[2]), int(m[3]), -1 if m[1] else 1))
scan = []
for line in (out / "trnascan.txt").read_text().splitlines():
    p = line.split()
    if len(p) > 4 and p[0] == "s269":
        a, b = int(p[2]), int(p[3])
        scan.append((min(a, b), max(a, b), 1 if a < b else -1))

def best(calls, a, b, s):
    c = [(min(b, y) - max(a, x), x, y) for x, y, t in calls if t == s and min(b, y) - max(a, x) > 30]
    return f"{max(c)[1]}..{max(c)[2]}" if c else "não detectado"

def seq_of(a, b, s):
    q = g[a - 1:b]
    return str(q if s == 1 else q.reverse_complement())

PAIRS = {"AT", "TA", "GC", "CG", "GT", "TG"}
def stem(q):
    # base i (5') pareia com len-2-i; a última base é o discriminador (CCA é adicionado depois)
    p = [q[i] + q[len(q) - 2 - i] for i in range(7)]
    return sum(x in PAIRS for x in p), " ".join(f"{x[0]}-{x[1]}" if x in PAIRS else f"{x[0]}x{x[1]}" for x in p)

al = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1, open_gap_score=-4, extend_gap_score=-1)
al.query_end_gap_score = 0  # sobras do trecho da 269 (alvo) não penalizam

def project(window, query):
    """Posições (0-based) no trecho da 269 alinhadas à primeira e à última base do ortólogo."""
    a = al.align(window, query)[0]
    t, q = a.aligned
    first = t[0][0] - q[0][0]
    last = t[-1][1] - 1 + (len(query) - q[-1][1])
    return first, last, a.score

ref = SeqIO.read("references/co784_mitofinder/NC_045110.1.gb", "genbank")
ref_trnas = [str(f.extract(ref.seq)).upper() for f in ref.features if f.type == "tRNA"]
summary = ["gene\tstrand\tarquivo\tmitfi\tarwen\ttrnascan\tpares_arquivo\tpares_mitfi\tortologos_como_arquivo\tortologos_como_mitfi\tortologos_outro\tNC_045110"]
detail = ["gene\tamostra\tcomprimento\tinicio_projetado\tfim_projetado"]
for r in rows:
    s = 1 if r["strand"] == "+" else -1
    fa, fb, ma, mb = (int(r[k]) for k in ("start", "end", "mitfi_start", "mitfi_end"))
    lo, hi = min(fa, ma) - 8, max(fb, mb) + 8
    window = seq_of(lo, hi, s)
    to_genome = lambda i, j: (lo + i, lo + j) if s == 1 else (hi - j, hi - i)
    count = {"arquivo": [], "mitfi": [], "outro": []}
    for n, rec in recs.items():
        if n == "269":
            continue
        f = next(x for x in rec.features if x.type == "tRNA" and x.qualifiers["gene"][0] == r["new_gene"])
        q = str(f.extract(rec.seq)).upper()
        i, j, _ = project(window, q)
        a, b = to_genome(i, j)
        detail.append(f"{r['new_gene']}\t{n}\t{len(q)}\t{a}\t{b}")
        key = "arquivo" if (a, b) == (fa, fb) else "mitfi" if (a, b) == (ma, mb) else "outro"
        count[key].append(f"{n}" if key != "outro" else f"{n}:{a}..{b}")
    i, j, _ = max((project(window, q) for q in ref_trnas), key=lambda t: t[2])
    ra, rb = to_genome(i, j)
    nf, pf = stem(seq_of(fa, fb, s))
    nm, pm = stem(seq_of(ma, mb, s))
    summary.append("\t".join([r["new_gene"], r["strand"], f"{fa}..{fb}", f"{ma}..{mb}", best(arwen, fa, fb, s), best(scan, fa, fb, s),
                              f"{nf}/7", f"{nm}/7", str(len(count["arquivo"])), str(len(count["mitfi"])),
                              ", ".join(count["outro"]) or "-", f"{ra}..{rb}"]))
    print(f"{r['new_gene']} ({r['strand']})  trecho 5'->3': {window}")
    print(f"  arquivo {fa}..{fb}: {nf}/7  {pf}")
    print(f"  mitfi   {ma}..{mb}: {nm}/7  {pm}")
(out / "resumo.tsv").write_text("\n".join(summary) + "\n")
(out / "ortologos.tsv").write_text("\n".join(detail) + "\n")
print()
print("\n".join(summary))
