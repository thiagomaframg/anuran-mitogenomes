"""A junção terminal do C001 está dentro de uma repetição? E as reads que a atravessam tocam sequência única?
Executar na raiz do mitogenome_pipeline (env mitocurator): python curated_versions/211/juncao_C001_20261203/repeat_context.py"""
import collections, subprocess
from pathlib import Path
import pysam
from Bio import SeqIO

D = Path("curated_versions/211/juncao_C001_20261203")
E = "/home/thiagomafra/bin/anaconda3/envs/mitocurator/bin"
s = str(SeqIO.read(D / "rotated.fasta", "fasta").seq)
n = len(s); h = n // 2; J = n - h
rc = lambda x: x[::-1].translate(str.maketrans("ACGT", "TGCA"))
orig = lambda p: (p + h) % n + 1        # índice da referência rotated -> posição 1-based no C001

for k in (15, 21, 31):
    count = collections.Counter(min(x, rc(x)) for x in (s[i:i + k] for i in range(n - k + 1)))
    rep = [False] * n
    for i in range(n - k + 1):
        x = s[i:i + k]
        if count[min(x, rc(x))] > 1:
            for p in range(i, i + k):
                rep[p] = True
    # bloco repetitivo em volta da junção, tolerando trechos únicos menores que 40 bp
    def extend(step):
        p, last, gap = J, J, 0
        while 0 <= p + step < n and gap < 40:
            p += step
            if rep[p]: last, gap = p, 0
            else: gap += 1
        return last
    a, b = extend(-1), extend(1)
    print(f"k={k}: bases na junção repetidas={rep[J - 1] and rep[J]}; bloco repetitivo em torno da junção: "
          f"C001 {orig(a)}..fim + 1..{orig(b)} = {b - a + 1} bp ({J - a} antes e {b - J + 1} depois da junção)")
    if k == 21:
        A, B = a, b + 1

# a sequência que cruza a junção existe em outro lugar?
(D / "window.fa").write_text(f">win\n{s[J - 150:J + 150]}\n")
out = subprocess.run([f"{E}/blastn", "-task", "blastn", "-query", D / "window.fa", "-subject", D / "rotated.fasta", "-dust", "no",
                      "-evalue", "1e-5", "-outfmt", "6 qstart qend sstart send pident"], capture_output=True, text=True).stdout.split("\n")
print("\nHSPs da janela de 300 bp (150+150) contra o candidato (coordenadas C001; junção entre q150 e q151):")
for l in filter(None, out):
    qa, qb, sa, sb, ident = l.split("\t")
    print(f"  q{qa}-{qb} -> {orig(int(sa) - 1)}-{orig(int(sb) - 1)} {float(ident):.1f}%")

bam = pysam.AlignmentFile(D / "rotated.bam")
reads = [r for r in bam if not (r.is_secondary or r.is_supplementary or r.is_unmapped)]
bridge = {r.query_name for r in reads if r.reference_start <= A - 20 and r.reference_end >= B + 20}
mates = collections.defaultdict(list)
for r in reads:
    mates[r.query_name].append(r)
across = [q for q, m in mates.items() if len(m) == 2 and min(x.reference_start for x in m) <= A - 20
          and max(x.reference_end for x in m) >= B + 20
          and max(x.reference_end for x in m) - min(x.reference_start for x in m) <= 2000]
ins = sorted(r.template_length for r in reads if r.is_proper_pair and 0 < r.template_length < 2000)
print(f"\nbloco (k=21): {B - A} bp | reads que o atravessam inteiro (20 bp únicos de cada lado): {len(bridge)}"
      f" | pares com um mate em cada flanco: {len(across)}")
print(f"insert dos pares: mediana {ins[len(ins) // 2]}, percentil 99 {ins[int(len(ins) * .99)]}")
span = [r for r in reads if any(a <= J - 20 and b >= J + 20 for a, b in r.get_blocks())]
nm = collections.Counter(min(r.get_tag("NM"), 5) for r in span)
print("reads sobre a junção:", len(span), "| mismatches (NM, 5=5 ou mais):", dict(sorted(nm.items())),
      "| com MAPQ>=30 e NM<=1:", sum(r.mapq >= 30 and r.get_tag("NM") <= 1 for r in span),
      "| inícios distintos:", len({(r.reference_start, r.is_reverse) for r in span}))

# reads que saem de sequência única e entram na repetição, e profundidade do bloco
left = [r for r in reads if r.reference_start <= A - 20 and r.reference_end >= A + 20]
right = [r for r in reads if r.reference_start <= B - 20 and r.reference_end >= B + 20]
print(f"\nflanco único esquerdo -> repetição: {len(left)} reads, das quais {sum(r.reference_end >= J + 20 for r in left)} cruzam também o fim->início")
print(f"repetição -> flanco único direito: {len(right)} reads, das quais {sum(r.reference_start <= J - 20 for r in right)} cruzam também o fim->início")
depth = [0] * n
for r in reads:
    for a, b in r.get_blocks():
        for p in range(a, b):
            depth[p] += 1
outside = sorted(depth[p] for p in range(200, n - 200) if not A - 200 <= p < B + 200)
med = outside[len(outside) // 2]
block = sum(depth[A:B]) / (B - A)
print(f"profundidade: mediana fora do bloco {med}; média no bloco {block:.0f} ({block / med:.1f}x); "
      f"comprimento do bloco compatível com a profundidade ~{block / med * (B - A):.0f} bp (estimativa grosseira)")
