"""Conta o suporte de reads à junção terminal do C001, com controles internos nas mesmas referências.
Executar na raiz do mitogenome_pipeline (env mitocurator): python curated_versions/211/juncao_C001_20261203/count_support.py
Atravessar a posição J = um bloco contínuo alinhado cobre pelo menos A bp de cada lado (sem clipping nem indel no meio).
Contam alinhamentos primários, por nome de read (QNAME). Par sobre J = mates em orientação FR, insert <= 600, um de cada lado do centro."""
import collections
from pathlib import Path
import pysam
from Bio import SeqIO

D = Path("curated_versions/211/juncao_C001_20261203")
n = len(SeqIO.read(D / "rotated.fasta", "fasta")); h = n // 2
J = {"direct": 500, "rotated": n - h}               # índice 0-based da primeira base do início do C001
rot = lambda p: (p - h) % n                          # coordenada 0-based do C001 -> referência rotated
sites = {"direct": [("JUNÇÃO fim->início", 500), ("controle: C001 posição de -250", 250), ("controle: C001 posição 251", 750)],
         "rotated": [("JUNÇÃO fim->início", J["rotated"]), ("transição linear 307|308", rot(307)),
                     ("transição linear 16260|16261", rot(16260))]
                    + [(f"controle interno C001 {p}", rot(p)) for p in (2000, 5000, 12000, 14000)]}

for ref, positions in sites.items():
    bam = pysam.AlignmentFile(D / f"{ref}.bam")
    reads = [r for r in bam if not (r.is_secondary or r.is_supplementary or r.is_unmapped)]
    print(f"\n## {ref}.bam: {len(reads)} alinhamentos primários")
    print("posição\tcobrem\tatravessam_20\tatravessam_30\tatravessam_40\tatravessam_20_MAPQ30\tpares\tpares_MAPQ30\tsoft_clip_a_5bp")
    for label, j in positions:
        cover, span, q30 = set(), collections.defaultdict(set), set()
        clip, pairs, pairs30 = set(), set(), set()
        for r in reads:
            blocks = r.get_blocks()
            if any(a <= j < b for a, b in blocks):
                cover.add(r.query_name)
            for anchor in (20, 30, 40):
                if any(a <= j - anchor and b >= j + anchor for a, b in blocks):
                    span[anchor].add(r.query_name)
                    if anchor == 20 and r.mapq >= 30:
                        q30.add(r.query_name)
            c = r.cigartuples
            if (c[0][0] == 4 and c[0][1] >= 10 and abs(r.reference_start - j) <= 5) or \
               (c[-1][0] == 4 and c[-1][1] >= 10 and abs(r.reference_end - j) <= 5):
                clip.add(r.query_name)
            t = r.template_length
            if r.is_paired and not r.mate_is_unmapped and not r.is_reverse and r.mate_is_reverse and 0 < t <= 600 \
                    and r.reference_start < j <= r.reference_start + t \
                    and (r.reference_start + r.reference_end) / 2 < j < (r.next_reference_start + r.reference_start + t) / 2:
                pairs.add(r.query_name)
                if r.mapq >= 30:
                    pairs30.add(r.query_name)
        print(f"{label}\t{len(cover)}\t{len(span[20])}\t{len(span[30])}\t{len(span[40])}\t{len(q30)}\t{len(pairs)}\t{len(pairs30)}\t{len(clip)}")

    # o que vem depois do fim / antes do início: sequências cortadas (soft clip) perto da junção
    j = J[ref]
    for side in ("depois do fim do C001", "antes do início do C001"):
        clips = []
        for r in reads:
            c = r.cigartuples
            if side.startswith("depois") and c[-1][0] == 4 and c[-1][1] >= 15 and abs(r.reference_end - j) <= 30:
                clips.append((r.reference_end - j, r.query_sequence[-c[-1][1]:]))
            if side.startswith("antes") and c[0][0] == 4 and c[0][1] >= 15 and abs(r.reference_start - j) <= 30:
                clips.append((r.reference_start - j, r.query_sequence[:c[0][1]]))
        where = collections.Counter(o for o, _ in clips).most_common(3)
        seqs = collections.Counter((s[:20] if side.startswith("depois") else s[-20:]) for _, s in clips).most_common(3)
        print(f"clipping {side}: {len(clips)} reads; deslocamentos mais comuns {where}; trechos mais comuns {seqs}")
