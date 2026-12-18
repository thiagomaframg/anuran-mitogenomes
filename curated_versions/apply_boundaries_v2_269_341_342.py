"""Corrige somente limites de CDS em cópias dos GenBank de 269, 341 e 342. A sequência não muda.
Executar a partir da raiz do mitogenome_pipeline."""
import glob, re, sys
from pathlib import Path
from Bio import SeqIO

Q = " " * 21
# gene: (loc_antiga, início, fim, stop)   stop: "full" ou "T" (incompleto, antes do tRNA)
PLAN = {
    "269": ("Chiasmocleis_gnoma", {"ND1": ("2772..3692", 2736, 3696, "T"), "COX2": ("7007..7432", 7007, 7702, "full")}),
    "341": ("Dasypops_schirchi", {"ATP8": ("7686..7769", 7686, 7850, "full")}),
    "342": ("Stereocyclops_incrassatus", {"ND1": ("2684..3610", 2654, 3614, "T"), "COX2": ("6928..7317", 6928, 7623, "full")}),
}

for n, (sp, genes) in PLAN.items():
    src = Path(glob.glob(f"final_curated/submission/{sp}_sample{n}_*.gb")[0])
    out = Path(f"curated_versions/{n}/{n}_{sp}_v2_{'_'.join(genes)}.gb")
    if out.exists():
        sys.exit(f"{out} já existe; não sobrescrevo")
    text, seq = src.read_text(), SeqIO.read(src, "genbank").seq
    for gene, (old, a, b, stop) in genes.items():
        new = f"{a}..{b}"
        s = str(seq[a - 1:b])
        p = str(seq[a - 1:a - 1 + len(s) // 3 * 3].translate(table=2))
        if stop == "full":
            assert len(s) % 3 == 0 and p.endswith("*"), (n, gene)
            p = p[:-1]
        else:
            assert len(s) % 3 == 1 and s[-1] == "T", (n, gene)
        assert "*" not in p, (n, gene, "stop interno")
        assert s[:3] in ("ATG", "GTG", "ATT", "ATC", "ATA"), (n, gene, s[:3])
        p = "M" + p[1:]
        text = re.sub(rf"(?m)^(     gene {{12}}){re.escape(old)}$", lambda m: m[1] + new, text)
        m = re.search(rf"(?m)^     CDS {{13}}{re.escape(old)}\n((?:{Q}.*\n)+)", text)
        quals = []  # qualificadores existentes, menos a tradução antiga
        for line in m[1].splitlines(True):
            if line.startswith(Q + "/"):
                quals.append(line)
            else:
                quals[-1] += line
        quals = [q for q in quals if not q.startswith(Q + "/translation=")]
        assert any(f'/gene="{gene}"' in q for q in quals), (n, gene)
        body = f'/translation="{p}"'
        add = [Q + body[i:i + 59] + "\n" for i in range(0, len(body), 59)]
        add.append(f"{Q}/codon_start=1\n")
        if not any("/transl_table=" in q for q in quals):
            add.append(f"{Q}/transl_table=2\n")
        if stop == "T":
            add += [f"{Q}/transl_except=(pos:{b},aa:TERM)\n",
                    f'{Q}/note="TAA stop codon is completed by the addition of 3\' A\n',
                    f'{Q}residues to the mRNA"\n']
        text = text[:m.start()] + f"     CDS             {new}\n" + "".join(quals + add) + text[m.end():]
    # 341/342: a DEFINITION antiga afirma "no boundary changes"; a da 269 é mantida (ressalva de circularização)
    text = text.replace(
        "DEFINITION  FINAL CURATED CANDIDATE; precuration coordinates preserved; no\n            boundary changes.",
        f"DEFINITION  CURATION v2; {' and '.join(genes)} boundaries revised; sequence unchanged.")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text)
    print("escrito:", out)
