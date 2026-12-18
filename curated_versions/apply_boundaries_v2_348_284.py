"""Corrige somente limites de CDS em cópias dos GenBank de 348 e 284 (topologia não resolvida). A sequência não muda.
Executar a partir da raiz do mitogenome_pipeline."""
import glob, re, sys, textwrap
from pathlib import Path
from Bio import SeqIO

Q = " " * 21
# gene: (loc_antiga, início, fim, stop)   stop: "full" ou "T" (incompleto, antes do tRNA)
PLAN = {
    "348": ("Chiasmocleis_veracruz", {"ND1": ("3263..4159", 3203, 4163, "T"), "ND2": ("4404..5291", 4374, 5411, "full"),
            "COX2": ("7469..8155", 7469, 8164, "full"), "ATP8": ("8225..8362", 8225, 8389, "full"), "ND5": ("12217..13932", 12133, 13935, "full")}),
    "284": ("Phyllodytes_melanomystax", {"ND1": ("3248..4204", 3248, 4211, "T"), "COX2": ("7513..8187", 7513, 8197, "T")}),
}

for n, (sp, genes) in PLAN.items():
    src = Path(f"artemis_ready/mitogenomas_12amostras_curadoria_Artemis_20261007/{n}_{sp}.gb")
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
        if not any("/codon_start=" in q for q in quals):
            add.append(f"{Q}/codon_start=1\n")
        if not any("/transl_table=" in q for q in quals):
            add.append(f"{Q}/transl_table=2\n")
        if stop == "T":
            add += [f"{Q}/transl_except=(pos:{b},aa:TERM)\n",
                    f'{Q}/note="TAA stop codon is completed by the addition of 3\' A\n',
                    f'{Q}residues to the mRNA"\n']
        text = text[:m.start()] + f"     CDS             {new}\n" + "".join(quals + add) + text[m.end():]
    # os COMMENT originais dizem que não houve refinamento de limites: registrar a revisão
    assert text.count("\nFEATURES ") == 1
    note = f"CURATION_V2: CDS boundaries of {', '.join(genes)} revised; sequence unchanged."
    text = text.replace("\nFEATURES ", "\n" + "".join(f"            {l}\n" for l in textwrap.wrap(note, 67)) + "FEATURES ")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text)
    print("escrito:", out)
