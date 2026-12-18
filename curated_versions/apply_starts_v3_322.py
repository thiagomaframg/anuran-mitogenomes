"""Corrige os inícios de ND4L e ND4 na 322 (parte da v2_stops). A sequência não muda. Executar na raiz do mitogenome_pipeline."""
import re, sys, textwrap
from pathlib import Path
from Bio import SeqIO

Q = " " * 21
src = Path("curated_versions/322/322_Thoropa_miliaris_v2_stops.gb")
out = Path("curated_versions/322/322_Thoropa_miliaris_v3_ND4L_ND4.gb")
PLAN = {"ND4L": ("10186..10464", 10165, 10464), "ND4": ("10482..11822", 10458, 11822)}
if out.exists():
    sys.exit(f"{out} já existe; não sobrescrevo")
text, seq = src.read_text(), SeqIO.read(src, "genbank").seq
for gene, (old, a, b) in PLAN.items():
    new = f"{a}..{b}"
    s = seq[a - 1:b]
    p = str(s.translate(table=2))
    assert len(s) % 3 == 0 and str(s[:3]) == "ATG" and p.endswith("*") and "*" not in p[:-1], gene
    text = re.sub(rf"(?m)^(     gene {{12}}){re.escape(old)}$", lambda m: m[1] + new, text)
    hits = list(re.finditer(rf"(?m)^     CDS {{13}}{re.escape(old)}\n((?:{Q}.*\n)+)", text))
    assert len(hits) == 1, gene
    m = hits[0]
    quals = []
    for line in m[1].splitlines(True):
        if line.startswith(Q + "/"):
            quals.append(line)
        else:
            quals[-1] += line
    assert any(f'/gene="{gene}"' in q for q in quals), gene
    quals = [q for q in quals if not q.startswith(Q + "/translation=")]
    quals = [q for q in quals if not (q.startswith(Q + "/note=") and "boundar" in " ".join(q.split()).lower())]
    body = f'/translation="{p[:-1]}"'
    add = [Q + body[i:i + 59] + "\n" for i in range(0, len(body), 59)]
    if not any("/codon_start=" in q for q in quals):
        add.append(f"{Q}/codon_start=1\n")
    if not any("/transl_table=" in q for q in quals):
        add.append(f"{Q}/transl_table=2\n")
    add += [f'{Q}/note="start codon revised; verify manually in Artemis."\n']
    text = text[:m.start()] + f"     CDS             {new}\n" + "".join(quals + add) + text[m.end():]
note = "CURATION_V3: start codons of ND4L and ND4 revised; sequence unchanged."
text = text.replace("\nFEATURES ", "\n" + "".join(f"            {l}\n" for l in textwrap.wrap(note, 67)) + "FEATURES ")
out.write_text(text)
print("escrito:", out)
