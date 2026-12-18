"""Início TTG em ND1 de 079, 230 e 322 (decisão do usuário em 2026-12-03). A sequência não muda.
O TTG é declarado como Met por transl_except; sem isso o table2asn 1.28.943 acusa SEQ_FEAT.StartCodon.
Executar na raiz do mitogenome_pipeline."""
import re, sys, textwrap
from pathlib import Path
from Bio import SeqIO

Q = " " * 21
# amostra: (arquivo de origem, arquivo de saída, versão, início novo)
PLAN = {
    "079": ("079_Sphaenorhynchus_palustris_v2_ND1_COX3_ND3_ND4.gb", "079_Sphaenorhynchus_palustris_v3_ND1start.gb", "V3", 2675),
    "230": ("230_Nyctimantis_brunoi_v2_ND1_ND2_COX3_ND3_ND4.gb", "230_Nyctimantis_brunoi_v3_ND1start.gb", "V3", 3356),
    "322": ("322_Thoropa_miliaris_v3_ND4L_ND4.gb", "322_Thoropa_miliaris_v4_ND1start.gb", "V4", 3036),
}
for n, (src_name, out_name, ver, start) in PLAN.items():
    src, out = Path(f"curated_versions/{n}/{src_name}"), Path(f"curated_versions/{n}/{out_name}")
    if out.exists():
        sys.exit(f"{out} já existe; não sobrescrevo")
    text, rec = src.read_text(), SeqIO.read(src, "genbank")
    x = [f for f in rec.features if f.type == "CDS" and f.qualifiers["gene"][0] == "ND1"]
    assert len(x) == 1
    oa, b = int(x[0].location.start) + 1, int(x[0].location.end)
    old, new = f"{oa}..{b}", f"{start}..{b}"
    s = rec.seq[start - 1:b]
    p = str(s[: len(s) // 3 * 3].translate(table=2))
    assert str(s[:3]) == "TTG" and len(s) == 961 and str(s[-1]) == "T" and "*" not in p, (n, str(s[:3]), len(s))
    # o início deve vir logo após o tRNA-Leu
    assert any(f.type == "tRNA" and int(f.location.end) == start - 1 for f in rec.features), n
    p = "M" + p[1:]
    text = re.sub(rf"(?m)^(     gene {{12}}){re.escape(old)}$", lambda m: m[1] + new, text)
    hits = list(re.finditer(rf"(?m)^     CDS {{13}}{re.escape(old)}\n((?:{Q}.*\n)+)", text))
    assert len(hits) == 1, n
    m = hits[0]
    quals = []
    for line in m[1].splitlines(True):
        if line.startswith(Q + "/"):
            quals.append(line)
        else:
            quals[-1] += line
    assert any(q.startswith(f"{Q}/transl_except=(pos:{b},aa:TERM)") for q in quals), n
    quals = [q for q in quals if not q.startswith(Q + "/translation=")]
    body = f'/translation="{p}"'
    add = [Q + body[i:i + 59] + "\n" for i in range(0, len(body), 59)]
    add.append(f"{Q}/transl_except=(pos:{start}..{start + 2},aa:Met)\n")
    add += [Q + l + "\n" for l in textwrap.wrap('/note="TTG start codon immediately after tRNA-Leu, translated as Met; verify before submission."', 58)]
    text = text[:m.start()] + f"     CDS             {new}\n" + "".join(quals + add) + text[m.end():]
    note = f"CURATION_{ver}: ND1 start moved to the TTG codon at {start}; sequence unchanged."
    lines = textwrap.wrap(note, 67)
    block = "".join(f"            {l}\n" for l in lines)
    if "\nCOMMENT " not in text:
        block = "COMMENT     " + block[12:]
    text = text.replace("\nFEATURES ", "\n" + block + "FEATURES ")
    text = re.sub(r"(?m)^DEFINITION  CURATION v2; CDS boundaries", f"DEFINITION  CURATION {ver.lower()}; CDS boundaries", text)
    out.write_text(text)
    print("escrito:", out, old, "->", new, len(p), "aa")
