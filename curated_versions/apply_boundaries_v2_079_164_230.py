"""Corrige somente limites de CDS em cópias dos GenBank de 079, 164 e 230. A sequência não muda.
Executar a partir da raiz do mitogenome_pipeline."""
import glob, re, sys, textwrap
from pathlib import Path
from Bio import SeqIO

Q = " " * 21
# gene: (loc_antiga, início, fim, stop)   stop: "full" ou "T" (incompleto, antes do tRNA)
PLAN = {
    "079": ("Sphaenorhynchus_palustris", {"ND1": ("2660..3634", 2660, 3635, "T"), "COX3": ("8552..9334", 8552, 9335, "T"),
            "ND3": ("9405..9743", 9405, 9744, "T"), "ND4": ("10148..11476", 10112, 11476, "full")}),
    "164": ("Chiasmocleis_schubarti", {"ND1": ("3775..4710", 3754, 4714, "T"), "ATP6": ("8931..9611", 8931, 9612, "T"),
            "COX3": ("9613..10395", 9613, 10396, "T"), "ND3": ("10464..10802", 10464, 10803, "T"), "ND4": ("11154..12509", 11154, 12513, "T")}),
    "230": ("Nyctimantis_brunoi", {"ND1": ("3341..4315", 3341, 4316, "T"), "ND2": ("4526..5497", 4526, 5560, "full"),
            "COX3": ("9217..9999", 9217, 10000, "T"), "ND3": ("10121..10408", 10070, 10409, "T"), "ND4": ("10813..12141", 10777, 12141, "full")}),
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
        quals = [f'{Q}/note="Transferred from C009-specific MitoFinder GFF; CDS\n{Q}boundaries revised in CURATION_V2; verify manually in Artemis."\n'
                 if "Transferred without coordinate change" in q else q for q in quals]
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
    lines = textwrap.wrap(note, 67)
    block = "".join(f"            {l}\n" for l in lines)
    if "\nCOMMENT " not in text:
        block = "COMMENT     " + block[12:]
    text = text.replace("\nFEATURES ", "\n" + block + "FEATURES ")
    if n == "079":
        text, k = re.subn(r"(?m)^DEFINITION  FINAL CURATED CANDIDATE; residual noncoding repeat ambiguity\n {12}documented\.\n",
                          "DEFINITION  CURATION v2; CDS boundaries revised, sequence unchanged; residual\n            noncoding repeat ambiguity documented.\n", text)
        assert k == 1
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text)
    print("escrito:", out)
