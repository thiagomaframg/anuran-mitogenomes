"""Acrescenta o códon stop (completo ou T incompleto) aos CDS que terminavam sem stop em 269, 284, 322, 341, 342, 348 e 355.
Parte da cópia v2 (322: do original). Inícios e sequência não mudam. Executar a partir da raiz do mitogenome_pipeline."""
import glob, re, sys, textwrap
from pathlib import Path
from Bio import SeqIO

Q = " " * 21
STOPS = {"TAA", "TAG", "AGA", "AGG"}
STOP_NOTE = "TAA stop codon is completed by the addition of 3' A residues to the mRNA"
# gene: (início, fim, stop) em coordenadas do arquivo; "full" = códon completo, "T" = incompleto
F, T = "full", "T"
PLAN = {
    "269": {"ND2": (3908, 4945, F), "COX1": (5320, 6873, F), "ATP8": (7764, 7928, F), "ATP6": (7919, 8600, T), "COX3": (8601, 9384, T),
            "ND3": (9454, 9793, T), "ND4L": (9867, 10151, F), "ND4": (10145, 11504, T), "ND5": (11675, 13480, F), "ND6": (13464, 13961, F),
            "CYTB": (14033, 15175, F)},
    "284": {"ND2": (4419, 5453, F), "COX1": (5829, 7376, F), "ATP8": (8272, 8436, F), "ATP6": (8415, 9110, F), "COX3": (9110, 9893, T),
            "ND3": (9963, 10302, T), "ND4L": (10374, 10676, F), "ND4": (10670, 12034, F), "ND5": (12206, 14008, F), "ND6": (13989, 14486, F),
            "CYTB": (14557, 15705, F)},
    "322": {"ND1": (3063, 3996, T), "COX3": (8897, 9680, T), "ND3": (9750, 10089, T), "CYTB": (14350, 15507, F)},
    "341": {"ND1": (2656, 3616, T), "ATP6": (7841, 8522, T), "COX3": (8523, 9306, T), "ND3": (9376, 9715, T), "ND4": (10067, 11426, T)},
    "342": {"ATP6": (7840, 8521, T), "COX3": (8522, 9305, T), "ND3": (9375, 9714, T), "ND4": (10066, 11425, T)},
    "348": {"COX1": (5782, 7335, F), "ATP6": (8380, 9061, T), "COX3": (9062, 9845, T), "ND3": (9914, 10253, T), "ND4L": (10326, 10610, F),
            "ND4": (10604, 11963, T), "ND6": (13919, 14416, F), "CYTB": (14487, 15644, F)},
    "355": {"ATP6": (7847, 8528, T), "COX3": (8529, 9312, T), "ND3": (9382, 9721, T), "ND4": (10072, 11431, T)},
}
# referência usada só para o tamanho esperado (322: a referência de Thoropa não tem CDS; usada Hylidae como orientação)
REF = {"269": "NC_045110.1", "284": "OR398489.1", "322": "OR398489.1", "341": "NC_045110.1",
       "342": "NC_045110.1", "348": "NC_045110.1", "355": "NC_045110.1"}
ref_aa = {}
for acc in set(REF.values()):
    r = SeqIO.read(f"references/co784_mitofinder/{acc}.gb", "genbank")
    ref_aa[acc] = {x.qualifiers["gene"][0]: len(x.qualifiers["translation"][0]) for x in r.features if x.type == "CDS"}

rows = ["sample\tgene\tstrand\told_location\tnew_location\told_aa\tnew_aa\tref_aa\treference\tstop"]
for n, genes in PLAN.items():
    v2 = glob.glob(f"curated_versions/{n}/*_v2_*.gb")
    src = Path((v2 or glob.glob(f"artemis_ready/mitogenomas_12amostras_curadoria_Artemis_20261007/{n}_*.gb"))[0])
    sp = "_".join(src.name.split("_")[1:3]).removesuffix(".gb")
    ver = "v3" if v2 else "v2"
    out = Path(f"curated_versions/{n}/{n}_{sp}_{ver}_stops.gb")
    if out.exists():
        sys.exit(f"{out} já existe; não sobrescrevo")
    text, rec = src.read_text(), SeqIO.read(src, "genbank")
    for gene, (a, b, stop) in genes.items():
        feat = [x for x in rec.features if x.type == "CDS" and x.qualifiers["gene"][0] == gene]
        assert len(feat) == 1, (n, gene)
        x = feat[0]
        oa, ob, minus = int(x.location.start) + 1, int(x.location.end), x.location.strand == -1
        assert (ob == b) if minus else (oa == a), (n, gene, "o início não deve mudar", oa, ob)
        old, new = f"{oa}..{ob}", f"{a}..{b}"
        s = rec.seq[a - 1:b]
        s = str(s.reverse_complement() if minus else s).upper()
        p = str(rec.seq[a - 1:b].__class__(s[: len(s) // 3 * 3]).translate(table=2))
        if stop == F:
            assert len(s) % 3 == 0 and s[-3:] in STOPS, (n, gene, s[-3:])
            p = p[:-1]
        else:
            assert len(s) % 3 == 1 and s[-1] == "T", (n, gene, s[-4:])
        assert "*" not in p, (n, gene, "stop interno")
        assert s[:3] in ("ATG", "GTG", "ATT", "ATC", "ATA"), (n, gene, s[:3])
        old_aa = len(x.qualifiers["translation"][0].replace(" ", "").rstrip("*"))
        p = "M" + p[1:]
        old_loc = f"complement({old})" if minus else old
        new_loc = f"complement({new})" if minus else new
        text = re.sub(rf"(?m)^(     gene {{12}}){re.escape(old_loc)}$", lambda m: m[1] + new_loc, text)
        hits = [m for m in re.finditer(rf"(?m)^     CDS {{13}}{re.escape(old_loc)}\n((?:{Q}.*\n)+)", text)]
        assert len(hits) == 1, (n, gene, old_loc)
        m = hits[0]
        quals = []
        for line in m[1].splitlines(True):
            if line.startswith(Q + "/"):
                quals.append(line)
            else:
                quals[-1] += line
        assert any(f'/gene="{gene}"' in q for q in quals), (n, gene)
        # saem a tradução antiga, o transl_except/nota de stop antigos e as notas sobre limite não revisto
        quals = [q for q in quals if not q.startswith((Q + "/translation=", Q + "/transl_except="))]
        quals = [q for q in quals if not (q.startswith(Q + "/note=") and
                 any(k in " ".join(q.split()).lower() for k in ("boundar", "stop codon is completed")))]
        body = f'/translation="{p}"'
        add = [Q + body[i:i + 59] + "\n" for i in range(0, len(body), 59)]
        if not any("/codon_start=" in q for q in quals):
            add.append(f"{Q}/codon_start=1\n")
        if not any("/transl_table=" in q for q in quals):
            add.append(f"{Q}/transl_table=2\n")
        if stop == T:
            pos = f"complement({a})" if minus else str(b)
            add.append(f"{Q}/transl_except=(pos:{pos},aa:TERM)\n")
            add += [Q + l + "\n" for l in textwrap.wrap(f'/note="{STOP_NOTE}"', 58)]
        add += [f'{Q}/note="3\' end revised to include the stop codon; verify\n', f'{Q}manually in Artemis."\n']
        if (n, gene) == ("269", "ND6"):  # preservar a proveniência da correção de fita
            add += [f'{Q}/note="strand corrected by orthology, translation, and\n', f'{Q}synteny review"\n']
        text = text[:m.start()] + f"     CDS             {new_loc}\n" + "".join(quals + add) + text[m.end():]
        stop_txt = "T incompleto" if stop == T else s[-3:]
        rows.append(f"{n}\t{gene}\t{'-' if minus else '+'}\t{old}\t{new}\t{old_aa}\t{len(p)}\t{ref_aa[REF[n]][gene]}\t{REF[n]}\t{stop_txt}")
    note = f"CURATION_{ver.upper()}: 3' ends of {', '.join(genes)} revised to include stop codons; sequence unchanged."
    lines = textwrap.wrap(note, 67)
    block = "".join(f"            {l}\n" for l in lines)
    if "\nCOMMENT " not in text:
        block = "COMMENT     " + block[12:]
    text = text.replace("\nFEATURES ", "\n" + block + "FEATURES ")
    text = re.sub(r"(?m)^DEFINITION  CURATION v2;.*\n(?: {12}.*\n)*", "DEFINITION  CURATION v3; CDS boundaries revised; sequence unchanged.\n", text)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text)
    print("escrito:", out, len(genes), "CDS")
Path("curated_versions/changes_v3_stops.tsv").write_text("\n".join(rows) + "\n")
print("total:", len(rows) - 1)
