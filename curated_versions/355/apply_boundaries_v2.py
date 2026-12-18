"""355 (Stereocyclops histrio): corrige somente os limites de ND1 e ND6 numa cópia do GenBank.
A sequência não é alterada. Executar a partir da raiz do mitogenome_pipeline."""
import re, sys, textwrap, datetime
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq

SRC = Path("final_curated/submission/Stereocyclops_histrio_sample355_mitogenome_final.gb")
OUT = Path("curated_versions/355/355_Stereocyclops_histrio_v2_ND1_ND6.gb")
if OUT.exists():
    sys.exit(f"{OUT} já existe; não sobrescrevo")

text = SRC.read_text()
seq = SeqIO.read(SRC, "genbank").seq
Q = " " * 21

def protein(start, end, strand):
    s = seq[start - 1:end]
    if strand == -1:
        s = s.reverse_complement()
    p = str(s[: len(s) // 3 * 3].translate(table=2)).rstrip("*")
    assert "*" not in p, "stop interno"
    # M no códon de início (código 2 aceita ATN/GTG como iniciador)
    return "M" + p[1:]

def qualifier(p):
    body = f'/translation="{p}"'
    return "".join(Q + body[i:i + 59] + "\n" for i in range(0, len(body), 59))

def replace(gene, old_loc, new_loc, start, end, strand, extra):
    global text
    old_gene = f"     gene            {old_loc}\n"
    assert text.count(old_gene) == 1, old_gene
    text = text.replace(old_gene, f"     gene            {new_loc}\n")
    pat = re.compile(rf'     CDS             {re.escape(old_loc)}\n(?:{Q}.*\n)*?{Q}/gene="{gene}"\n')
    new = (f"     CDS             {new_loc}\n" + qualifier(protein(start, end, strand))
           + f'{Q}/gene="{gene}"\n{Q}/codon_start=1\n{Q}/transl_table=2\n'
           + "".join(Q + line + "\n" for line in extra))
    text, n = pat.subn(lambda _: new, text)
    assert n == 1, gene

# ND1: ATG logo após tRNA-Leu2 (..2661); stop incompleto T antes de tRNA-Ile (3623..)
assert str(seq[2661:2664]) == "ATG" and str(seq[3621]) == "T"
replace("ND1", "2692..3618", "2662..3622", 2662, 3622, 1, [
    "/transl_except=(pos:3622,aa:TERM)",
    '/note="TAA stop codon is completed by the addition of 3\' A',
    'residues to the mRNA"',
])
# ND6 (fita -): stop AGA em 13390..13392
assert str(Seq(str(seq[13389:13392])).reverse_complement()) == "AGA"
replace("ND6", "complement(13645..13881)", "complement(13390..13881)", 13390, 13881, -1, [])

old_def = "DEFINITION  FINAL CURATED CANDIDATE; precuration coordinates preserved; no\n            boundary changes."
assert text.count(old_def) == 1
text = text.replace(old_def, "DEFINITION  CURATION v2; ND1 and ND6 boundaries revised; sequence unchanged.")
OUT.write_text(text)
print("escrito:", OUT)
