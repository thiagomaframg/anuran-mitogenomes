#!/usr/bin/env python3
"""Extrai 13 PCGs e 2 rRNAs, alinha (MAFFT), filtra (trimAl) e monta as matrizes particionadas.

Uso: python -I figures/phylogeny/build_matrices.py [run2|run3|run4|run5]   (ambiente conda mitocurator; mafft e trimal no PATH)
Entradas: curated_versions/CURRENT_VERSIONS.tsv, reference_table.tsv, reference_candidates.gb
Saídas em run1/: genes/, nt.fasta, nt.partitions.nex, nt_no283ND6.*, aa.fasta, aa.partitions.nex,
matrix_qc.tsv, genes_qc.tsv
Com "run2": as mesmas saídas em run2/, somando as referências "incluir" de reference_search_20261204/proposal.tsv
(conjunto ampliado, aprovado em 2026-12-04).
"run3": o ampliado válido (55 táxons). "run2" inclui por engano OZ555990.1, que é de peixe, e NÃO deve ser usado.
"run4": run3 mais as referências "incluir" de reference_search_all_20261204/proposal.tsv.
"run5": os mesmos 92 táxons da run4, com os GenBank atuais em 2026-12-24.
Análise de sensibilidade da amostragem (2026-12-08), saídas em sensitivity_20261208/<nome>/:
"poda" (run4 sem 12 referências), "ranoides" (run4 mais 14 Ranoidea externos a Microhylidae) e "poda_ranoides".
"""
import csv
import hashlib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RUN = sys.argv[1] if len(sys.argv) > 1 else "run1"
SENS = ("poda", "ranoides", "poda_ranoides")
PODA = ("NC_027686.1 JX564876.1 NC_005794.2 NC_047224.1 "                      # Bufonidae
        "NC_030054.1 MT627206.1 MT627188.1 MT627178.1 NC_037380.1 "           # Dendrobatidae
        "OR416189.1 JX564897.1 NC_019999.1").split()  # Ceuthomantis, Telmatobius vellardi, Platyplectrum
assert RUN in ("run1", "run2", "run3", "run4", "run5") + SENS, RUN
OUT = HERE / "sensitivity_20261208" / RUN if RUN in SENS else HERE / os.environ.get("OUTDIR", RUN)  # OUTDIR: mesma seleção de táxons em outra pasta
GEN = OUT / "genes"
GEN.mkdir(parents=True, exist_ok=True)
PCG = "ND1 ND2 COX1 COX2 ATP8 ATP6 COX3 ND3 ND4L ND4 ND5 ND6 CYTB".split()
RRNA = ["rrnS", "rrnL"]
ALIAS = {"CO1": "COX1", "COI": "COX1", "CO2": "COX2", "COII": "COX2", "CO3": "COX3", "COIII": "COX3",
         "COXI": "COX1", "COXII": "COX2", "COXIII": "COX3", "COB": "CYTB", "CYT B": "CYTB",
         "ATPASE6": "ATP6", "ATPASE8": "ATP8"}
TRIMAL = shutil.which("trimal") or "/home/thiagomafra/bin/trimal"
MAFFT = ["/usr/bin/mafft", "--localpair", "--maxiterate", "1000", "--thread", "1", "--quiet"]


def gene_of(f):
    q = f.qualifiers
    if f.type == "rRNA":
        text = (q.get("gene", [""])[0] + " " + q.get("product", [""])[0]).lower()
        small = any(k in text for k in ("12s", "s-rrna", "rrns", "rrn12", "small"))
        large = any(k in text for k in ("16s", "l-rrna", "rrnl", "rrn16", "large"))
        assert small != large, text
        return "rrnS" if small else "rrnL"
    name = q.get("gene", q.get("product", ["?"]))[0].upper().replace("NAD", "ND")
    name = ALIAS.get(name, name)
    assert name in PCG, name
    return name


def label(text):
    return re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_")


def extract(record):
    """gene -> sequência na fita codificante; PCGs sem o stop (completo ou T/TA) e em múltiplos de 3."""
    out, info = {}, {}
    for f in record.features:
        if f.type not in ("CDS", "rRNA"):
            continue
        gene = gene_of(f)
        assert gene not in out, (record.id, gene)
        s = str(f.extract(record.seq)).upper()
        if f.type == "CDS":
            s = s[int(f.qualifiers.get("codon_start", [1])[0]) - 1:]
            if len(s) % 3:
                tail = s[-(len(s) % 3):]
                s = s[: -len(tail)]
            # remove stop completo no final (AGA/AGG também são stop no código 2)
            if str(Seq(s[-3:]).translate(table=2)) == "*":
                s = s[:-3]
            p = str(Seq(s).translate(table=2))
            info[gene] = (len(p), p.count("*"), p.count("X"))
            # codon com stop interno vira dado ausente (anotação de referência suspeita; ver genes_qc.tsv)
            s = "".join("NNN" if p[i] == "*" else s[3 * i: 3 * i + 3] for i in range(len(p)))
        out[gene] = s
    return out, info


# --- sequências ---------------------------------------------------------------------------------
data, origin, qc = {}, {}, []
blocks = {}
with open(ROOT / "curated_versions/CURRENT_VERSIONS.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        path = ROOT / r["current_file"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == r["sha256"], r["sample"]
        g = SeqIO.read(path, "genbank")
        sample = r["sample"].rstrip("AB")
        name = f"{label(g.annotations['organism'])}_{sample}"
        genes, info = extract(g)
        assert not set(genes) & set(data.get(name, {})), name
        data.setdefault(name, {}).update(genes)  # 283: um táxon, genes de dois blocos
        origin[name] = ("amostra", sample)
        qc += [(name, k, *v) for k, v in info.items()]
with open(HERE / "reference_table.tsv") as fh:
    use = {r["accession"] for r in csv.DictReader(fh, delimiter="\t") if r["proposal"] == "incluir"}
for g in SeqIO.parse(HERE / "reference_candidates.gb", "genbank"):
    if g.id in use:
        name = f"{label(g.annotations['organism'])}_{label(g.id.split('.')[0])}"
        data[name], info = extract(g)
        origin[name] = ("referência", g.id)
        qc += [(name, k, *v) for k, v in info.items()]
if RUN != "run1":
    new = HERE / "reference_search_20261204"
    with open(new / "proposal.tsv") as fh:
        add = {r["accession"] for r in csv.DictReader(fh, delimiter="\t") if r["proposal"].startswith("incluir")}
    if RUN == "run2":
        add.add("OZ555990.1")  # registro de peixe; mantido só para reproduzir a run2 descartada
    for g in SeqIO.parse(new / "download" / "candidates.gb", "genbank"):
        if g.id in add:
            name = f"{label(g.annotations['organism'])}_{label(g.id.split('.')[0])}"
            assert name not in data, name
            data[name], info = extract(g)
            origin[name] = ("referência", g.id)
            qc += [(name, k, *v) for k, v in info.items()]
if RUN in ("run4", "run5") or RUN in SENS:
    extra = HERE / "reference_search_all_20261204"
    with open(extra / "proposal.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["proposal"] != "incluir":
                continue
            recs = list(SeqIO.parse(extra / r["file"], "genbank"))
            if r["source"] == "genbank":
                recs = [g for g in recs if g.id == r["accession"]]
            assert len(recs) == 1, r["accession"]
            name = f"{label(r['organism'])}_{label(r['accession'].split('.')[0])}"
            assert name not in data, name
            data[name], info = extract(recs[0])
            origin[name] = ("referência", r["accession"])
            qc += [(name, k, *v) for k, v in info.items()]
if "ranoides" in RUN:
    for g in SeqIO.parse(HERE / "sensitivity_20261208" / "download" / "ranoids.gb", "genbank"):
        name = f"{label(g.annotations['organism'])}_{label(g.id.split('.')[0])}"
        assert name not in data, name
        # Breviceps (rrnS) e Pyxicephalus (rrnS, rrnL, COX3, CYTB) têm cópias duplicadas: fica a primeira anotada
        seen, feats = set(), []
        for f in g.features:
            if f.type in ("CDS", "rRNA"):
                gene = gene_of(f)
                if gene in seen:
                    continue
                seen.add(gene)
            feats.append(f)
        g.features = feats
        data[name], info = extract(g)
        origin[name] = ("referência", g.id)
        qc += [(name, k, *v) for k, v in info.items()]
if "poda" in RUN:
    drop = [t for t, (_, acc) in origin.items() if acc in PODA]
    assert len(drop) == len(PODA) == 12, drop
    for t in drop:
        del data[t], origin[t]
    qc = [row for row in qc if row[0] in data]
assert len(data) == {"run1": 38, "run2": 56, "run3": 55, "run4": 92, "run5": 92,
                     "poda": 80, "ranoides": 106, "poda_ranoides": 94}[RUN], len(data)
taxa = list(data)

with open(OUT / "genes_qc.tsv", "w") as fh:
    fh.write("taxon\tgene\tcodons\tinternal_stops_masked\tX\n")
    for row in qc:
        fh.write("\t".join(map(str, row)) + "\n")


# --- alinhamento e filtragem ---------------------------------------------------------------------
def write_fasta(path, seqs):
    path.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))


def mafft(path):
    res = subprocess.run(MAFFT + [str(path)], capture_output=True, text=True, check=True)
    aln = path.with_suffix(".aln.fasta")
    aln.write_text(res.stdout)
    return aln, {r.id: str(r.seq).upper() for r in SeqIO.parse(aln, "fasta")}


def kept_columns(aln):
    res = subprocess.run([TRIMAL, "-in", str(aln), "-automated1", "-colnumbering"],
                         capture_output=True, text=True, check=True)
    # trimAl 1.2: o alinhamento filtrado seguido de uma linha com os índices (base 0) das colunas mantidas
    line = [x for x in res.stdout.splitlines() if x.strip()][-1]
    assert re.fullmatch(r"(#ColumnsMap\t)?\d+(, ?\d+)*,? ?", line), line[:80]
    cols = [int(x) for x in re.findall(r"\d+", line)]
    out = re.findall(r"^>", res.stdout, re.M)
    assert out and cols == sorted(set(cols)), aln
    return cols


nt, aa, raw_len = {}, {}, {}
for gene in PCG + RRNA:
    seqs = {t: data[t][gene] for t in taxa if gene in data[t]}
    if gene in PCG:
        prot = {t: str(Seq(s).translate(table=2)) for t, s in seqs.items()}
        write_fasta(GEN / f"{gene}.aa.fasta", prot)
        aln_path, aln = mafft(GEN / f"{gene}.aa.fasta")
        width = len(next(iter(aln.values())))
        cols = kept_columns(aln_path)
        codon = {}
        for t, s in aln.items():
            it = iter(range(0, len(seqs[t]), 3))
            codons = ["---" if c == "-" else seqs[t][(i := next(it)): i + 3] for c in s]
            assert next(it, None) is None, (gene, t)
            codon[t] = "".join(codons[c] for c in cols)
        nt[gene] = codon
        aa[gene] = {t: "".join(s[c] for c in cols) for t, s in aln.items()}
        raw_len[gene] = (width, len(cols), len(seqs))
    else:
        write_fasta(GEN / f"{gene}.nt.fasta", seqs)
        aln_path, aln = mafft(GEN / f"{gene}.nt.fasta")
        width = len(next(iter(aln.values())))
        cols = kept_columns(aln_path)
        nt[gene] = {t: "".join(s[c] for c in cols) for t, s in aln.items()}
        raw_len[gene] = (width, len(cols), len(seqs))
    write_fasta(GEN / f"{gene}.trimmed.nt.fasta", nt[gene])


# --- supermatrizes -------------------------------------------------------------------------------
def concat(name, blocks_by_gene, genes, codon_positions, drop=()):
    """drop: pares (táxon, gene) tratados como ausentes."""
    seqs = {t: [] for t in taxa}
    parts, start = [], 1
    for gene in genes:
        block = blocks_by_gene[gene]
        n = len(next(iter(block.values())))
        for t in taxa:
            s = None if (t, gene) in drop else block.get(t)
            seqs[t].append(s if s is not None else "-" * n)
        end = start + n - 1
        k = codon_positions  # posições por códon no bloco: 3, 2 (sem a terceira) ou 0 (por gene)
        if k and gene in PCG:
            parts += [f"  charset {gene}_pos{i + 1} = {start + i}-{end}\\{k};" for i in range(k)]
        else:
            parts.append(f"  charset {gene} = {start}-{end};")
        start = end + 1
    joined = {t: "".join(v) for t, v in seqs.items()}
    write_fasta(OUT / f"{name}.fasta", joined)
    (OUT / f"{name}.partitions.nex").write_text("#nexus\nbegin sets;\n" + "\n".join(parts) + "\nend;\n")
    return joined


m_nt = concat("nt", nt, PCG + RRNA, 3)
p283 = next(t for t in taxa if t.endswith("_283"))
concat("nt_no283ND6", nt, PCG + RRNA, 3, drop={(p283, "ND6")})
m_aa = concat("aa", aa, PCG, 0)
# sem a terceira posição dos códons (saturada); rRNAs inalterados
nt12 = {g: ({t: "".join(s[i: i + 2] for i in range(0, len(s), 3)) for t, s in b.items()}
            if g in PCG else b) for g, b in nt.items()}
concat("nt12", nt12, PCG + RRNA, 2)

with open(OUT / "matrix_qc.tsv", "w") as fh:
    fh.write("taxon\ttype\torigin\tnt_gap_or_ambiguous_pct\taa_gap_or_ambiguous_pct\tgenes_missing\n")
    for t in taxa:
        miss = ",".join(g for g in PCG + RRNA if g not in data[t])
        pct_nt = 100 * sum(c not in "ACGT" for c in m_nt[t]) / len(m_nt[t])
        pct_aa = 100 * sum(c in "-X" for c in m_aa[t]) / len(m_aa[t])
        fh.write(f"{t}\t{origin[t][0]}\t{origin[t][1]}\t{pct_nt:.2f}\t{pct_aa:.2f}\t{miss}\n")

# AT% dos PCGs sem stops e antes do trimAl; só A/C/G/T no denominador; genes ausentes ficam de fora
with open(OUT / "at_content.tsv", "w") as fh:
    fh.write("taxon\tat_pct_pcg\tacgt_bases\n")
    for t in taxa:
        s = "".join(data[t].get(g, "") for g in PCG)
        acgt = sum(s.count(b) for b in "ACGT")
        fh.write(f"{t}\t{100 * (s.count('A') + s.count('T')) / acgt:.2f}\t{acgt}\n")

print("gene\tcolunas_alinhadas\tmantidas\ttaxa")
for gene, (a, b, n) in raw_len.items():
    print(f"{gene}\t{a}\t{b}\t{n}")
print("nt:", len(next(iter(m_nt.values()))), "aa:", len(next(iter(m_aa.values()))))
