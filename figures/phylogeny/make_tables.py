#!/usr/bin/env python3
"""Tabelas de inclusão (amostra x gene) e de referências para a filogenia. Só lê os GenBank.

Uso: python -I figures/phylogeny/make_tables.py   (ambiente conda mitocurator)
Saídas, nesta pasta: inclusion_table.tsv, reference_table.tsv
"""
import csv
import hashlib
from pathlib import Path
from Bio import SeqIO

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PCG = "ND1 ND2 COX1 COX2 ATP8 ATP6 COX3 ND3 ND4L ND4 ND5 ND6 CYTB".split()
GENES = PCG + ["rrnS", "rrnL"]

# Ressalvas registradas (PROJECT_STATE.md, checkpoint 2026-12-03, e curated_versions/283/README.md).
NOTES = {
    ("164", "ND1"): "posição 4431 mista",
    ("283", "COX2"): "revisão manual pendente; 249 aa anotados, alternativa de 228 aa",
    ("283", "ND6"): "revisão manual pendente",
    ("283", "rrnS"): "limites inferidos pelos tRNAs vizinhos",
    ("283", "rrnL"): "limites inferidos pelos tRNAs vizinhos; posição 2289 do bloco A mista",
    ("284", "COX1"): "término anotado AGA; alternativa com stop T (514 aa)",
    ("322", "ND6"): "início alternativo, a revisar",
    ("322", "CYTB"): "385 aa",
    ("348", "CYTB"): "385 aa",
    ("348", "ND5"): "posição 13931 mista (região anotada em ND5 e ND6)",
    ("348", "ND6"): "posição 13931 mista (região anotada em ND5 e ND6)",
    ("269", "CYTB"): "posição 14998: correção R>A apoiada por reads",
}


def name_of(f):
    return f.qualifiers.get("gene", f.qualifiers.get("product", ["?"]))[0]


rows, cells = {}, {}
with open(ROOT / "curated_versions/CURRENT_VERSIONS.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        path = ROOT / r["current_file"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == r["sha256"], r["sample"]
        g = SeqIO.read(path, "genbank")
        sample = r["sample"].rstrip("AB")  # 283A e 283B: um táxon na matriz, genes separados
        rows[sample] = g.annotations["organism"]
        for f in g.features:
            if f.type not in ("CDS", "rRNA"):
                continue
            gene = name_of(f)
            assert gene in GENES and (sample, gene) not in cells, (sample, gene)
            seq = str(f.extract(g.seq)).upper()
            block = r["sample"][-1] if r["sample"][-1] in "AB" else ""
            cells[sample, gene] = (len(seq), sum(c not in "ACGT" for c in seq), block)

with open(HERE / "inclusion_table.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow("sample taxon_manifest gene block length_nt ambiguous_nt proposal note".split())
    for s in sorted(rows):
        for gene in GENES:
            n, amb, block = cells[s, gene]
            notes = [NOTES[s, gene]] if (s, gene) in NOTES else []
            if amb:
                notes.append(f"{amb} base(s) ambígua(s), tratadas como dado ausente")
            proposal = "incluir com ressalva" if notes else "incluir"
            w.writerow([s, rows[s], gene, block, n, amb, proposal, "; ".join(notes)])

# Papel proposto para cada referência candidata (reference_candidates.gb).
ROLE = {}
for acc in ("NC_045110.1 NC_006405.1 MG020774.1 MG020775.1 JX564865.1 MW305220.1 "
            "MW305227.1 MW305221.1").split():
    ROLE[acc] = ("incluir", "Microhylidae")
for acc in ("NC_041426.1 NC_036493.1 MT358316.1 OP572192.1 OP572174.1 OP572176.1 "
            "OP572169.1 NC_067554.1 OR398489.1").split():
    ROLE[acc] = ("incluir", "Hylidae (classificação do NCBI)")
for acc in "KT221614.1 PQ484183.1 MH070028.1 JX564880.1 NC_066225.1".split():
    ROLE[acc] = ("incluir", "outros Hyloidea (contexto para Thoropa)")
ROLE["NC_061370.1"] = ("incluir", "Ranoidea fora de Microhylidae")
for acc in "NC_051953.1 NC_057468.1 NC_001573.1".split():
    ROLE[acc] = ("incluir", "grupo externo (não Neobatrachia)")
ROLE["MG020773.1"] = ("excluir", "10080 bases ambíguas; só 6 CDS")
for acc in "OR416187.1 OR416198.1 OR416192.1".split():
    ROLE[acc] = ("excluir", "UNVERIFIED no GenBank e sem anotação")

with open(HERE / "reference_table.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(("accession organism ncbi_families length_nt n_pcg missing_pcg n_rrna ambiguous_nt "
                "pcg_internal_stop_or_X proposal group_or_reason").split())
    seen = set()
    for g in SeqIO.parse(HERE / "reference_candidates.gb", "genbank"):
        seen.add(g.id)
        cds = [f for f in g.features if f.type == "CDS"]
        bad = []
        for f in cds:
            s = f.extract(g.seq)[int(f.qualifiers.get("codon_start", [1])[0]) - 1:]
            p = str(s[: len(s) // 3 * 3].translate(table=2))
            if "*" in p[:-1] or "X" in p:
                bad.append(name_of(f))
        # nomes de genes variam entre registros; normaliza só para listar o que falta
        alias = {"COI": "COX1", "COII": "COX2", "COIII": "COX3", "COB": "CYTB", "CYT B": "CYTB",
                 "ATPASE6": "ATP6", "ATPASE8": "ATP8", "NAD4L": "ND4L"}
        have = set()
        for f in cds:
            n = name_of(f).upper().replace("NAD", "ND")
            have.add(alias.get(n, n))
        missing = sorted(set(PCG) - have) if len(cds) < 13 else []
        w.writerow([g.id, g.annotations["organism"],
                    ",".join(x for x in g.annotations["taxonomy"] if x.endswith("idae")),
                    len(g), len(cds), ",".join(missing),
                    sum(f.type == "rRNA" for f in g.features),
                    sum(c not in "ACGT" for c in str(g.seq).upper()), ",".join(bad), *ROLE[g.id]])
    assert seen == set(ROLE), seen ^ set(ROLE)
