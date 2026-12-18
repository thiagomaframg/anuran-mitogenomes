#!/usr/bin/env python3
"""Métricas comparativas das 12 amostras (283A e 283B reunidas). Só lê os GenBank e os alinhamentos.

Uso (conda mitocurator): python -I figures/comparative/analyze.py
Precisa antes de figures/phylogeny/build_matrices.py (alinhamentos por gene) e do nt12.treefile.
Saídas em figures/comparative/tables/ e codeml/.
"""
import csv
import hashlib
import io
import itertools
import re
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from Bio import Phylo, SeqIO
from Bio.Data import CodonTable
from Bio.Seq import Seq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PHY = ROOT / "figures/phylogeny/run1"
TAB = HERE / "tables"
TAB.mkdir(exist_ok=True)
CODEML = "/home/thiagomafra/bin/paml-4.10.10-linux-x86_64/bin/codeml"

PCG = "ND1 ND2 COX1 COX2 ATP8 ATP6 COX3 ND3 ND4L ND4 ND5 ND6 CYTB".split()
GENES = ["rrnS", "rrnL"] + PCG  # ordem mitocondrial a partir de rrnS
ORDER = "269 164 348 341 342 355 322 079 230 211 283 284".split()  # ordem da árvore nt12
FAMILY = {s: "Microhylidae" for s in "269 164 348 341 342 355".split()}
FAMILY.update({"322": "Cycloramphidae"}, **{s: "Hylidae" for s in "079 230 211 283 284".split()})
STOPS = {"TAA", "TAG", "AGA", "AGG"}
TABLE = CodonTable.unambiguous_dna_by_id[2]


def tsv(name, header, rows):
    with open(TAB / name, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


# --- sequências anotadas ------------------------------------------------------------------------
names, cds, starts_stops, rrna = {}, {}, [], {}
with open(ROOT / "curated_versions/CURRENT_VERSIONS.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        path = ROOT / r["current_file"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == r["sha256"], r["sample"]
        g = SeqIO.read(path, "genbank")
        s = r["sample"].rstrip("AB")
        names[s] = g.annotations["organism"]
        for f in g.features:
            if f.type not in ("CDS", "rRNA"):
                continue
            gene = f.qualifiers["gene"][0]
            seq = str(f.extract(g.seq)).upper()
            if f.type == "rRNA":
                rrna[s, gene] = seq
                continue
            assert f.qualifiers.get("codon_start", ["1"])[0] == "1"
            rest = len(seq) % 3
            if rest:
                stop, body = seq[-rest:] + "-" * (3 - rest), seq[:-rest]
                assert seq[-rest:] in ("T", "TA"), (s, gene)
            else:
                stop, body = seq[-3:], seq[:-3]
                assert stop in STOPS, (s, gene, stop)
            cds[s, gene] = body
            starts_stops.append((s, gene, seq[:3], stop))
assert sorted(names) == sorted(ORDER) and len(cds) == 12 * 13 and len(rrna) == 24
tsv("start_stop.tsv", ["sample", "gene", "start", "stop"], starts_stops)
tsv("samples.tsv", ["sample", "taxon", "family"], [(s, names[s], FAMILY[s]) for s in ORDER])


# --- alinhamentos (não filtrados), restritos às amostras ------------------------------------------
def read_aln(path):
    out = {}
    for r in SeqIO.parse(path, "fasta"):
        key = r.id.split("_")[-1]
        if key in ORDER:
            out[key] = str(r.seq).upper()
    assert len(out) == 12, path
    keep = [i for i in range(len(out[ORDER[0]])) if any(out[s][i] != "-" for s in ORDER)]
    return {s: "".join(v[i] for i in keep) for s, v in out.items()}


aln_nt, aln_aa = {}, {}
for gene in PCG:
    prot = read_aln(PHY / "genes" / f"{gene}.aa.aln.fasta")
    codon = {}
    for s in ORDER:
        seq = cds[s, gene]
        assert prot[s].replace("-", "") == str(Seq(seq).translate(table=2)), (s, gene)
        it = iter(range(0, len(seq), 3))
        codon[s] = "".join("---" if c == "-" else seq[(i := next(it)): i + 3] for c in prot[s])
    aln_aa[gene], aln_nt[gene] = prot, codon
for gene in ("rrnS", "rrnL"):
    aln_nt[gene] = read_aln(PHY / "genes" / f"{gene}.nt.aln.fasta")
    assert all(aln_nt[gene][s].replace("-", "") == rrna[s, gene] for s in ORDER), gene


def pdist(a, b, alphabet):
    """(diferenças, sítios comparados), com exclusão par a par de lacunas e ambiguidades."""
    pairs = [(x, y) for x, y in zip(a, b) if x in alphabet and y in alphabet]
    return sum(x != y for x, y in pairs), len(pairs)


NT, AA = set("ACGT"), set("ACDEFGHIKLMNPQRSTVWY")

# 1. identidade par a par
concat_nt = {s: "".join(aln_nt[g][s] for g in GENES) for s in ORDER}
concat_aa = {s: "".join(aln_aa[g][s] for g in PCG) for s in ORDER}
rows = []
for a, b in itertools.combinations(ORDER, 2):
    d1, n1 = pdist(concat_nt[a], concat_nt[b], NT)
    d2, n2 = pdist(concat_aa[a], concat_aa[b], AA)
    rows.append((a, b, f"{100 * (1 - d1 / n1):.2f}", n1, f"{100 * (1 - d2 / n2):.2f}", n2))
tsv("pairwise_identity.tsv", "sample_a sample_b nt_identity_pct nt_sites aa_identity_pct aa_sites".split(), rows)


# 2. variabilidade por gene e em janela deslizante, dentro de cada família
def mean_p(block, members, alphabet, lo=0, hi=None):
    values = []
    for a, b in itertools.combinations(members, 2):
        d, n = pdist(block[a][lo:hi], block[b][lo:hi], alphabet)
        if n:
            values.append(d / n)
    return sum(values) / len(values)


groups = {f: [s for s in ORDER if FAMILY[s] == f] for f in ("Microhylidae", "Hylidae")}
rows = []
for gene in GENES:
    for fam, members in groups.items():
        aa = f"{mean_p(aln_aa[gene], members, AA):.4f}" if gene in PCG else ""
        rows.append((gene, fam, len(members), f"{mean_p(aln_nt[gene], members, NT):.4f}", aa))
tsv("gene_variability.tsv", "gene family n_taxa mean_p_nt mean_p_aa".split(), rows)

WINDOW, STEP = 300, 30
total = len(concat_nt[ORDER[0]])
rows = []
for lo in range(0, total - WINDOW + 1, STEP):
    rows.append((lo + WINDOW // 2, *[f"{mean_p(concat_nt, m, NT, lo, lo + WINDOW):.4f}"
                                     for m in groups.values()]))
tsv("sliding_window.tsv", ["window_center", *groups], rows)
bounds, pos = [], 0
for gene in GENES:
    n = len(aln_nt[gene][ORDER[0]])
    bounds.append((gene, pos + 1, pos + n))
    pos += n
tsv("alignment_genes.tsv", ["gene", "start", "end"], bounds)


# 3. composição na fita codificante
def composition(seq):
    c = Counter(seq)
    a, t, g, cc = (c[x] for x in "ATGC")
    return (100 * (a + t) / (a + t + g + cc), (a - t) / (a + t), (g - cc) / (g + cc), a + t + g + cc)


rows = []
for s in ORDER:
    sets = [(g, rrna[s, g]) for g in ("rrnS", "rrnL")] + [(g, cds[s, g]) for g in PCG]
    allpcg = "".join(cds[s, g] for g in PCG)
    sets += [("13 PCGs", allpcg)] + [(f"PCG pos{i + 1}", allpcg[i::3]) for i in range(3)]
    for label, seq in sets:
        at, ats, gcs, n = composition(seq)
        rows.append((s, label, f"{at:.2f}", f"{ats:.4f}", f"{gcs:.4f}", n))
tsv("composition.tsv", "sample region at_pct at_skew gc_skew acgt_bases".split(), rows)

# 4. uso de códons (RSCU), código 2; Leu e Ser separados nas duas famílias de códons
family = {}
for codon, aa in sorted(TABLE.forward_table.items()):
    if aa == "L":
        aa = "L1" if codon.startswith("CT") else "L2"
    if aa == "S":
        aa = "S1" if codon.startswith("AG") else "S2"
    family.setdefault(aa, []).append(codon)
assert sum(map(len, family.values())) == 60
rows = []
for s in ORDER:
    count = Counter()
    for g in PCG:
        count.update(cds[s, g][i: i + 3] for i in range(0, len(cds[s, g]), 3))
    skipped = sum(v for k, v in count.items() if set(k) - NT)
    assert not any(count[k] for k in STOPS), s
    assert sum(count[k] for v in family.values() for k in v) + skipped == sum(count.values())
    for aa, codons in sorted(family.items()):
        tot = sum(count[k] for k in codons)
        for k in codons:
            rows.append((s, aa, k, count[k], f"{count[k] * len(codons) / tot:.4f}" if tot else ""))
tsv("rscu.tsv", "sample amino_acid codon count rscu".split(), rows)

# 5. dN/dS por gene: codeml M0 na topologia nt12 (um omega por gene e por conjunto de táxons)
sets = {"all12": ORDER, **groups}
base = Phylo.read(PHY / "nt12.treefile", "newick")


def pruned_newick(members):
    tree = Phylo.read(PHY / "nt12.treefile", "newick")
    for leaf in list(tree.get_terminals()):
        key = leaf.name.split("_")[-1]
        if key in members:
            leaf.name = "s" + key
        else:
            tree.prune(leaf)
    for c in tree.find_clades():
        c.branch_length = None
        c.confidence = None
        if c.clades:
            c.name = None
    # codeml pede árvore sem raiz (três ramos na base)
    while len(tree.root.clades) < 3:
        child = next(c for c in tree.root.clades if c.clades)
        i = tree.root.clades.index(child)
        tree.root.clades[i: i + 1] = child.clades
    buf = io.StringIO()
    Phylo.write(tree, buf, "newick", plain=True)
    text = buf.getvalue().strip()
    assert sorted(re.findall(r"s(\d{3})", text)) == sorted(members)
    return text


def run_codeml(job):
    label, gene, omega0 = job
    members = sets[label]
    d = HERE / "codeml" / label / f"{gene}_w{omega0}"
    d.mkdir(parents=True, exist_ok=True)
    block = {s: aln_nt[gene][s] for s in members}
    n = len(block[members[0]])
    keep = [i for i in range(0, n, 3) if any(block[s][i: i + 3] != "---" for s in members)]
    block = {s: "".join(block[s][i: i + 3] for i in keep) for s in members}
    (d / "aln.phy").write_text(f" {len(members)} {len(keep) * 3}\n"
                               + "".join(f"s{s}  {block[s]}\n" for s in members))
    (d / "tree.nwk").write_text(pruned_newick(members) + "\n")
    (d / "codeml.ctl").write_text(
        "seqfile = aln.phy\ntreefile = tree.nwk\noutfile = mlc\nnoisy = 0\nverbose = 0\nrunmode = 0\n"
        "seqtype = 1\nCodonFreq = 2\nclock = 0\nmodel = 0\nNSsites = 0\nicode = 1\n"
        f"fix_kappa = 0\nkappa = 2\nfix_omega = 0\nomega = {omega0}\ncleandata = 0\n")
    (d / "mlc").unlink(missing_ok=True)
    # este binário sai com código 1 mesmo quando termina bem: o critério é o resultado completo no mlc
    subprocess.run([CODEML, "codeml.ctl"], cwd=d, capture_output=True, input="\n", text=True)
    out = (d / "mlc").read_text()
    assert "tree length for dS:" in out and "omega (dN/dS)" in out, d

    def num(pattern):
        return float(re.search(pattern, out).group(1))

    # linhas da tabela por ramo: branch t N S dN/dS dN dS N*dN S*dS (interessa dS, 7a coluna)
    rows_ = [x.split() for x in out.splitlines() if re.match(r"[ \t]*\d+\.\.\d+[ \t]", x)]
    branches = [float(x[6]) for x in rows_ if len(x) == 9 and ".." not in x[1]]
    assert len(branches) == 2 * len(members) - 3, (d, len(branches))
    return (label, gene, omega0, len(keep), num(r"omega \(dN/dS\) =\s+([\d.]+)"),
            num(r"kappa \(ts/tv\) =\s+([\d.]+)"), num(r"lnL\(.*?\):\s+(-[\d.]+)"),
            num(r"tree length for dN:\s+([\d.]+)"), num(r"tree length for dS:\s+([\d.]+)"),
            max(branches))


jobs = [(label, gene, w) for label in sets for gene in PCG for w in (0.1, 1.0)]
with ThreadPoolExecutor(max_workers=24) as pool:
    results = list(pool.map(run_codeml, jobs))
tsv("dnds_runs.tsv", "set gene omega_start codons omega kappa lnL tree_dN tree_dS max_branch_dS".split(), results)
best = {}
for row in results:
    key = row[:2]
    if key not in best or row[6] > best[key][6]:
        best[key] = row
spread = []
for key in best:
    w = [r[4] for r in results if r[:2] == key]
    spread.append(max(w) - min(w))
tsv("dnds.tsv", "set gene omega_start codons omega kappa lnL tree_dN tree_dS max_branch_dS".split(),
    [best[(label, gene)] for label in sets for gene in PCG])
print("alinhamento concatenado:", total, "nt")
print("codeml:", len(results), "rodadas; maior diferença de omega entre os dois pontos de partida:", max(spread))
