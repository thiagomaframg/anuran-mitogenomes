"""Cópias padronizadas para preparar a submissão: nomes de gene/produto, features gene, traduções e notas.
Coordenadas e sequência NÃO mudam. A identidade de cada tRNA vem do anticódon (MiTFi), não do nome antigo.
Entradas: PASTA/entradas.tsv (cópia de CURRENT_VERSIONS.tsv) e PASTA/mitfi/NNN.txt.
Executar na raiz do mitogenome_pipeline: python curated_versions/standardize_for_submission.py PASTA"""
import collections, csv, sys
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

CDS_PRODUCT = {
    "ND1": "NADH dehydrogenase subunit 1", "ND2": "NADH dehydrogenase subunit 2", "ND3": "NADH dehydrogenase subunit 3",
    "ND4": "NADH dehydrogenase subunit 4", "ND4L": "NADH dehydrogenase subunit 4L", "ND5": "NADH dehydrogenase subunit 5",
    "ND6": "NADH dehydrogenase subunit 6", "COX1": "cytochrome c oxidase subunit I", "COX2": "cytochrome c oxidase subunit II",
    "COX3": "cytochrome c oxidase subunit III", "ATP6": "ATP synthase F0 subunit 6", "ATP8": "ATP synthase F0 subunit 8",
    "CYTB": "cytochrome b"}
AA3 = dict(zip("FVLIQMWANCYSDKGRHETP", "Phe Val Leu Ile Gln Met Trp Ala Asn Cys Tyr Ser Asp Lys Gly Arg His Glu Thr Pro".split()))
TRNA_SET = sorted(["F", "V", "L1", "L2", "I", "Q", "M", "W", "A", "N", "C", "Y", "S1", "S2", "D", "K", "G", "R", "H", "E", "T", "P"])
STOPS = {"TAA", "TAG", "AGA", "AGG"}
STOP_NOTE = "TAA stop codon is completed by the addition of 3' A residues to the mRNA"
CIRCULAR = {"079", "341", "342", "355"}  # junção sustentada por reads (registro do projeto)

folder = Path(sys.argv[1])
species = {r[2].lstrip("0"): r[0] for r in csv.reader(open("metadata/sample_manifest.tsv"), delimiter="\t") if len(r) > 3}
trna_rows = ["sample\told_name\tnew_gene\tproduct\tanticodon\tstart\tend\tstrand\tmitfi_start\tmitfi_end\tmitfi_score"]
dropped = ["sample\tfeature\tremoved_note"]
problems = []

for row in csv.DictReader(open(folder / "entradas.tsv"), delimiter="\t"):
    n = row["sample"]
    rec = SeqIO.read(row["current_file"], "genbank")
    org = species[n.lstrip("0")]
    hits = []
    for line in (folder / "mitfi" / f"{n}.txt").read_text().splitlines():
        if line.startswith(">"):
            p = line[1:].split("|")
            hits.append(dict(a=int(p[1]), b=int(p[2]), score=float(p[3]), anti=p[5], aa=p[6], strand=1 if p[8] == "plus" else -1))

    loci = []  # (feature antiga, gene, qualificadores novos)
    rrnas = sorted((f for f in rec.features if f.type == "rRNA"), key=lambda f: len(f.location))
    assert len(rrnas) == 2, n
    rrna_name = {id(rrnas[0]): ("rrnS", "12S ribosomal RNA"), id(rrnas[1]): ("rrnL", "16S ribosomal RNA")}
    isotypes = []
    for f in rec.features:
        if f.type not in ("CDS", "tRNA", "rRNA"):
            continue
        a, b, strand = int(f.location.start) + 1, int(f.location.end), f.location.strand
        old = " / ".join(dict.fromkeys(f.qualifiers.get("gene", []) + f.qualifiers.get("product", [])))
        for note in f.qualifiers.get("note", []):
            if "stop codon is completed" not in note:
                dropped.append(f"{n}\t{f.type} {old} {a}..{b}\t{' '.join(note.split())}")
        if f.type == "rRNA":
            gene, product = rrna_name[id(f)]
            old_l = old.lower()
            assert not old or (("rrns" in old_l or "12s" in old_l) == (gene == "rrnS")), (n, old, gene)
            quals = {"gene": [gene], "product": [product]}
        elif f.type == "tRNA":
            ov = [(min(b, h["b"]) - max(a, h["a"]) + 1, h) for h in hits if h["strand"] == strand]
            ov = [(o, h) for o, h in ov if o >= 0.8 * (b - a + 1)]
            if not ov:
                problems.append(f"{n}: tRNA {old} {a}..{b} sem correspondência no MiTFi")
                continue
            h = max(ov, key=lambda t: (t[0], t[1]["score"]))[1]
            aa = h["aa"]
            if f"tRNA-{AA3[aa[0]]}".lower() not in old.lower() and f"trn{aa[0]}".lower() not in old.lower():
                problems.append(f"{n}: tRNA {old} {a}..{b} é {aa} ({h['anti']}) segundo o MiTFi")
            isotypes.append(aa)
            gene, product = f"trn{aa}", f"tRNA-{AA3[aa[0]]}"
            quals = {"gene": [gene], "product": [product]}
            trna_rows.append(f"{n}\t{old}\t{gene}\t{product}\t{h['anti']}\t{a}\t{b}\t{'+' if strand == 1 else '-'}\t{h['a']}\t{h['b']}\t{h['score']}")
        else:
            gene = f.qualifiers["gene"][0]
            seq = f.extract(rec.seq).upper()
            m = len(seq) % 3
            protein = str(seq[: len(seq) - m].translate(table=2))
            quals = {"gene": [gene], "product": [CDS_PRODUCT[gene]], "codon_start": ["1"], "transl_table": ["2"]}
            excepts, notes = [], []
            if str(seq[:3]) == "TTG":
                pos = f"{a}..{a + 2}" if strand == 1 else f"complement({b - 2}..{b})"
                excepts.append(f"(pos:{pos},aa:Met)")
                notes.append("TTG initiation codon")
            else:
                assert str(seq[:3]) in ("ATG", "GTG", "ATT", "ATC", "ATA"), (n, gene, seq[:3])
            if m:
                assert str(seq[-m:]) == "TAA"[:m], (n, gene, seq[-m:])
                if strand == 1:
                    pos = f"{b}" if m == 1 else f"{b - 1}..{b}"
                else:
                    pos = f"complement({a})" if m == 1 else f"complement({a}..{a + 1})"
                excepts.append(f"(pos:{pos},aa:TERM)")
                notes.append(STOP_NOTE)
            else:
                assert str(seq[-3:]) in STOPS, (n, gene, seq[-3:])
                protein = protein[:-1]
            assert "*" not in protein, (n, gene)
            if excepts:
                quals["transl_except"] = excepts
            if notes:
                quals["note"] = notes
            quals["translation"] = ["M" + protein[1:]]
        loci.append((f, gene, quals))

    if sorted(isotypes) != TRNA_SET:
        c, e = collections.Counter(isotypes), collections.Counter(TRNA_SET)
        problems.append(f"{n}: conjunto de tRNAs difere do esperado; faltam {list((e - c).elements())}, sobram {list((c - e).elements())}")
    assert sorted(g for f, g, _ in loci if f.type == "CDS") == sorted(CDS_PRODUCT), n

    new = SeqRecord(rec.seq, id=f"sample{n}", name=f"sample{n}", description=f"{org} mitochondrion, genomic sequence")
    new.annotations.update(molecule_type="DNA", topology="circular" if n in CIRCULAR else "linear", organism=org,
                           source=f"mitochondrion {org}", data_file_division="VRT", date="03-DEC-2026")
    new.features.append(SeqFeature(FeatureLocation(0, len(rec.seq), strand=1), type="source",
                                   qualifiers={"organism": [org], "organelle": ["mitochondrion"], "mol_type": ["genomic DNA"]}))
    tbl = [f">Feature sample{n}"]
    for f, gene, quals in sorted(loci, key=lambda t: (int(t[0].location.start), int(t[0].location.end))):
        new.features.append(SeqFeature(f.location, type="gene", qualifiers={"gene": [gene]}))
        new.features.append(SeqFeature(f.location, type=f.type, qualifiers=quals))
        a, b = int(f.location.start) + 1, int(f.location.end)
        if f.location.strand == -1:
            a, b = b, a
        tbl += [f"{a}\t{b}\tgene", f"\t\t\tgene\t{gene}", f"{a}\t{b}\t{f.type}"]
        for k, values in quals.items():
            if k not in ("gene", "translation", "transl_table"):
                tbl += [f"\t\t\t{k}\t{v}" for v in values]
    base = f"{n}_{org.replace(' ', '_')}_std"
    if (folder / f"{base}.gb").exists():
        sys.exit(f"{base}.gb já existe; não sobrescrevo")
    SeqIO.write(new, folder / f"{base}.gb", "genbank")
    topo = " [topology=circular]" if n in CIRCULAR else ""
    (folder / f"{base}.fsa").write_text(f">sample{n} [organism={org}] [location=mitochondrion] [mgcode=2]{topo}\n{rec.seq}\n")
    (folder / f"{base}.tbl").write_text("\n".join(tbl) + "\n")
    print(n, org, "| loci:", len(loci), "| tRNAs:", len(isotypes))

(folder / "trna_identidade.tsv").write_text("\n".join(trna_rows) + "\n")
(folder / "notas_removidas.tsv").write_text("\n".join(dropped) + "\n")
(folder / "pendencias.txt").write_text("\n".join(problems) + ("\n" if problems else ""))
print("\nPendências:", len(problems))
print("\n".join(problems))
