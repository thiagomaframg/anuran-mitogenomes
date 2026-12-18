"""283: dois registros parciais anotados (bloco A = C013; bloco B = contig SPAdes de 8.026 bp). Sequências inalteradas e
não concatenadas. tRNAs: MiTFi (score >= 30); CDS: ORF + tblastn (proteínas da 284); rRNAs: delimitados pelos tRNAs vizinhos.
Executar na raiz do mitogenome_pipeline: python curated_versions/283/build_283.py"""
import re, subprocess, sys
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

W = Path("curated_versions/283"); out = W / "anotacao"
if out.exists():
    sys.exit("anotacao/ já existe; não sobrescrevo")
out.mkdir()
seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse("mitocurator_runs/283_manual/two_blocks.fa", "fasta")}
AA = dict(zip("FVLIQMWANCYSDKGRHETP", "Phe Val Leu Ile Gln Met Trp Ala Asn Cys Tyr Ser Asp Lys Gly Arg His Glu Thr Pro".split()))
PROD = {"ND1": "NADH dehydrogenase subunit 1", "ND2": "NADH dehydrogenase subunit 2", "ND3": "NADH dehydrogenase subunit 3",
        "ND4": "NADH dehydrogenase subunit 4", "ND4L": "NADH dehydrogenase subunit 4L", "ND5": "NADH dehydrogenase subunit 5",
        "ND6": "NADH dehydrogenase subunit 6", "COX1": "cytochrome c oxidase subunit I", "COX2": "cytochrome c oxidase subunit II",
        "COX3": "cytochrome c oxidase subunit III", "ATP6": "ATP synthase F0 subunit 6", "ATP8": "ATP synthase F0 subunit 8", "CYTB": "cytochrome b"}
CDS = {"A": [("COX1", 4195, 5742, 1), ("ATP8", 6115, 6279, 1), ("ATP6", 6258, 6953, 1), ("COX3", 6953, 7736, 1),
             ("ND4L", 7988, 8290, 1), ("ND4", 8284, 9648, 1), ("ND5", 9812, 11614, 1), ("ND6", 11595, 12092, -1)],
       "B": [("ND1", 522, 1482, 1), ("ND2", 1688, 2722, 1), ("COX2", 3532, 4281, 1), ("ND3", 4558, 4897, 1), ("CYTB", 6804, 7952, 1)]}
RRNA = {"A": [("rrnS", "12S ribosomal RNA", 491, 1420), ("rrnL", "16S ribosomal RNA", 1490, 3089)], "B": []}
SRC = {"A": "C013", "B": "L8026"}
for k, name in SRC.items():
    s = seqs[name]; feats = []
    for line in (W / f"mitfi_{k}.txt").read_text().splitlines():
        if line.startswith(">"):
            p = line[1:].split("|")
            if float(p[3]) >= 30:
                aa = p[6]
                feats.append(("tRNA", f"trn{aa}", int(p[1]), int(p[2]), 1 if p[8].strip() == "plus" else -1,
                              {"product": [f"tRNA-{AA[aa[0]]}"]}))
    for g, prod, a, b in RRNA[k]:
        feats.append(("rRNA", g, a, b, 1, {"product": [prod], "note": ["boundaries inferred from flanking tRNAs"]}))
    for g, a, b, st in CDS[k]:
        q = s[a - 1:b] if st == 1 else str(Seq(s[a - 1:b]).reverse_complement())
        m = len(q) % 3; prot = str(Seq(q[:len(q) - m]).translate(table=2))
        quals = {"product": [PROD[g]], "codon_start": ["1"], "transl_table": ["2"]}
        ex, notes = [], []
        if q[:3] == "TTG":
            assert st == 1; ex.append(f"(pos:{a}..{a + 2},aa:Met)"); notes.append("TTG initiation codon")
        else:
            assert q[:3] in ("ATG", "ATA", "ATT", "ATC", "GTG"), (g, q[:3])
        if m:
            assert st == 1 and m == 1 and q[-1] == "T", (g, q[-3:])
            ex.append(f"(pos:{b},aa:TERM)"); notes.append("TAA stop codon is completed by the addition of 3' A residues to the mRNA")
        else:
            assert q[-3:] in ("TAA", "TAG", "AGA", "AGG"), (g, q[-3:]); prot = prot[:-1]
        assert "*" not in prot, g
        if ex: quals["transl_except"] = ex
        if notes: quals["note"] = notes
        quals["translation"] = ["M" + prot[1:]]
        feats.append(("CDS", g, a, b, st, quals))
    if k == "B":
        feats.append(("misc_feature", None, 6236, 6733, -1, {"note": ["second ND6-like open reading frame; function not determined"]}))

    rid = f"sample283{k}"
    rec = SeqRecord(Seq(s), id=rid, name=rid, description=f"Phyllodytes maculosus mitochondrion, genomic sequence, block {k}")
    rec.annotations.update(molecule_type="DNA", topology="linear", organism="Phyllodytes maculosus",
                           source="mitochondrion Phyllodytes maculosus", data_file_division="VRT", date="03-DEC-2026")
    rec.features.append(SeqFeature(FeatureLocation(0, len(s), strand=1), type="source",
                                   qualifiers={"organism": ["Phyllodytes maculosus"], "organelle": ["mitochondrion"], "mol_type": ["genomic DNA"]}))
    tbl = [f">Feature {rid}"]
    for typ, g, a, b, st, quals in sorted(feats, key=lambda f: (f[2], f[3])):
        loc = FeatureLocation(a - 1, b, strand=st)
        x, y = (a, b) if st == 1 else (b, a)
        if g:
            rec.features.append(SeqFeature(loc, type="gene", qualifiers={"gene": [g]}))
            tbl += [f"{x}\t{y}\tgene", f"\t\t\tgene\t{g}"]
            quals = {"gene": [g], **quals}
        rec.features.append(SeqFeature(loc, type=typ, qualifiers=quals))
        tbl.append(f"{x}\t{y}\t{typ}")
        tbl += [f"\t\t\t{q}\t{v}" for q, vals in quals.items() if q not in ("gene", "translation", "transl_table") for v in vals]
    base = f"283{k}_Phyllodytes_maculosus_block{k}"
    SeqIO.write(rec, out / f"{base}.gb", "genbank")
    (out / f"{base}.tbl").write_text("\n".join(tbl) + "\n")
    (out / f"{base}.fsa").write_text(f">{rid} [organism=Phyllodytes maculosus] [location=mitochondrion] [mgcode=2]\n{s}\n")
    r = subprocess.run(["/home/thiagomafra/bin/table2asn", "-i", f"{base}.fsa", "-f", f"{base}.tbl", "-o", f"{base}.sqn", "-V", "vb", "-Z"],
                       cwd=out, capture_output=True, text=True, timeout=300)
    (out / f"{base}.log").write_text(r.stdout + r.stderr)
    gbf = SeqIO.read(out / f"{base}.gbf", "genbank")
    tr = lambda x: {str(f.location): f.qualifiers.get("translation", [""])[0] for f in x.features if f.type == "CDS"}
    new = SeqIO.read(out / f"{base}.gb", "genbank")
    print(f"\nbloco {k} ({name}, {len(s)} bp): sequência igual à fonte {str(new.seq).upper() == s}; "
          f"CDS {sum(f.type == 'CDS' for f in new.features)}, tRNA {sum(f.type == 'tRNA' for f in new.features)}, rRNA {sum(f.type == 'rRNA' for f in new.features)}")
    print("  proteínas (aa):", " ".join(f"{f.qualifiers['gene'][0]}={len(f.qualifiers['translation'][0])}" for f in new.features if f.type == "CDS"))
    print(f"  table2asn exit {r.returncode}; recusados {(r.stdout + r.stderr).count('Qualifier had bad value')}; "
          f"traduções iguais {sum(v == tr(gbf).get(kk) for kk, v in tr(new).items())}/{len(tr(new))}")
    for line in (out / f"{base}.val").read_text().splitlines():
        print("  ", line[:220])
