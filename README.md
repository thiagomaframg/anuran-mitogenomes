# Anuran mitogenomes

Assembly and annotation of mitochondrial genomes from twelve anuran species in the Brazilian Atlantic Forest.

We recovered all **37 mitochondrial genes** in each species using Illumina short reads. In **five of the twelve species**, reads also spanned the junction between the original contig ends, supporting circularization. In *Chiasmocleis schubarti*, reads linked both sides of the control-region repeat, but the number of repeat copies remains undetermined. Repetitive non-coding regions accounted for much of the structural uncertainty in the other six assemblies.

[Mitogenomes](#downloads) · [Alignments and trees](#alignments-and-phylogenetic-trees) · [Figures](#figures) · [Analysis scripts](scripts/README.md)

**Manuscript in preparation**<br>
*Mitochondrial gene completeness and structural resolution in twelve Atlantic Forest anurans sequenced with short reads*

[Thiago Mafra Batista](https://orcid.org/0000-0002-0755-1206)<sup>1,†</sup>,
[Isley Karen Rezende Guimarães](https://orcid.org/0009-0005-5439-6973)<sup>2</sup>,
[Giovana Santana de Melo](https://orcid.org/0009-0006-2881-5860)<sup>2</sup>,
[Maria Cristina Borges de Brito](https://orcid.org/0009-0009-5231-4961)<sup>2</sup>,
[Caio Ambrósio Leal-Dutra](https://orcid.org/0000-0003-2059-5382)<sup>3</sup> and
[Luiz Norberto Weber](https://orcid.org/0000-0001-6639-1022)<sup>2,†</sup>

<sup>1</sup> Ministério da Ciência, Tecnologia e Inovação, Instituto Nacional da Mata Atlântica, Santa Teresa, ES, Brazil<br>
<sup>2</sup> Centro de Formação em Ciências Ambientais, Universidade Federal do Sul da Bahia, Porto Seguro, BA, Brazil<br>
<sup>3</sup> Laboratory of Molecular and Computational Biology of Fungi, Institute of Biological Sciences, Federal University of Minas Gerais, Belo Horizonte, MG, Brazil<br>
<sup>†</sup> [Corresponding authors](#contact)

## Gene organization

The eleven single-contig assemblies share the same gene order. In *Phyllodytes maculosus*, the 13 protein-coding genes, two rRNA genes and 22 tRNA genes are distributed across two contigs. Their relative order and linkage remain unresolved.

![Mitochondrial gene maps for twelve anurans, with separate rows for the two contigs of Phyllodytes maculosus](figures/gene-organization.png)

*Arrows show the direction of transcription. The maps align at the start of the 12S rRNA gene (rrnS). Block B of P. maculosus lacks rrnS and begins at its own first base. The asterisk marks a circular sequence with an undetermined number of repeat copies.*

## Specimens and assemblies

We sampled one individual per species at RPPN Estação Veracel in Porto Seguro, Bahia, Brazil. The Zoological Collection of the Universidade Federal do Sul da Bahia (UFSB) houses the vouchers.

### Downloads

Each FASTA file contains the sequence from its paired GenBank record. The two blocks of *Phyllodytes maculosus* are available separately.

| Species | Family | Voucher | Length (bp) | A+T (%) | Structure | Downloads |
|---|---|---:|---:|---:|---|---|
| *Sphaenorhynchus palustris* | Hylidae | 79 | 18,199 | 63.9 | Circular | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Sphaenorhynchus_palustris_079.fasta) · [GenBank](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Sphaenorhynchus_palustris_079.gb) |
| *Nyctimantis brunoi* | Hylidae | 230 | 17,624 | 60.2 | Partial, linear record | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Nyctimantis_brunoi_230.fasta) · [GenBank](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Nyctimantis_brunoi_230.gb) |
| *Trachycephalus mesophaeus* | Hylidae | 211 | 17,449 | 60.6 | Partial, linear record | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Trachycephalus_mesophaeus_211.fasta) · [GenBank](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Trachycephalus_mesophaeus_211.gb) |
| *Phyllodytes maculosus* (A) | Hylidae | 283 | 12,412 | 63.2 | Partial contig | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Phyllodytes_maculosus_283A.fasta) · [GenBank](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Phyllodytes_maculosus_283A.gb) |
| *Phyllodytes maculosus* (B) | Hylidae | 283 | 8,026 | 64.3 | Partial contig | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Phyllodytes_maculosus_283B.fasta) · [GenBank](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Phyllodytes_maculosus_283B.gb) |
| *Phyllodytes melanomystax* | Hylidae | 284 | 17,657 | 63.9 | Partial, linear record | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Phyllodytes_melanomystax_284.fasta) · [GenBank](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Phyllodytes_melanomystax_284.gb) |
| *Thoropa miliaris* | Cycloramphidae | 322 | 16,990 | 62.3 | Partial, linear record | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Thoropa_miliaris_322.fasta) · [GenBank](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Thoropa_miliaris_322.gb) |
| *Chiasmocleis gnoma* | Microhylidae | 269 | 16,908 | 59.7 | Circular | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Chiasmocleis_gnoma_269.fasta) · [GenBank](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Chiasmocleis_gnoma_269.gb) |
| *Chiasmocleis schubarti* | Microhylidae | 164 | 18,078 | 57.7 | Circular; repeat copy number undetermined | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Chiasmocleis_schubarti_164.fasta) · [GenBank](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Chiasmocleis_schubarti_164.gb) |
| *Chiasmocleis veracruz* | Microhylidae | 348 | 17,962 | 57.0 | Partial, linear record | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Chiasmocleis_veracruz_348.fasta) · [GenBank](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Chiasmocleis_veracruz_348.gb) |
| *Dasypops schirchi* | Microhylidae | 341 | 16,797 | 58.4 | Circular | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Dasypops_schirchi_341.fasta) · [GenBank](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Dasypops_schirchi_341.gb) |
| *Stereocyclops incrassatus* | Microhylidae | 342 | 16,818 | 56.8 | Circular | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Stereocyclops_incrassatus_342.fasta) · [GenBank](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Stereocyclops_incrassatus_342.gb) |
| *Stereocyclops histrio* | Microhylidae | 355 | 16,832 | 57.4 | Circular | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Stereocyclops_histrio_355.fasta) · [GenBank](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/mitogenomes/Stereocyclops_histrio_355.gb) |

Length and A+T content refer to the retained sequence in each row. Partial records are stored as linear files, which does not imply that the molecules are linear. For these records and *C. schubarti*, repeat copy number or missing sequence may affect estimates of genome size.

## Alignments and phylogenetic trees

The main analysis combines our 12 specimens with 80 GenBank records. **Figure 7** shows the maximum-likelihood tree inferred from 13 mitochondrial proteins under the mtZOA+C20+F+G model with the PMSF approximation. The partitioned protein analysis uses the same alignment.

| Analysis | Sites | Alignment | Tree | Partitions (NEXUS) |
|---|---:|---|---|---|
| 13 proteins, PMSF | 3,663 | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/aa.fasta) | [Newick](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/aa_pmsf_best.treefile) | Single mixture model |
| 13 proteins, partitioned | 3,663 | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/aa.fasta) | [Newick](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/aa_best.treefile) | [Input](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/aa.partitions.nex) · [Selected](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/aa.best_scheme.nex) |
| Codon positions 1 and 2 plus rRNAs | 9,813 | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/nt12.fasta) | [Newick](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/nt12_best.treefile) | [Input](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/nt12.partitions.nex) · [Selected](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/nt12.best_scheme.nex) |
| All codon positions plus rRNAs | 13,476 | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/nt.fasta) | [Newick](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/nt.treefile) | [Input](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/nt.partitions.nex) · [Selected](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/nt.best_scheme.nex) |
| All positions plus rRNAs, masking ND6 in voucher 283 | 13,476 | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/nt_no283ND6.fasta) | [Newick](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/nt_no283ND6.treefile) | [Input](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/nt_no283ND6.partitions.nex) · [Selected](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/nt_no283ND6.best_scheme.nex) |

The Newick files retain the original IQ-TREE branch lengths and SH-aLRT/UFBoot support values (%). The figures show the trees rooted on *Xenopus laevis*. In the last matrix, gaps replace the ND6 sequence of *Phyllodytes maculosus* (283), preserving the alignment length.

<details>
<summary>Individual gene alignments for the 92-taxon analysis</summary>

The first column of downloads contains the original MAFFT alignments. The second contains trimmed nucleotide alignments, with coding sequences aligned by codon. Individual gene files omit taxa missing that gene.

| Gene | MAFFT | Trimmed nucleotides |
|---|---|---|
| ND1 | [Protein FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ND1.aa.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ND1.trimmed.nt.fasta) |
| ND2 | [Protein FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ND2.aa.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ND2.trimmed.nt.fasta) |
| COX1 | [Protein FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/COX1.aa.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/COX1.trimmed.nt.fasta) |
| COX2 | [Protein FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/COX2.aa.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/COX2.trimmed.nt.fasta) |
| ATP8 | [Protein FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ATP8.aa.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ATP8.trimmed.nt.fasta) |
| ATP6 | [Protein FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ATP6.aa.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ATP6.trimmed.nt.fasta) |
| COX3 | [Protein FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/COX3.aa.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/COX3.trimmed.nt.fasta) |
| ND3 | [Protein FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ND3.aa.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ND3.trimmed.nt.fasta) |
| ND4L | [Protein FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ND4L.aa.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ND4L.trimmed.nt.fasta) |
| ND4 | [Protein FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ND4.aa.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ND4.trimmed.nt.fasta) |
| ND5 | [Protein FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ND5.aa.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ND5.trimmed.nt.fasta) |
| ND6 | [Protein FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ND6.aa.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/ND6.trimmed.nt.fasta) |
| CYTB | [Protein FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/CYTB.aa.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/CYTB.trimmed.nt.fasta) |
| rrnS | [Nucleotide FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/rrnS.nt.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/rrnS.trimmed.nt.fasta) |
| rrnL | [Nucleotide FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/rrnL.nt.aln.fasta) | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/run5/genes/rrnL.trimmed.nt.fasta) |

</details>

<details>
<summary>Additional analyses of taxon sampling (80, 94 and 106 terminals)</summary>

We tested how reference sampling affected the mitochondrial tree. Each dataset was aligned and trimmed independently. These analyses used the assemblies available on 8 December 2026, before the final revision of six records, and were not repeated.

**80 terminals** · We removed 12 references from the main dataset.

| Analysis | Sites | Alignment | Tree | Partitions (NEXUS) |
|---|---:|---|---|---|
| 13 proteins, PMSF | 3,671 | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda/aa.fasta) | [Newick](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda/aa_pmsf_best.treefile) | Single mixture model |
| 13 proteins, partitioned | 3,671 | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda/aa.fasta) | [Newick](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda/aa_best.treefile) | [Input](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda/aa.partitions.nex) · [Selected](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda/aa.best_scheme.nex) |
| Codon positions 1 and 2 plus rRNAs | 9,591 | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda/nt12.fasta) | [Newick](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda/nt12_best.treefile) | [Input](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda/nt12.partitions.nex) · [Selected](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda/nt12.best_scheme.nex) |

**94 terminals** · We removed the same 12 references and added 14 Ranoidea outside Microhylidae.

| Analysis | Sites | Alignment | Tree | Partitions (NEXUS) |
|---|---:|---|---|---|
| 13 proteins, PMSF | 3,609 | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda_ranoides/aa.fasta) | [Newick](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda_ranoides/aa_pmsf_best.treefile) | Single mixture model |
| 13 proteins, partitioned | 3,609 | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda_ranoides/aa.fasta) | [Newick](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda_ranoides/aa_best.treefile) | [Input](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda_ranoides/aa.partitions.nex) · [Selected](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda_ranoides/aa.best_scheme.nex) |
| Codon positions 1 and 2 plus rRNAs | 9,563 | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda_ranoides/nt12.fasta) | [Newick](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda_ranoides/nt12_best.treefile) | [Input](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda_ranoides/nt12.partitions.nex) · [Selected](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/poda_ranoides/nt12.best_scheme.nex) |

**106 terminals** · We added the 14 Ranoidea to the full dataset.

| Analysis | Sites | Alignment | Tree | Partitions (NEXUS) |
|---|---:|---|---|---|
| 13 proteins, PMSF | 3,685 | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/ranoides/aa.fasta) | [Newick](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/ranoides/aa_pmsf_best.treefile) | Single mixture model |
| 13 proteins, partitioned | 3,685 | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/ranoides/aa.fasta) | [Newick](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/ranoides/aa_best.treefile) | [Input](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/ranoides/aa.partitions.nex) · [Selected](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/ranoides/aa.best_scheme.nex) |
| Codon positions 1 and 2 plus rRNAs | 9,848 | [FASTA](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/ranoides/nt12.fasta) | [Newick](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/ranoides/nt12_best.treefile) | [Input](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/ranoides/nt12.partitions.nex) · [Selected](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/data/phylogeny/sensitivity_20261208/ranoides/nt12.best_scheme.nex) |

</details>

## Figures

[![Maximum-likelihood tree of 92 anurans based on 13 mitochondrial proteins](figures/phylogeny-pmsf.png)](figures/phylogeny-pmsf.png)

*Figure 7. Filled circles mark branches with SH-aLRT ≥ 80% and UFBoot ≥ 95%. The twelve specimens from this study appear in bold orange.*

### Main figures

| Figure | Description | Download |
|---|---|---|
| [1](figures/workflow.png) | Assembly, validation and annotation workflow | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/workflow.png) |
| [2](figures/circular-comparison.png) | Gene order and gene-by-gene identity across the six sequences represented as circular | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/circular-comparison.png) |
| [3](figures/gene-organization.png) | Mitochondrial gene order across the twelve species | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/gene-organization.png) |
| [4](figures/pairwise-identity.png) | Pairwise sequence identity among the twelve specimens | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/pairwise-identity.png) |
| [5](figures/base-composition.png) | A+T content, AT skew and GC skew by gene | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/base-composition.png) |
| [6](figures/gene-variability.png) | Nucleotide and amino acid variation within Microhylidae and Hylidae | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/gene-variability.png) |
| [7](figures/phylogeny-pmsf.png) | Maximum-likelihood tree of 92 anurans under the PMSF model | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/phylogeny-pmsf.png) |

### Supplementary figures

| Figure | Description | Download |
|---|---|---|
| [S1](figures/start-stop-codons.png) | Start and stop codons | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/start-stop-codons.png) |
| [S2](figures/codon-usage.png) | Relative synonymous codon usage | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/codon-usage.png) |
| [S3](figures/dnds.png) | Estimates of dN/dS by gene and maximum branch dS | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/dnds.png) |
| [S4](figures/phylogeny-nt12.png) | Tree from codon positions 1 and 2 plus rRNA genes | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/phylogeny-nt12.png) |
| [S5](figures/phylogeny-aa.png) | Tree from the partitioned amino acid alignment | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/phylogeny-aa.png) |
| [S6](figures/phylogeny-nt.png) | Tree from all codon positions plus rRNA genes | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/phylogeny-nt.png) |
| [S7](figures/map-079.png) | Circular map of *Sphaenorhynchus palustris* | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/map-079.png) |
| [S8](figures/map-269.png) | Circular map of *Chiasmocleis gnoma* | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/map-269.png) |
| [S9](figures/map-341.png) | Circular map of *Dasypops schirchi* | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/map-341.png) |
| [S10](figures/map-342.png) | Circular map of *Stereocyclops incrassatus* | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/map-342.png) |
| [S11](figures/map-355.png) | Circular map of *Stereocyclops histrio* | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/map-355.png) |
| [S12](figures/map-164.png) | Circular map of *Chiasmocleis schubarti* (repeat copy number undetermined; not a complete genome) | [PNG](https://github.com/thiagomaframg/anuran-mitogenomes/raw/refs/heads/main/figures/map-164.png) |

## Workflow

1. **Sequencing.** We generated 99,532,343 read pairs by low-coverage whole-genome sequencing on an Illumina NovaSeq X (2 × 150 bp).
2. **Assembly.** We compared assemblies from NOVOPlasty and GetOrganelle. We also used MitoFinder with MEGAHIT for *Nyctimantis brunoi* and targeted read recruitment with Bowtie2 followed by SPAdes for *Phyllodytes maculosus*. We reassembled the control region from the original reads in *C. schubarti*, *C. veracruz*, *N. brunoi*, *P. melanomystax* and *T. mesophaeus*.
3. **Junction validation.** We tested whether reads and read pairs supported joining the original contig ends. We then rotated the circular sequences to begin at *rrnS*. Testing the ends after rotation could mistake an internal adjacency for evidence of circularization.
4. **Annotation and curation.** We annotated genes with MitoFinder using the vertebrate mitochondrial code, checked tRNAs with MiTFi, ARWEN and tRNAscan-SE, and reviewed gene boundaries in Artemis against read alignments and homologous proteins.
5. **Phylogenetics.** We combined the twelve samples with 80 GenBank records, aligned the 13 mitochondrial proteins with MAFFT and trimmed the alignments with trimAl. The main maximum-likelihood analysis in IQ-TREE used 3,663 amino acid sites across 92 terminals.

## Data and code availability

The [analysis script guide](scripts/README.md) links each step to its source files, including sample-specific curation, junction validation, comparative analyses and figure generation. The scripts retain the original directory structure and some server-specific paths.

The [downloads](#downloads) include all 13 curated records. The [sequence manifest](curated_versions/CURRENT_VERSIONS.tsv) lists the file paths and SHA-256 checksums for the annotated GenBank files. Identifiers such as `sample079` are local to this study.

We plan to deposit the raw reads in the NCBI Sequence Read Archive and the annotated sequences in GenBank. Accession numbers are pending.

## Contact

- Thiago Mafra Batista (INMA) · [@thiagomaframg](https://github.com/thiagomaframg)
- Luiz Norberto Weber (UFSB) · [ORCID](https://orcid.org/0000-0001-6639-1022)
