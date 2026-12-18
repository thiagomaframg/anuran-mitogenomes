# Anuran mitogenomes

Assembly and annotation of mitochondrial genomes from twelve anuran species in the Brazilian Atlantic Forest.

We recovered all **37 mitochondrial genes** in each species using Illumina short reads. In **five of the twelve species**, reads also spanned the junction between the original contig ends, supporting circularization. Repetitive non-coding regions accounted for much of the structural uncertainty in the other seven assemblies.

**Manuscript in preparation**<br>
*Mitochondrial gene completeness and structural resolution in twelve Atlantic Forest anurans sequenced with short reads*

[Thiago Mafra Batista](https://orcid.org/0000-0002-0755-1206)<sup>1,†</sup>,
[Isley Karen Rezende Guimarães](https://orcid.org/0009-0005-5439-6973)<sup>2</sup>,
[Giovana Santana de Melo](https://orcid.org/0009-0006-2881-5860)<sup>2</sup>,
[Maria Cristina Borges de Brito](https://orcid.org/0009-0009-5231-4961)<sup>2</sup> and
[Luiz Norberto Weber](https://orcid.org/0000-0001-6639-1022)<sup>2,†</sup>

<sup>1</sup> Ministério da Ciência, Tecnologia e Inovação, Instituto Nacional da Mata Atlântica, Santa Teresa, ES, Brazil<br>
<sup>2</sup> Centro de Formação em Ciências Ambientais, Universidade Federal do Sul da Bahia, Porto Seguro, BA, Brazil<br>
<sup>†</sup> [Corresponding authors](#contact)

## Gene organization

The eleven single-contig assemblies share the same gene order. In *Phyllodytes maculosus*, the 13 protein-coding genes, two rRNA genes and 22 tRNA genes are distributed across two contigs. Their relative order and linkage remain unresolved.

![Mitochondrial gene maps for twelve anurans, with separate rows for the two contigs of Phyllodytes maculosus](figures/gene-organization.png)

*Arrows show the direction of transcription. The maps align at the start of the 12S rRNA gene (rrnS). Block B of P. maculosus lacks rrnS and begins at its own first base.*

## Specimens and assemblies

We sampled one individual per species at RPPN Estação Veracel in Porto Seguro, Bahia, Brazil. The Zoological Collection of the Universidade Federal do Sul da Bahia (UFSB) houses the vouchers.

| Species | Family | Voucher | Length (bp) | A+T (%) | Structure |
|---|---|---:|---:|---:|---|
| *Sphaenorhynchus palustris* | Hylidae | 79 | 18,199 | 63.9 | Circular |
| *Nyctimantis brunoi* | Hylidae | 230 | 16,397 | 60.1 | Unresolved |
| *Trachycephalus mesophaeus* | Hylidae | 211 | 15,953 | 60.3 | Unresolved |
| *Phyllodytes maculosus* (A) | Hylidae | 283 | 22,006 | 61.3 | Unresolved |
| *Phyllodytes maculosus* (B) | Hylidae | 283 | 8,026 | 64.3 | Unresolved |
| *Phyllodytes melanomystax* | Hylidae | 284 | 22,008 | 65.4 | Unresolved |
| *Thoropa miliaris* | Cycloramphidae | 322 | 16,990 | 62.3 | Unresolved |
| *Chiasmocleis gnoma* | Microhylidae | 269 | 16,908 | 59.7 | Circular |
| *Chiasmocleis schubarti* | Microhylidae | 164 | 22,011 | 62.2 | Unresolved |
| *Chiasmocleis veracruz* | Microhylidae | 348 | 15,860 | 56.6 | Unresolved |
| *Dasypops schirchi* | Microhylidae | 341 | 16,797 | 58.4 | Circular |
| *Stereocyclops incrassatus* | Microhylidae | 342 | 16,818 | 56.8 | Circular |
| *Stereocyclops histrio* | Microhylidae | 355 | 16,832 | 57.4 | Circular |

Length and A+T content refer to the retained sequence in each row. For unresolved assemblies, repeat copy number or missing sequence may affect estimates of genome size.

## Workflow

1. **Sequencing.** We generated 99,532,343 read pairs by low-coverage whole-genome sequencing on an Illumina NovaSeq X (2 × 150 bp).
2. **Assembly.** We compared assemblies from NOVOPlasty and GetOrganelle. We also used MitoFinder with MEGAHIT for *Nyctimantis brunoi* and targeted read recruitment with Bowtie2 followed by SPAdes for *Phyllodytes maculosus*.
3. **Junction validation.** We tested whether reads and read pairs supported joining the original contig ends. We then rotated the five supported circular assemblies to begin at *rrnS*. Testing the ends after rotation could mistake an internal adjacency for evidence of circularization.
4. **Annotation and curation.** We annotated genes with MitoFinder using the vertebrate mitochondrial code, checked tRNAs with MiTFi, ARWEN and tRNAscan-SE, and reviewed gene boundaries in Artemis against read alignments and homologous proteins.
5. **Phylogenetics.** We combined the twelve samples with 80 GenBank records, aligned the 13 mitochondrial proteins with MAFFT and trimmed the alignments with trimAl. The main maximum-likelihood analysis in IQ-TREE used 3,663 amino acid sites across 92 terminals.

## Data and code availability

The [analysis script guide](scripts/README.md) links each step to its source files, including sample-specific curation, junction validation, comparative analyses and figure generation. The scripts retain the original directory structure and some server-specific paths.

We plan to deposit the raw reads in the NCBI Sequence Read Archive and the annotated sequences in GenBank. Accession numbers are pending. Alignments and tree files are available from the corresponding authors on request.

## Contact

- Thiago Mafra Batista (INMA) · [@thiagomaframg](https://github.com/thiagomaframg)
- Luiz Norberto Weber (UFSB) · [ORCID](https://orcid.org/0000-0001-6639-1022)
