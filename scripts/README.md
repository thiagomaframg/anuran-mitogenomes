# Analysis scripts

The scripts document the analysis of twelve Atlantic Forest anurans. Numbers in filenames refer to the [voucher codes](../README.md#specimens-and-assemblies). For example, `79` and `079` both identify *Sphaenorhynchus palustris*. The two contigs of *Phyllodytes maculosus* share code `283`.

## Guide to the analyses

| Step | Source files |
|---|---|
| Read quality and sequencing statistics | [Quality control](qc_co784.py), [summary](summarize_co784_qc.py) and [read statistics](build_raw_read_statistics.py) |
| Assembly and comparison of candidates | [Initial assemblies](run_co784_pipeline.py), [filtered reads](run_co784_filtered_pipeline.py), [GetOrganelle](run_co784_getorganelle.py) and [parameter optimization](run_co784_optimization.py) |
| Read support and circularization | [Read validation](run_co784_read_validation.py), [terminal junction tests](run_standardized_end_start_test.py) and [junction checks for voucher 269](../figures/rotation_check/269_junction_test/) |
| Sample-specific analyses | [Diagnostic and rescue scripts](../working/), including [gene recovery](../working/283_missing_gene_rescue/) and [repeat analysis](../working/283_repeat_origin/) for voucher 283 |
| Annotation and curation | [tRNA checks](run_targeted_trnascan.py), [gene boundary review](../boundary_curator/), [curation revisions](../curated_versions/) and [record validation](../curated_versions/validate_standardized.py) |
| Marker comparisons | BLAST searches for [12S](rrnS_core_nt_blast_audit.py) and [16S](rrnL_core_nt_blast_audit.py) rRNA genes |
| Phylogenetics | [Reference selection](../figures/phylogeny/reference_search_all_20261204/), [alignment matrices](../figures/phylogeny/build_matrices.py), [92-terminal IQ-TREE analysis](../figures/phylogeny/run_run5.sh) and [sensitivity analyses](../figures/phylogeny/sensitivity_20261208/) |
| Comparative analyses | [Sequence composition and variation](../figures/comparative/analyze.py) and [estimates using the 92-terminal tree](../manuscript/20261224/scripts/comparative_run5.py) |
| Figures | [Manuscript figures](../manuscript/20261224/scripts/make_figures.py) and the scripts listed under [Manuscript figures](#manuscript-figures) |
| Submission metadata | [Workbook preparation](../metadata/build_submission_sheet.py) |

## Manuscript figures

[make_figures.py](../manuscript/20261224/scripts/make_figures.py) produces every figure except Figure 1. It calls the plotting scripts below and saves the images under the manuscript figure numbers.

| Figure | Plotting script | Input |
|---|---|---|
| 1 | [fig1_workflow.py](../manuscript/20261224/scripts/fig1_workflow.py) | None |
| 2 | [draw_concentric.py](../figures/circos_20261224/draw_concentric.py), which imports [draw_circos.py](../figures/circos_20261224/draw_circos.py) | GenBank records, read depth, pairwise identity and gene alignments of the twelve species from [build_matrices.py](../figures/phylogeny/build_matrices.py) |
| 3 | [make_figures.py](../manuscript/20261224/scripts/make_figures.py) and [draw_maps.py](../figures/draw_maps.py) | GenBank records |
| 4–6 and S1–S3 | [plot.py](../figures/comparative/plot.py) | Tables from [comparative_run5.py](../manuscript/20261224/scripts/comparative_run5.py) |
| 7 and S4–S6 | [plot_tree.py](../figures/phylogeny/plot_tree.py) | Matrices from [build_matrices.py](../figures/phylogeny/build_matrices.py) and trees from [run_run5.sh](../figures/phylogeny/run_run5.sh), plus the reference tables |
| S7–S12 | [draw_tracks.py](../figures/draw_tracks.py) | GenBank records and read depth from [coverage.py](../figures/coverage.py) |

[cvd.py](../figures/circos_20261224/cvd.py) checks the gene palette under simulated colour vision deficiency. With the inputs in place, run from the repository root

```bash
python manuscript/20261224/scripts/fig1_workflow.py
python manuscript/20261224/scripts/make_figures.py
```

The repository does not include some inputs that these scripts read: read depth, comparative tables, the twelve-species gene alignments, reference tables and the full IQ-TREE output. The scripts under `manuscript/20261203` and `manuscript/20261204` produced earlier versions of the figures.

## Reusing the scripts

The repository follows the original `mitogenome_pipeline` directory layout. Several scripts resolve paths relative to their own location. Others use absolute paths to Conda environments, reference databases, sequencing reads and intermediate files. Review these paths and output locations before running a script. Some curation scripts write revised sequence records and depend on a specific earlier version.

The archive includes exploratory analyses and earlier candidates. Use the [assembly table](../README.md#specimens-and-assemblies) for the selected records. For example, the later [junction analysis for voucher 269](../figures/rotation_check/269_junction_test/validate_269.py) documents the evidence for treating *Chiasmocleis gnoma* as circular.

Raw reads, intermediate assemblies, alignment files and local databases are external inputs. Obtain third-party software separately, including NOVOPlasty and its `filter_reads.pl` utility. The study used MitoCurator revision `2e58a00` for candidate gene boundaries. The [boundary_curator](../boundary_curator/) directory contains the project's own boundary review code.

## Boundary review tests

From the repository root, in a Python environment with the [boundary review dependencies](../boundary_curator/requirements.txt) installed, run

```bash
python -m unittest discover -s tests
```

These tests cover the boundary review code. The full analysis requires the study data and external tools described above.
