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
| Comparative analyses | [Sequence composition and variation](../figures/comparative/analyze.py) and [estimates using the 92-terminal tree](../manuscript/20261204/scripts/comparative_run4.py) |
| Figures | [Mitogenome maps](../figures/draw_maps.py), [circular maps with read depth](../figures/draw_tracks.py), [gene order across species](../manuscript/20261203/scripts/make_figures.py), [phylogenetic trees](../figures/phylogeny/plot_tree.py) and [updated manuscript figures](../manuscript/20261204/scripts/make_figures.py) |
| Submission metadata | [Workbook preparation](../metadata/build_submission_sheet.py) |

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
