# ATF4 and collective border cell migration in *Drosophila*

Analysis code for *Regulation of Drosophila border cell collective migration by the integrated stress response transcription factor ATF4*.

## Data availability and inputs

This repository contains the analysis scripts only. The public accessions below provide the original sequencing datasets. The scripts start from processed inputs supplied separately. Raw imaging data and metadata are available from the corresponding author upon request.

Create the local directories for the analyses you plan to run, or pass the input paths directly. Git ignores the local `data/` and `results/` directories.

| Input | Default local path | Required files |
|---|---|---|
| Bulk | `data/bulk/` | `salmon.merged.gene_tpm.tsv` and `salmon.merged.gene_counts.tsv` |
| Atlas | `data/single_cell/` | `FINAL_jevitt_with_BCCC_and_ATF4_signature.rds` |
| Fixed | `data/fixed/` | One Fiji measurement CSV per image, grouped by replicate and condition |
| Live | `data/live/` | One TrackMate spot CSV per movie, grouped by condition |

**Bulk RNA-seq.** Reads are available under [BioProject PRJNA1021332](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1021332). The study used nf-core/rnaseq 3.24.0 with STAR–Salmon, BDGP6.54 and the eGFP coding sequence. Both merged tables require `gene_id`, `gene_name`, `Pre_rep2`, `Pre_rep3`, `Mid_rep1`, `Mid_rep2`, `Mid_rep3`, `End_rep1`, `End_rep2` and `End_rep3`. The script selects those eight libraries, excludes eGFP, weights the three stage means equally and uses integer counts for the DESeq2 likelihood ratio test.

**Single-cell RNA-seq.** The [Jevitt et al. ovary atlas, GSE146040](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146040), provides the original data. The analysis requires the study’s annotated Seurat object with RNA counts, log-normalized expression, the published UMAP and metadata fields `ClusterID`, `ClusterName` and `bc_cc_status`. For exact replication, request the annotated RDS or the cell-by-cell assignments from the authors. The script reads the existing cluster 23 split into 57 border and 14 centripetal cells. The latter are included in the 6,996 other ovarian cells. Figure 1i uses 5,834 cells across 11 developmental groups.

**Fixed images.** Under each replicate directory, use `Control/`, `ATF4_RNAi/` and `ATF4_OE/` subdirectories. The study analyzed 248 images from three replicates. Orient migration to the right and export the cluster outline and clone centers from Fiji with `Area`, `X`, `Y`, `BX` and `Width`. The script trims 3% of the width plus 0.5 coordinate units from each end, clips the normalized position to ±1 and defines zones at ±0.33.

**Live imaging.** Use `hs_flp_mCherry/`, `hs_flp_ATF4_RNAi/` and `hs_flp_ATF4_OE/` subdirectories. After affine HyperStackReg drift correction and manual tracking in Fiji, export uniquely named TrackMate spot CSVs with `TRACK_ID`, `FRAME`, `POSITION_X`, `POSITION_Y`, `RADIUS` and `POSITION_T`. The study used µm for coordinates and seconds for timestamps. The script records units and orientation in `qc_per_movie.csv`. Control, RNAi and overexpression contributed 17, 13 and 19 movies with 21, 17 and 28 tracks, respectively.

## Running the analyses

Run the commands from the repository root. Each workflow writes to its own directory under `results/`. The RNA analyses run independently. For Figure 6d, run the tracking analysis first.

### Fixed and live imaging

Use Python 3.12. Use `--data-dir` and `--out` to override the input and output directories. If using a custom live output directory, pass its `summary_per_movie.csv` to `figure6d.py` with `--movies`.

```bash
python -m pip install -r requirements.txt
python scripts/fixed_clones.py
python scripts/live_clones.py
python scripts/figure6d.py
```

### Bulk and single-cell RNA sequencing

The analysis uses R 4.3.2 with Cairo graphics and Seurat v5. Install `circlize`, `dplyr`, `ggplot2`, `ggpubr`, `ggrepel`, `scales`, `Seurat` and `tibble` from CRAN, `ComplexHeatmap`, `DESeq2` and `UCell` from Bioconductor, and [presto](https://github.com/immunogenomics/presto) from its source repository. Each script records package versions in `sessionInfo.txt`. The first argument specifies the bulk directory or annotated RDS file. The second specifies the output directory.

```bash
Rscript scripts/bulk.R data/bulk results/bulk
Rscript scripts/single_cell.R data/single_cell/FINAL_jevitt_with_BCCC_and_ATF4_signature.rds results/single_cell
```

## Figures and supplementary tables

Plot names below denote PDF and PNG files. The R scripts write plots to `figures/` and CSV files to `tables/` within `results/bulk/` or `results/single_cell/`. Python outputs are in `results/fixed/` and `results/live/`.

| Panel or table | Script | Input | Output or source for assembly |
|---|---|---|---|
| 1c | bulk.R | Bulk | Fig1c_abundance, Fig1_heatmap_abs_log2TPM_matrix.csv |
| 1d | bulk.R | Bulk | Fig1d_pathways, Fig1d_Wilcoxon.csv |
| 1e | bulk.R | Bulk | Fig1e_ranks, Fig1e_labels.csv |
| S1a | bulk.R | Bulk | SuppFig1a_random_sets, SuppFig_permutation_test_summary.csv |
| S1b | bulk.R | Bulk | SuppFig1b_ECDF, SuppFig1b_KS.csv |
| S1c | bulk.R | Bulk | SuppFig1c_abundance, SuppFig1c_abundance.csv |
| 1f, 1g | single_cell.R | Atlas | Fig1f_atlas, Fig1g_cluster23 |
| 1h | single_cell.R | Atlas | Fig1h_UCell, 04b_UCell_stress_program_BC_vs_Other.csv, 04b_UCell_stress_program_Wilcoxon.csv |
| 1i | single_cell.R | Atlas | Fig1i_development, 07_stress_program_score_by_developmental_stage.csv, 07_developmental_line_plot_grouping_table.csv |
| S1d | single_cell.R | Atlas | SuppFig1d_markers, 07b_BC_vs_CC_marker_justification_dotplot_data.csv |
| S1e | single_cell.R | Atlas | SuppFig1e_volcano, 03_DE_BC_vs_Other_volcano.csv |
| 5e | fixed_clones.py | Fixed | ap_violin_banded, clone_points.csv, stats.json |
| 5f | fixed_clones.py | Fixed | ap_bins_grouped, zone_proportions.csv, stats.json |
| 6d | live_clones.py → figure6d.py | Live → summary_per_movie.csv | zone_front, zone_middle, zone_back and figure6d.json |
| 6e | live_clones.py | Live | summary_per_movie.csv, transition_rate |
| 6f | live_clones.py | Live | summary_per_movie.csv, mean_clone_speed |
| S3a–c | live_clones.py | Live | kymographs, per_frame_data.csv.gz |
| S3d–f | live_clones.py | Live | speed_traces, per_frame_data.csv.gz |
| S3g–i | live_clones.py | Live | transition_matrices, transition_matrices.csv |
| Table S4 | bulk.R | Bulk | stress_genes_curated.csv, ALL_genes_TPM_rank_table.csv, DESeq2_LRT_curated_stress_genes.csv |
| Table S5, scripted tests | All five scripts | Panel inputs above | Panel statistics above, 07_developmental_stress_kruskal_wallis.csv and 07_developmental_stress_pairwise_wilcoxon_abs.csv |
| Table S6 | single_cell.R | Atlas | 03_DE_BC_vs_Other_volcano.csv |
| Table S7 | single_cell.R | Atlas | 07_stress_program_score_by_developmental_stage.csv |

## Statistical analysis and figure assembly

Figure 1d compares each pathway with all 8,149 expressed non-panel genes. S1a compares the 15-gene panel with 10,000 random sets. Figure 1h uses UCell with a maximum rank of 1,500. The median scores are 0.44389 for border cells and 0.33650 for other cells. Figure 1i shows means ± SEM. The developmental tests apply Benjamini–Hochberg adjustment across all 55 pairs.

For Figure 6, import `summary_per_movie.csv` into Prism 11 with one observation per movie. The tracking script also exports `summary_per_clone.csv` and `run_provenance.json`.

- **6d** — Plot zone fractions as means ± SD. Use the Kruskal–Wallis and Dunn results in `figure6d.json`, with two Bonferroni-adjusted comparisons against control within each zone.
- **6e** — Plot mean transition rates ± SD and use ordinary one-way ANOVA. Rates use runs of at least two frames and divide by the number of valid adjacent intervals times three minutes.
- **6f** — Plot individual movie speeds with the median and interquartile range. Use ordinary one-way ANOVA followed by Dunnett comparisons against control.

For S3, live zones use exact thirds. The kymograph color scale saturates at ±1. Speed traces use recorded times and the black median follows the three-minute frame grid. Transition matrices count all consecutive pairs including stays, with 1,118, 726 and 1,527 steps across the three conditions.

Final panel layouts, labels, microscopy images and schematics were assembled in Affinity Designer. Tables S1–S3 document reagents, genotypes and resources. Other imaging panels use Fiji measurements and Prism analyses as described in the manuscript.
