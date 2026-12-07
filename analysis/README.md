# Analysis code for "Sensitivity of Path-Preservation Rankings to Reference-Path Density and Embedding Scale Under Dimensionality Reduction"

Bombina P, Coombes KR. Computational and Structural Biotechnology Journal (manuscript CSBJ-D-26-01143).

This folder reproduces every figure, table and number of the article. The rest of this repository is
the `Preservation` R package (version 0.1.0) that provides the metrics. Three package functions have
known problems in version 0.1.0 (absolute tolerance in `CrossingNorm`, zero diagonal in `Contact`,
argument order of the `Cyclic*` functions). The corrected versions used in the article are in
`revision2/lib.R` and are described in Section 2.6 of the article.

**Run everything from this folder (`analysis/`)**, e.g. `Rscript revision2/02_main.R`.

## Contents

| Path | What it is |
|:--|:--|
| `cava_sensitivity_v07_revision.Rmd` | Manuscript and supplement source: every figure and table. Knit with `Rscript revision2/06_render.R`. |
| `revision2/lib.R` | Data loading, reference construction, corrected metrics, scale alignment, composite ranks, agreement statistics. Sourced by every script. |
| `revision2/00_reproduce.R` | Reproduces the numbers of the first submission; stores the cyclic embeddings (seed 42). |
| `revision2/00b_diagnose.R`, `02b_check.R`, `02c_crossing.R` | Diagnostics: input precision, DVE instability, crossing counts. |
| `revision2/01_embeddings.R` | Centred cyclic embeddings, PCA, random projections, repeated seeds of the stochastic methods (`Rscript revision2/01_embeddings.R cyc`, then `lin`). |
| `revision2/01b_check_seeds.R` | Checks the repeated-seed embeddings. |
| `revision2/02_main.R` | Main analysis: scale alignment, all composites, stability across densities, leave-one-metric-out, metric redundancy (Tables 3, S18–S20). |
| `revision2/03a_altcycles.R` | Alternative representatives of the persistent cycle and cycles from 90% subsamples. |
| `revision2/03b_density_vs_width.R` | Number of reference cells versus band width (designs A and B). |
| `revision2/03c_controls.R` | PCA and random-projection controls; synthetic line and circle. |
| `revision2/03d_variability.R` | Density compared with random seeds and reference construction (Table 4, S21). |
| `revision2/03e_h1_distortions.R` | 1-dimensional persistent homology of the embeddings; controlled distortions. |
| `revision2/04_check_v07_code.R`, `05_text_numbers.R`, `05b_alignment_check.R`, `07_metric_checks.R` | Consistency checks and the numbers quoted in the text. |
| `revision2/08_editor_checks.R` | Average versus dense ranks; alternative starting points of the reference cycle (Table S18). |
| `revision2/out/` | Stored results: embeddings (`lin_emb.rds`, `cyc_emb_*.rds`, `seeds_*.rds`), scores, composites and tables, `sessionInfo.txt`. The manuscript reads these, so it can be knitted without rerunning the slower scripts. |
| `topoae/` | Topological autoencoder baseline: `export_inputs.R` writes the inputs, `topoae_official.py` runs the published TopoAE code (BorgwardtLab/topological-autoencoders, commit 203e94a; PyTorch 2.14.1, CPU), `evaluate_topoae.R` scores it. Inputs, embeddings and training log are included. |
| `data/` | Processed inputs (see below). |
| `data-raw/make_derived_inputs.R` | Creates `data/` from the full source objects. |
| `cava_pct_sweep_metrics.csv`, `cytof_loop_density_sweep.csv`, `submitted_sessionInfo.txt` | Results and session of the first submission, used by `00_reproduce.R` and `07_metric_checks.R` for comparison. |

## Data

| File | Content |
|:--|:--|
| `data/cava_derived.rds` | From the CAVA CITE-seq CD4+ T-cell Seurat object [Saigusa et al., 2022]: Seurat clusters and UMAP coordinates of all CD4+ T cells (Figure S1A), and the 51 scaled ADT proteins of cluster 6 (3,096 cells), the linear test structure. |
| `data/mercator_cluster6.rds` | Mercator sub-cluster labels and palette of cluster 6 (Figures S1B, S2). |
| `data/drprojects3.Rda` | Stored 2-D embeddings of cluster 6 by the 16 DR methods (`projects`). |
| `data/B_cells_1.Rds` | 456 B cells × 18 arcsinh-transformed proteins, mass cytometry [Behbehani et al., 2015]: the cyclic test structure. |
| `data/ripsme.Rda` | Rips persistent homology of `B_cells_1` with cycle representatives (`TDA::ripsDiag`), from which the reference cycle is taken. |

The full CAVA Seurat object (409 MB) is not included; it is described by Saigusa et al. (2022).

## Software

R 4.4.1 with `Preservation` 0.1.0 (this repository: `remotes::install_github("pbombina/path-preservation")`),
`Rdimtools` 1.1.3, `umap` 0.2.10.0, `diffusionMap` 1.2.0, `ClassDiscovery` 3.4.9, `Mercator` 1.1.7,
`Polychrome` 1.5.4, `TDA`, `TDAstats`, `beanplot`, `ggplot2`, `dplyr`, `kableExtra`, `knitr`, `rmarkdown`.
Full versions: `revision2/out/sessionInfo.txt`. Embeddings are stored because several DR methods are
stochastic and one (DVE) is numerically unstable on the cyclic data; rerunning `01_embeddings.R`
on another platform may give slightly different embeddings.
