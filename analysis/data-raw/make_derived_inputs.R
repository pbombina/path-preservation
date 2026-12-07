# Creates the derived input files in analysis/data/ from the full objects, which are not
# included in this repository (the CAVA Seurat object is 409 MB).
#   CAVA_CD4TCells.RDS : Seurat object of CD4+ T cells from the CAVA CITE-seq study (Saigusa et al., 2022)
#   merc.Rda           : Mercator object `M` of CAVA cluster 6 (sub-cluster labels for Figures S1-S2)
#   B_cells_1.Rds      : 456 x 18 arcsinh-transformed B-cell CyTOF matrix (Behbehani et al., 2015)
#   ripsme.Rda         : Rips persistent homology of B_cells_1 (TDA::ripsDiag with cycle locations)
# Usage, from analysis/:  Rscript data-raw/make_derived_inputs.R <CAVA_CD4TCells.RDS> <merc.Rda> <B_cells_1.Rds> <ripsme.Rda>
suppressMessages({ library(Seurat); library(Mercator) })
a <- commandArgs(TRUE); stopifnot(length(a) == 4)
dir.create("data", showWarnings = FALSE)

cava <- readRDS(a[1])
Sclusters <- cava@meta.data$seurat_clusters
cava_derived <- list(
  Sclusters = Sclusters,                                   # Seurat cluster of every CD4+ T cell
  Sumap     = cava@reductions$umap@cell.embeddings,        # UMAP of all CD4+ T cells (Figure S1A)
  oprot5    = t(cava[["ADT"]]@scale.data)[Sclusters == 6, ]) # 51 scaled proteins, cluster 6 (3,096 cells)
saveRDS(cava_derived, "data/cava_derived.rds", compress = "xz")

load(a[2])                                                 # Mercator object M
saveRDS(list(clusters = M@clusters, palette = M@palette), "data/mercator_cluster6.rds")

file.copy(a[3], "data/B_cells_1.Rds", overwrite = TRUE)
file.copy(a[4], "data/ripsme.Rda", overwrite = TRUE)
