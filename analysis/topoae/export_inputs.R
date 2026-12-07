# Export the two input matrices used for the topological autoencoder analysis.
# Run from analysis/. data/cava_derived.rds holds cluster 6 of the CAVA object (data-raw/make_derived_inputs.R).
X <- readRDS("data/cava_derived.rds")$oprot5
X <- scale(X, scale = FALSE)             # same re-centring as the manuscript (prot5)
write.csv(X, "topoae/linear_input.csv", row.names = FALSE)
B <- as.matrix(readRDS("data/B_cells_1.Rds"))
write.csv(B, "topoae/cyclic_input.csv", row.names = FALSE)
cat(dim(X), dim(B), "\n")
