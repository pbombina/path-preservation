# Check the repeated-seed embeddings: complete, finite, not collapsed, and different between seeds.
source("revision2/lib.R")
for (k in c("lin", "cyc")) for (m in c("UMAP", "TSNE", "SPE", "SPMDS", "NNP")) {
  L <- readRDS(file.path(OUT, sprintf("seeds_%s_%s.rds", k, m)))
  X <- if (k == "lin") lin_X else cyc_X
  ok <- sapply(L, function(Y) !is.null(Y) && all(dim(Y) == c(nrow(X), 2)) && all(is.finite(Y)) && min(apply(Y, 2, sd)) > 1e-10)
  set.seed(1); i <- sample(nrow(X), 400)
  D <- sapply(L[ok], function(Y) as.vector(dist(Y[i, ])))
  r <- cor(D); r <- r[upper.tri(r)]
  cat(sprintf("%s %-6s valid %d of %d | distance correlation between seeds: median %.3f (min %.3f, max %.3f)\n",
              k, m, sum(ok), length(L), median(r), min(r), max(r)))
}
