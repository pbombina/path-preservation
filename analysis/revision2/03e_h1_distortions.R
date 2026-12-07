# Reviewer 2, comment 4:
#  (3) 1-dimensional persistent homology of the cyclic data in each embedding;
#  (4) controlled distortions of a circle: which metrics respond?
options(fast = TRUE); source("revision2/lib.R"); suppressMessages(library(TDAstats))
pca2 <- function(X) unname(prcomp(X)$x[, 1:2])
cyc_emb <- readRDS(file.path(OUT, "cyc_emb_primary.rds"))[METHODS]
options(width = 250)

## (3) H1 in the embeddings ---------------------------------------------------------------------
# Rips H1 of all 456 cells in each aligned embedding. Reported: largest H1 persistence (death - birth),
# the ratio of the largest to the second largest (is ONE loop dominant?), and death/birth of the top class.
h1 <- function(Y) {
  D <- calculate_homology(Y, dim = 1); D <- D[D[, 1] == 1, , drop = FALSE]
  if (nrow(D) == 0) return(c(top = 0, ratio = NA, mult = NA, n = 0))     # no loop
  p <- D[, 3] - D[, 2]; i <- which.max(p); q <- sort(p, decreasing = TRUE)
  c(top = p[[i]], ratio = if (length(q) > 1) q[[1]] / q[[2]] else Inf,   # Inf: a single loop
    mult = D[i, 3][[1]] / D[i, 2][[1]], n = nrow(D))
}
hd <- h1(cyc_X)
H <- t(sapply(c(cyc_emb, list(PCA = pca2(cyc_X))), function(Y) h1(align_global(Y, cyc_X))))
ix <- cyc_path(.10, cyc_L, cyc_g)
H <- data.frame(Method = rownames(H), H, CrossingNorm10 = c(sapply(cyc_emb, function(Y) CrossN(Y[ix, ], TRUE)), NA))
write.csv(rbind(data.frame(Method = "Original (18-D)", t(hd), CrossingNorm10 = NA), H), file.path(OUT, "h1_embeddings.csv"), row.names = FALSE)
cat("\nH1, original data:", round(hd, 2), "\n"); print(H[order(-H$top), ], digits = 2, row.names = FALSE)
k <- H$Method != "PCA"
cat("Spearman CrossingNorm (10%) vs largest H1 persistence:", round(cor(H$CrossingNorm10[k], H$top[k], method = "spearman", use = "complete"), 2),
    "; vs ratio:", round(cor(H$CrossingNorm10[k], H$ratio[k], method = "spearman", use = "complete"), 2), "\n")

## (4) controlled distortions of a circle -------------------------------------------------------
set.seed(1); n <- 100; th <- 2 * pi * (0:(n - 1)) / n
C0 <- 5 * cbind(cos(th), sin(th)) + matrix(rnorm(2 * n, 0, 0.1), n)
hd0 <- cbind(C0, matrix(rnorm(n * 8, 0, 0.1), n))
th8 <- th + pi / n  # crossing lies inside two segments, not on a vertex
fig8 <- 5 * cbind(sin(th8), sin(2 * th8) / 2)                       # crossing introduced
coll <- C0; coll[26:50, ] <- matrix(colMeans(C0[26:50, ]), 25, 2, byrow = TRUE) + rnorm(50, 0, 0.05)  # a quarter collapsed
flat <- cbind(C0[, 1], 0.02 * C0[, 2])                            # loop flattened to a line
brk <- cbind(seq(-5 * pi, 5 * pi, length.out = n), rnorm(n, 0, 0.1))  # loop opened into a line
shuf <- C0; w <- 31:60; shuf[w, ] <- C0[sample(w), ]               # local order scrambled
V <- list("None (2-D circle)" = C0, "Scaled x0.01" = 0.01 * C0, "Local order scrambled" = shuf, "Figure-eight (crossing)" = fig8,
          "Segment collapsed" = coll, "Flattened to a line" = flat, "Loop opened to a line" = brk)
pert <- t(sapply(V, function(Y) c(run_cyc(hd0, align_global(Y, hd0))[M_CYC], Crossings = crossings_exact(Y, closed = TRUE),
  H1top = h1(align_global(Y, hd0))[["top"]], H1ratio = h1(align_global(Y, hd0))[["ratio"]])))
write.csv(data.frame(Distortion = rownames(pert), pert), file.path(OUT, "perturbations.csv"), row.names = FALSE)
cat("\nControlled distortions (aligned)\n"); print(round(pert, 4))
raw <- t(sapply(V[1:2], function(Y) run_cyc(hd0, Y)[M_CYC])); cat("\nScaled x0.01 WITHOUT alignment\n"); print(round(raw, 3))
