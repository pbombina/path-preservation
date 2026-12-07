source("revision2/lib.R")
cat("---- segments_intersect ----\n"); print(getFromNamespace("segments_intersect", "Preservation"))
for (h in c("orient", "orientation", "ccw", "on_segment", "cross2d")) {
  f <- tryCatch(getFromNamespace(h, "Preservation"), error = function(e) NULL)
  if (!is.null(f)) { cat("----", h, "----\n"); print(f) } }
# exact count: proper crossings of non-adjacent segments, no absolute tolerance
crossings_exact <- function(M) {
  M <- as.matrix(M); n <- nrow(M); if (n < 4) return(0)
  a <- M[-n, , drop = FALSE]; b <- M[-1, , drop = FALSE]; m <- n - 1
  ij <- which(upper.tri(matrix(0, m, m)), arr.ind = TRUE); ij <- ij[ij[, 2] - ij[, 1] >= 2, , drop = FALSE]
  cr <- function(o, p, q) (p[, 1] - o[, 1]) * (q[, 2] - o[, 2]) - (p[, 2] - o[, 2]) * (q[, 1] - o[, 1])
  A <- a[ij[, 1], , drop = FALSE]; B <- b[ij[, 1], , drop = FALSE]; C <- a[ij[, 2], , drop = FALSE]; D <- b[ij[, 2], , drop = FALSE]
  sum(cr(A, B, C) * cr(A, B, D) < 0 & cr(C, D, A) * cr(C, D, B) < 0)
}
lin_emb <- readRDS(file.path(OUT, "lin_emb.rds")); cyc_emb <- readRDS(file.path(OUT, "cyc_emb_seed42.rds"))
ixl <- build_idex(0.10); ixc <- cyc_path(0.10, cyc_L, cyc_g)
res <- do.call(rbind, lapply(METHODS, function(m) {
  f <- function(Y, ix, X) { n <- length(ix); c(CrossingNorm(Y[ix, ]), CrossingNorm(align_global(Y, X)[ix, ]), CrossingNorm(1e3 * align_global(Y, X)[ix, ]), crossings_exact(Y[ix, ]) / n^2, crossings_exact(align_global(Y, X)[ix, ]) / n^2) }
  l <- f(lin_emb[[m]], ixl, lin_X); k <- f(cyc_emb[[m]], ixc, cyc_X)
  data.frame(Method = m, lin_sub = l[1], lin_aligned = l[2], lin_x1000 = l[3], lin_exact = l[4], lin_exact_al = l[5],
             cyc_sub = k[1], cyc_aligned = k[2], cyc_x1000 = k[3], cyc_exact = k[4], cyc_exact_al = k[5]) }))
options(width = 200); print(format(res, digits = 3), row.names = FALSE)
