# Are the leading and trailing methods the same under every composite? Run from analysis/.
options(fast = TRUE); source("revision2/lib.R"); options(width = 220)
C <- readRDS(file.path(OUT, "composites.rds"))
nm <- c("Submitted: raw, 12 metrics, Coil high", "PRIMARY: aligned, 12 metrics",
        "Aligned on path cells (LS), 12 metrics", "Scale-invariant only", "Property-balanced (1/3 each)")
out <- do.call(rbind, lapply(c("L", "C"), function(k) do.call(rbind, lapply(nm, function(n) {
  P <- apply(C[[k]][[n]], 2, position)
  data.frame(Structure = k, Composite = n, Method = rownames(P), min = apply(P, 1, min), max = apply(P, 1, max),
             meanpos = position(rowMeans(C[[k]][[n]]))[rownames(P)]) }))))
out$txt <- sprintf("%g (%g-%g)", out$meanpos, out$min, out$max)
for (k in c("L", "C")) { x <- out[out$Structure == k, ]
  w <- sapply(nm, function(n) x$txt[x$Composite == n][match(METHODS, x$Method[x$Composite == n])])
  dimnames(w) <- list(METHODS, c("submitted", "primary", "path-LS", "invariant", "balanced"))
  cat("\n", k, ": position by mean composite (min-max over densities)\n")
  print(w[order(position(rowMeans(C[[k]][[nm[2]]]))[METHODS]), ], quote = FALSE) }
write.csv(out[, c("Structure", "Composite", "Method", "meanpos", "min", "max")], file.path(OUT, "positions_by_composite.csv"), row.names = FALSE)
E <- readRDS(file.path(OUT, "lin_emb.rds")); ix <- build_idex(0.10)
g <- sqrt(tv(lin_X) / tv(E$MDS)); d <- as.vector(dist(lin_X[ix, ])); b <- as.vector(dist(E$MDS[ix, ]))
cat("\nPCA/MDS linear: scale factor global", round(g, 2), "; least squares on path cells", round(sum(d * b) / sum(b^2), 2), "(1 = unchanged)\n")
