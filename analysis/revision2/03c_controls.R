# Reviewer 2, comments 4 and 6:
#  (1) PCA and random-projection controls on the two real structures;
#  (2) a synthetic line and circle whose order is known exactly (reference not built by PCA or PH).
#  Sections (3) and (4) are in 03e_h1_distortions.R.
options(fast = TRUE); source("revision2/lib.R"); suppressMessages(library(TDAstats))
pca2 <- function(X) unname(prcomp(X)$x[, 1:2])
rp2  <- function(X, s) { set.seed(s); X %*% qr.Q(qr(matrix(rnorm(2 * ncol(X)), ncol = 2))) }
lin_emb <- readRDS(file.path(OUT, "lin_emb.rds"))[METHODS]
cyc_emb <- readRDS(file.path(OUT, "cyc_emb_primary.rds"))[METHODS]
NRP <- 20
options(width = 220)

## (1) controls on the real structures --------------------------------------------------------
# PCA is identical to MDS here, so it shares MDS's position. Each random projection is ranked as
# a 17th method among the 16, at every density.
ctrl <- function(X, emb, run, M, paths) {
  E <- lapply(emb, function(Y) align_global(Y, X))
  base <- lapply(paths, function(ix) do.call(rbind, lapply(METHODS, function(m) data.frame(Method = m, t(run(X[ix, ], E[[m]][ix, ]))))))
  sapply(1:NRP, function(s) { Y <- align_global(rp2(X, s), X)
    mean(sapply(seq_along(paths), function(i) { ix <- paths[[i]]
      position(composite(rbind(base[[i]], data.frame(Method = "RP", t(run(X[ix, ], Y[ix, ])))), M))[["RP"]] })) })
}
lp <- lapply(c(.01, .04, .07, .10), build_idex)
cp <- lapply(c(NA, .03, .06, .10), function(q) cyc_path(q, cyc_L, cyc_g))
rl <- ctrl(lin_X, lin_emb, run_lin, M_LIN, lp); rc <- ctrl(cyc_X, cyc_emb, run_cyc, M_CYC, cp)
cat("PCA = MDS check (max distance difference):", max(abs(dist(pca2(cyc_X)) - dist(cyc_emb$MDS))), "\n")
cat("Random projection, mean position of 17 (", NRP, "projections): linear median", median(rl), "range", range(rl),
    "| cyclic median", median(rc), "range", range(rc), "\n")
saveRDS(list(lin = rl, cyc = rc), file.path(OUT, "random_projection_positions.rds"))

## (2) synthetic line and circle ---------------------------------------------------------------
# n = 500, 20 dimensions, isotropic Gaussian noise (sd = 0.5 per axis). Line: length 20. Circle: radius 5.
# The order is the known latent parameter. Densities: random nested subsets of 5-100% of the cells.
synth <- function(type, seed, n = 500, d = 20, sdn = 0.5) {
  set.seed(seed); t <- sort(runif(n))
  Z <- if (type == "line") cbind(20 * t, 0) else 5 * cbind(cos(2 * pi * t), sin(2 * pi * t))
  Q <- qr.Q(qr(matrix(rnorm(d * 2), d)))                 # random orientation
  list(X = scale(Z %*% t(Q) + matrix(rnorm(n * d, 0, sdn), n), scale = FALSE)[, ], t = t)
}
fr <- c(.05, .10, .20, .40, 1)
syn <- list()
for (type in c("line", "circle")) for (seed in 1:5) {
  d <- synth(type, seed); set.seed(seed)
  E <- lapply(setNames(METHODS, METHODS), function(m) tryCatch(run_dr(m, d$X), error = function(e) NULL))
  E$RP <- rp2(d$X, seed)
  bad <- names(E)[sapply(E, function(Y) is.null(Y) || any(!is.finite(Y)) || min(apply(Y, 2, sd)) < 1e-12)]
  if (length(bad)) cat("  excluded", type, seed, ":", bad, "\n")
  E <- lapply(E[setdiff(names(E), bad)], function(Y) align_global(Y, d$X))
  run <- if (type == "line") run_lin else run_cyc; M <- if (type == "line") M_LIN else M_CYC
  o <- sample(500)
  C <- sapply(fr, function(f) { ix <- sort(o[seq_len(round(f * 500))])
    composite(do.call(rbind, lapply(names(E), function(m) data.frame(Method = m, t(run(d$X[ix, ], E[[m]][ix, ]))))), M) })
  colnames(C) <- paste0(100 * fr, "%"); syn[[paste(type, seed)]] <- C
}
saveRDS(syn, file.path(OUT, "synthetic_composites.rds"))
for (type in c("line", "circle")) {
  L <- syn[grep(type, names(syn))]; ms <- Reduce(intersect, lapply(L, rownames))
  P <- sapply(L, function(C) position(rowMeans(C[ms, ])))
  cat("\nSynthetic", type, ": mean position over 5 data sets (RP = random projection)\n"); print(round(sort(rowMeans(P)), 1))
  tt <- sapply(L, function(C) { p <- combn(ncol(C), 2); mean(apply(p, 2, function(i) cor(C[ms, i[1]], C[ms, i[2]], method = "kendall"))) })
  cat("mean tau between densities, per data set:", round(tt, 2), "\n")
  real <- readRDS(file.path(OUT, "composites.rds"))[[if (type == "line") "L" else "C"]][["PRIMARY: aligned, 12 metrics"]]
  cm <- setdiff(ms, "RP")
  cat("agreement (Spearman) of method positions with the real", if (type == "line") "linear" else "cyclic", "structure:",
      round(cor(rowMeans(P)[cm], rowMeans(real)[cm], method = "spearman"), 2), "\n")
}

