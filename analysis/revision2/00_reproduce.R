# Reproduce the submitted numbers; save the cyclic embeddings (seed 42), which were never stored.
source("revision2/lib.R")
e <- new.env(); load("data/drprojects3.Rda", e)
lin_emb <- lapply(e$projects, function(p) unname(as.matrix(p$Y)))
set.seed(42); cyc_emb <- list()
for (m in METHODS) {
  t0 <- proc.time()[3]
  cyc_emb[[m]] <- run_dr(m, cyc_X)
  cat(m, round(proc.time()[3] - t0, 1), "s\n")
}
saveRDS(lin_emb, file.path(OUT, "lin_emb.rds"))
saveRDS(cyc_emb, file.path(OUT, "cyc_emb_seed42.rds"))

old_l <- read.csv("cava_pct_sweep_metrics.csv")
old_c <- read.csv("cytof_loop_density_sweep.csv")
dl <- 0
for (p in c(0.01, 0.10)) {
  ix <- build_idex(p)
  for (m in names(lin_emb)) {
    v <- run_lin(lin_X[ix, ], lin_emb[[m]][ix, ])
    o <- unlist(old_l[old_l$Method == m & abs(old_l$pct - p) < 1e-9, names(v)])
    dl <- max(dl, abs(v - o))
  }
}
cat("linear: max |new - submitted| =", dl, "\n")
f <- c("LenDistort", "CurvRatio", "SegVarRatio")
for (m in METHODS) {
  d <- 0; sgn <- 0
  for (lv in c("15 nodes", "10%")) {
    ix <- cyc_path(cyc_levels[[lv]], cyc_L, cyc_g)
    v <- run_cyc(cyc_X[ix, ], cyc_emb[[m]][ix, ])
    o <- unlist(old_c[old_c$Method == m & old_c$Level == lv, M_CYC0])
    r <- setdiff(M_CYC0, f)
    sgn <- max(sgn, abs(v[f] + o[f])); d <- max(d, abs(v[r] - o[r]))
  }
  cat(sprintf("cyclic %-8s other metrics |new-sub| %.1e ; Len/Curv/SegVar |new+sub| %.1e\n", m, d, sgn))
}

# Is the Rdimtools MDS embedding the PCA embedding?
for (nm in c("lin", "cyc")) {
  X <- get(paste0(nm, "_X")); Y <- if (nm == "lin") lin_emb$MDS else cyc_emb$MDS
  P <- prcomp(X)$x[, 1:2]
  cat(nm, "MDS vs PCA |cor|:", diag(abs(cor(Y, P))),
      " max |distance difference|:", max(abs(dist(Y[1:400, ]) - dist(P[1:400, ]))), "\n")
}
cat("linear n:", sapply(pct_grid, function(p) length(build_idex(p))), "\n")
cat("cyclic n:", sapply(cyc_levels, function(q) length(cyc_path(q, cyc_L, cyc_g))), "\n")
cat("original nodes kept:", sapply(cyc_levels, function(q) sum(cyc_L %in% cyc_path(q, cyc_L, cyc_g))), "\n")
eq <- which(apply(cyc_g$D, 1, function(d) sum(abs(d - min(d)) < 1e-9)) > 1)
cat("cells equidistant (nearest) to >1 edge:", length(eq), "of which nodes:", sum(eq %in% cyc_L), "\n")
for (q in cyc_levels[-1]) {
  a <- round(cyc_g$arc[cyc_path(q, cyc_L, cyc_g)], 9)
  cat("q =", q, "cells sharing an arc position:", sum(a %in% a[duplicated(a)]), "of", length(a), "\n")
}
cat("mean orthogonal distance to PC1 of selected cells, 1% / 5% / 10%:",
    sapply(c(.01, .05, .10), function(p) mean(pd[build_idex(p)])), "\n")
