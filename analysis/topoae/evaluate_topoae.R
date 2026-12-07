# Score the TopoAE and AE embeddings with the same paths, metrics and ranking as the
# 16 DR methods in the manuscript, then report their composite-rank positions.
# Run from analysis/ after topoae_official.py. Exploratory check; the manuscript recomputes
# the same quantities in its own chunks.
suppressMessages({ library(ClassDiscovery); library(Preservation) })

lin_X <- as.matrix(read.csv("topoae/linear_input.csv"))
cyc_X <- as.matrix(read.csv("topoae/cyclic_input.csv"))
lin16 <- read.csv("cava_pct_sweep_metrics.csv")
cyc16 <- read.csv("cytof_loop_density_sweep.csv")

# ---- linear path (as in the manuscript) ----
spca <- SamplePCA(t(lin_X))
pd   <- sqrt(rowSums(spca@scores[, -1]^2))
build_idex <- function(p) { dex <- which(pd < quantile(pd, p)); dex[order(spca@scores[dex, 1])] }
run_lin <- function(hd, ld) data.frame(
  LenDistort = LengthDistortion(ld, hd), CurvRatio = Curvature(ld, hd),
  SegVarRatio = SegmentVariance(ld, hd), SpatSimRatio = SpatialSimilarity(ld, hd),
  EndpointDisp = EndpointDisplacement(ld, hd, k = 3),
  CurvSpear = suppressWarnings(RankCurvature(hd, ld)),
  SegLenSpear = suppressWarnings(RankLengthDistortion(hd, ld)),
  SpatDistSpear = suppressWarnings(RankPairwiseDistance(hd, ld)),
  Smoothness = suppressWarnings(Smoothness(ld, hd)), Coil = suppressWarnings(Coil(ld, hd)),
  Contact = suppressWarnings(Contact(ld, hd)), CrossingNorm = CrossingNorm(as.matrix(ld)))

# ---- cyclic path (as in the manuscript) ----
load("data/ripsme.Rda")
rd <- ripsme$diagram; one <- which(rd[, 1] == 1)
E  <- ripsme$cycleLocation[[one[which.max(rd[one, 3] - rd[one, 2])]]]
order_edges <- function(e) {
  adj <- split(c(e[, 2], e[, 1]), c(e[, 1], e[, 2])); s <- e[1, 1]; cur <- s; prev <- NA; o <- cur
  repeat { nb <- adj[[as.character(cur)]]; nx <- if (is.na(prev)) nb[1] else nb[nb != prev][1]
           if (nx == s) break; o <- c(o, nx); prev <- cur; cur <- nx }
  o }
L <- order_edges(E); P <- cyc_X[L, ]; m <- nrow(P)
a <- P; v <- P[c(2:m, 1), ] - a; l2 <- rowSums(v^2); ln <- sqrt(l2); cs <- c(0, cumsum(ln)[-m])
D <- A <- matrix(NA_real_, nrow(cyc_X), m)
for (s in 1:m) { t <- pmin(pmax(as.vector(sweep(cyc_X, 2, a[s, ]) %*% v[s, ]) / l2[s], 0), 1)
  pr <- sweep(outer(t, v[s, ]), 2, a[s, ], "+")
  D[, s] <- sqrt(rowSums((cyc_X - pr)^2)); A[, s] <- cs[s] + t * ln[s] }
arc <- A[cbind(1:nrow(cyc_X), max.col(-D, ties.method = "first"))]
cyc_path <- function(q) { if (is.na(q)) return(L)
  k <- max(1, round(q * nrow(cyc_X))); keep <- integer(0)
  for (s in 1:m) keep <- union(keep, order(D[, s])[1:k]); keep[order(arc[keep])] }
eps <- 1e-10
run_cyc <- function(hd, ld) data.frame(
  LenDistort = CyclicLengthDistortion(ld, hd, eps = eps), CurvRatio = CyclicCurvature(ld, hd, eps = eps),
  SegVarRatio = CyclicSegmentVariance(ld, hd, eps = eps), SpatSimRatio = SpatialSimilarity(ld, hd),
  CurvSpear = suppressWarnings(RankCurvature(hd, ld)),
  SegLenSpear = suppressWarnings(RankLengthDistortion(hd, ld)),
  SpatDistSpear = suppressWarnings(RankPairwiseDistance(hd, ld)),
  RadSpreadPres = suppressWarnings(RadialSpreadPreservation(hd, ld)),
  Smoothness = suppressWarnings(Smoothness(ld, hd)), Coil = suppressWarnings(Coil(ld, hd)),
  Contact = suppressWarnings(Contact(ld, hd)), CrossingNorm = CrossingNorm(as.matrix(ld)))

# ---- score new embeddings ----
seeds <- 1:3; meths <- c("TOPOAE", "AE")
lin_new <- do.call(rbind, lapply(seeds, function(sd) do.call(rbind, lapply(meths, function(mt) {
  Y <- as.matrix(read.csv(sprintf("topoae/emb_linear_%s_s%d.csv", mt, sd)))
  do.call(rbind, lapply(seq(0.01, 0.10, 0.01), function(p) { ix <- build_idex(p)
    cbind(Method = mt, seed = sd, run_lin(lin_X[ix, ], Y[ix, ]), pct = p, n_points = length(ix)) })) }))))
levs <- c("15 nodes", paste0(1:10, "%")); qs <- c(NA, (1:10) / 100)
cyc_new <- do.call(rbind, lapply(seeds, function(sd) do.call(rbind, lapply(meths, function(mt) {
  Y <- as.matrix(read.csv(sprintf("topoae/emb_cyclic_%s_s%d.csv", mt, sd)))
  do.call(rbind, lapply(seq_along(levs), function(i) { ix <- cyc_path(qs[i])
    cbind(run_cyc(cyc_X[ix, ], Y[ix, ]), Method = mt, seed = sd, Level = levs[i], n_points = length(ix)) })) }))))
write.csv(lin_new, "topoae/linear_topoae_sweep.csv", row.names = FALSE)
write.csv(cyc_new, "topoae/cyclic_topoae_sweep.csv", row.names = FALSE)

# ---- composite ranks among 18 methods (16 + TOPOAE + AE of one seed) ----
dir_lin <- c(LenDistort="lograt", CurvRatio="lograt", SegVarRatio="lograt", SpatSimRatio="lograt",
             EndpointDisp="lograt", CurvSpear="higher", SegLenSpear="higher", SpatDistSpear="higher",
             Smoothness="lograt", Coil="higher", Contact="lograt", CrossingNorm="lower")
dir_cyc <- c(dir_lin[names(dir_lin) != "EndpointDisp"], RadSpreadPres = "higher")
dr <- function(x) match(x, sort(unique(x)))
rk <- function(v, d) switch(d, lograt = dr(abs(v)), higher = dr(-v), lower = dr(v))
positions <- function(df, lev, dirs) do.call(rbind, lapply(split(df, df[[lev]]), function(s) {
  r <- sapply(names(dirs), function(mm) rk(s[[mm]], dirs[[mm]]))
  comp <- rowMeans(r); inv <- rowMeans(r[, intersect(colnames(r),
          c("CurvRatio","CurvSpear","SegLenSpear","SpatDistSpear","RadSpreadPres","Contact","CrossingNorm"))])
  data.frame(Method = s$Method, Level = s[[lev]][1], Pos = rank(comp, ties.method = "min"),
             PosInv = rank(inv, ties.method = "min")) }))
out <- list()
for (sd in seeds) {
  l <- rbind(lin16[, c("Method", names(dir_lin), "pct")],
             lin_new[lin_new$seed == sd, c("Method", names(dir_lin), "pct")])
  c18 <- rbind(cyc16[, c("Method", names(dir_cyc), "Level")],
               cyc_new[cyc_new$seed == sd, c("Method", names(dir_cyc), "Level")])
  pl <- positions(l, "pct", dir_lin); pc <- positions(c18, "Level", dir_cyc)
  for (mt in meths) out[[length(out) + 1]] <- data.frame(seed = sd, Method = mt,
    lin_pos_mean = mean(pl$Pos[pl$Method == mt]), lin_pos_range = paste(range(pl$Pos[pl$Method == mt]), collapse = "-"),
    lin_inv_mean = mean(pl$PosInv[pl$Method == mt]),
    cyc_pos_mean = mean(pc$Pos[pc$Method == mt]), cyc_pos_range = paste(range(pc$Pos[pc$Method == mt]), collapse = "-"),
    cyc_inv_mean = mean(pc$PosInv[pc$Method == mt]))
}
res <- do.call(rbind, out); print(res, digits = 3)

# key scale-invariant metrics, at linear 10% and the cyclic 15-node baseline
key <- function(df, filt, cols) aggregate(df[filt, cols], list(Method = df$Method[filt]), mean)
cat("\nLinear 10%, mean over seeds\n")
print(key(lin_new, abs(lin_new$pct - 0.10) < 1e-9, c("SpatDistSpear","Contact","CrossingNorm","LenDistort")), digits = 3)
cat("Cyclic baseline, mean over seeds\n")
print(key(cyc_new, cyc_new$Level == "15 nodes", c("SpatDistSpear","RadSpreadPres","Contact","CrossingNorm","LenDistort")), digits = 3)
cat("Cyclic baseline per seed (TOPOAE)\n")
print(cyc_new[cyc_new$Level == "15 nodes", c("Method","seed","SpatDistSpear","RadSpreadPres","CrossingNorm")], digits = 3)
