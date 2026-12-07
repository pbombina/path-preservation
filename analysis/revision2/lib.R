# Shared code for the revision (CSBJ-D-26-01143). Run every script from analysis/ (see analysis/README.md).
suppressMessages({library(Preservation); library(Rdimtools); library(umap)
                  library(diffusionMap); library(ClassDiscovery)})
OUT <- "revision2/out"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
quiet <- function(expr) { invisible(capture.output(val <- suppressWarnings(suppressMessages(expr)))); val }
RIPSME <- "data/ripsme.Rda"

# ---- data -----------------------------------------------------------------
lin_X <- as.matrix(read.csv("topoae/linear_input.csv"))   # = prot5 of the manuscript
# Cyclic data: read from the RDS (the CSV copy differs by ~1e-15, enough to change tie order).
# cyc_raw = as submitted (not centred). cyc_X = centred, like the linear data. Centring changes
# no pairwise distance, so the PH cycle and the reference paths are identical, but
# Rdimtools::do.mds does not centre internally: on uncentred data it is an uncentred SVD.
cyc_raw <- unname(as.matrix(readRDS("data/B_cells_1.Rds")))
cyc_X <- scale(cyc_raw, scale = FALSE); attr(cyc_X, "scaled:center") <- NULL
spca_scores <- SamplePCA(t(lin_X))@scores
pd <- sqrt(rowSums(spca_scores[, -1]^2))
build_idex <- function(p) { d <- which(pd < quantile(pd, p)); d[order(spca_scores[d, 1])] }
pct_grid <- seq(0.01, 0.10, by = 0.01)

# Ordered nodes of a cycle given its edges; NULL if the chain is not one simple closed loop.
order_edges <- function(e) {
  e <- as.matrix(e)
  if (any(table(c(e[, 1], e[, 2])) != 2)) return(NULL)
  adj <- split(c(e[, 2], e[, 1]), c(e[, 1], e[, 2]))
  s <- e[1, 1]; cur <- s; prev <- NA; o <- cur
  repeat {
    nb <- adj[[as.character(cur)]]
    nx <- if (is.na(prev)) nb[1] else nb[nb != prev][1]
    if (nx == s) break
    o <- c(o, nx); prev <- cur; cur <- nx
  }
  if (length(o) != nrow(e)) return(NULL)
  unname(o)
}
seg_geom <- function(X, L) {
  a <- X[L, , drop = FALSE]; m <- nrow(a); v <- a[c(2:m, 1), ] - a
  l2 <- rowSums(v^2); ln <- sqrt(l2); cs <- c(0, cumsum(ln)[-m])
  D <- A <- matrix(NA_real_, nrow(X), m)
  for (s in 1:m) {
    t <- pmin(pmax(as.vector(sweep(X, 2, a[s, ]) %*% v[s, ]) / l2[s], 0), 1)
    pr <- sweep(outer(t, v[s, ]), 2, a[s, ], "+")
    D[, s] <- sqrt(rowSums((X - pr)^2)); A[, s] <- cs[s] + t * ln[s]
  }
  near <- max.col(-D, ties.method = "first")
  list(D = D, arc = A[cbind(seq_len(nrow(X)), near)], len = sum(ln),
       dmin = D[cbind(seq_len(nrow(X)), near)])
}
cyc_path <- function(q, L, g) {
  if (is.na(q)) return(L)
  k <- max(1, round(q * nrow(g$D))); keep <- integer(0)
  for (s in seq_len(ncol(g$D))) keep <- union(keep, order(g$D[, s])[1:k])
  # explicit tie rule: arc position (rounded to 1e-9), then distance to the cycle, then cell index
  keep[order(round(g$arc[keep], 9), round(g$dmin[keep], 9), keep)]
}
load(RIPSME)
.rd <- ripsme$diagram; .one <- which(.rd[, 1] == 1)
cyc_L <- order_edges(ripsme$cycleLocation[[.one[which.max(.rd[.one, 3] - .rd[.one, 2])]]])
cyc_g <- seg_geom(cyc_X, cyc_L)
cyc_levels <- c("15 nodes" = NA, setNames(pct_grid, paste0(1:10, "%")))

# ---- metrics --------------------------------------------------------------
# Contact: mean index separation of the closest 10% of DISTINCT point pairs. circ = TRUE uses the
# circular separation min(|i-j|, n-|i-j|) for a closed path.
# Preservation::Contact (v0.1.0) takes the quantile and the mean over the full distance matrix,
# including its n zero diagonal entries (separation 0). They make up 10/n of the selected entries
# (about 2/3 at n = 15, 3% at n = 310), so that version depends on n. It is kept only for the
# submitted scoring and as a sensitivity analysis (diag = TRUE reproduces it when circ = FALSE).
contact1 <- function(M, circ = FALSE, diag = FALSE, q = 0.1) {
  ed <- as.matrix(dist(M)); n <- nrow(ed)
  if (diag) { ai <- which(ed < quantile(ed, q), arr.ind = TRUE)
  } else {
    up <- which(upper.tri(ed), arr.ind = TRUE); d <- ed[up]
    ai <- up[d <= quantile(d, q), , drop = FALSE]
  }
  s <- abs(ai[, 1] - ai[, 2]); mean(if (circ) pmin(s, n - s) else s)
}
contact_lr <- function(ld, hd, ...) log(contact1(ld, ...) / contact1(hd, ...))
# Exact, scale-invariant crossing count. Preservation::CrossingNorm (v0.1.0) tests o1*o2 < -1e-12,
# an absolute tolerance on a product that scales with coordinate^4, so it misses real crossings
# in small-scale embeddings (e.g. SPMDS linear 10%: 0.000 reported, 0.0099 true).
# closed = TRUE adds the closing edge of a cycle.
crossings_exact <- function(M, closed = FALSE) {
  M <- as.matrix(M); if (closed) M <- rbind(M, M[1, ])
  m <- nrow(M) - 1; if (m < 3) return(0)
  a <- M[-nrow(M), , drop = FALSE]; b <- M[-1, , drop = FALSE]
  ij <- which(upper.tri(matrix(0, m, m)), arr.ind = TRUE)
  ij <- ij[ij[, 2] - ij[, 1] >= 2 & !(closed & ij[, 1] == 1 & ij[, 2] == m), , drop = FALSE]
  cr <- function(o, p, q) (p[, 1] - o[, 1]) * (q[, 2] - o[, 2]) - (p[, 2] - o[, 2]) * (q[, 1] - o[, 1])
  A <- a[ij[, 1], , drop = FALSE]; B <- b[ij[, 1], , drop = FALSE]
  C <- a[ij[, 2], , drop = FALSE]; D <- b[ij[, 2], , drop = FALSE]
  sum(sign(cr(A, B, C)) * sign(cr(A, B, D)) < 0 & sign(cr(C, D, A)) * sign(cr(C, D, B)) < 0)
}
CrossN <- function(M, closed = FALSE) crossings_exact(M, closed) / nrow(M)^2
# Alternative denominator: the number of segment pairs that can cross (non-adjacent pairs).
cross_pairs <- function(n, closed = FALSE) if (closed) n * (n - 3) / 2 else (n - 2) * (n - 3) / 2
# Smoothness with a chosen loess span (the package uses max(0.1, 10/n)).
smooth_lr <- function(ld, hd, span) {
  rms <- function(M) { t <- seq_len(nrow(M))
    sqrt(mean(rowSums((apply(M, 2, function(x) predict(loess(x ~ t, span = span))) - M)^2))) }
  suppressWarnings(log(rms(as.matrix(ld)) / rms(as.matrix(hd))))
}
# Columns used only for the submitted scoring and the sensitivity analyses (skipped if fast).
# nmin = size of the sparsest reference; 10/nmin is the package's span there.
extra <- function(hd, ld, closed, nmin) {
  if (isTRUE(getOption("fast"))) return(NULL)
  n <- nrow(hd)
  c(CrossingSub = CrossingNorm(as.matrix(ld)), ContactPkg = sw(Contact(ld, hd)),
    ContactDiag = contact_lr(ld, hd, circ = closed, diag = TRUE),
    CrossingPair = crossings_exact(ld, closed) / cross_pairs(n, closed),
    SmoothPts = smooth_lr(ld, hd, 10 / n), SmoothFrac = smooth_lr(ld, hd, 10 / nmin))
}
sw <- suppressWarnings
run_lin <- function(hd, ld) c(
  LenDistort = LengthDistortion(ld, hd), CurvRatio = Curvature(ld, hd),
  SegVarRatio = SegmentVariance(ld, hd), SpatSimRatio = SpatialSimilarity(ld, hd),
  EndpointDisp = EndpointDisplacement(ld, hd, k = 3),
  CurvSpear = sw(RankCurvature(hd, ld)), SegLenSpear = sw(RankLengthDistortion(hd, ld)),
  SpatDistSpear = sw(RankPairwiseDistance(hd, ld)), Smoothness = sw(Smoothness(ld, hd)),
  Coil = sw(Coil(ld, hd)), Contact = contact_lr(ld, hd), CrossingNorm = CrossN(ld),
  extra(hd, ld, FALSE, 31))
# NOTE: the package's Cyclic* functions return log(second / first), the opposite of the
# open-path functions. Passing (hd, ld) gives log(LD/HD), the definition stated in the paper.
# The submitted version passed (ld, hd), so its three cyclic values had the wrong sign
# (|value|, and therefore the ranks, are unchanged).
run_cyc <- function(hd, ld, eps = 1e-10) c(
  LenDistort = CyclicLengthDistortion(hd, ld, eps = eps),
  CurvRatio = CyclicCurvature(hd, ld, eps = eps),
  SegVarRatio = CyclicSegmentVariance(hd, ld, eps = eps),
  SpatSimRatio = SpatialSimilarity(ld, hd),
  CurvSpear = sw(RankCurvature(hd, ld)), SegLenSpear = sw(RankLengthDistortion(hd, ld)),
  SpatDistSpear = sw(RankPairwiseDistance(hd, ld)),
  RadSpreadPres = sw(RadialSpreadPreservation(hd, ld)),
  Smoothness = sw(Smoothness(ld, hd)), Coil = sw(Coil(ld, hd)),
  Contact = contact_lr(ld, hd), ContactCirc = contact_lr(ld, hd, circ = TRUE),
  CrossingNorm = CrossN(ld, closed = TRUE), extra(hd, ld, TRUE, 15))

# ---- scale alignment ------------------------------------------------------
# One factor per embedding, computed from ALL cells (so it does not depend on the reference
# or its density): total variance of the embedding is matched to that of the original data.
tv <- function(M) sum(apply(M, 2, var))
align_global <- function(Y, X) { Y <- as.matrix(Y); Y * sqrt(tv(X) / tv(Y)) }
# Sensitivity: least-squares factor for pairwise distances of the cells supplied.
align_ls <- function(Y, X, Yall = Y) {
  a <- as.vector(dist(X)); b <- as.vector(dist(Y)); as.matrix(Yall) * sum(a * b) / sum(b^2)
}

# ---- ranking --------------------------------------------------------------
INV <- c("CurvRatio","CurvSpear","SegLenSpear","SpatDistSpear","RadSpreadPres",
         "Contact","ContactCirc","CrossingNorm")
DEP <- c("LenDistort","SegVarRatio","SpatSimRatio","EndpointDisp","Smoothness","Coil")
HIGHER <- c("CurvSpear","SegLenSpear","SpatDistSpear","RadSpreadPres")
M_LIN  <- c("LenDistort","CurvRatio","SegVarRatio","SpatSimRatio","EndpointDisp","CurvSpear",
            "SegLenSpear","SpatDistSpear","Smoothness","Coil","Contact","CrossingNorm")
M_LIN0 <- sub("^Contact$", "ContactPkg", sub("CrossingNorm", "CrossingSub", M_LIN))  # as submitted
M_CYC0 <- c(setdiff(M_LIN0, "EndpointDisp"), "RadSpreadPres")     # as submitted
M_CYC  <- c(setdiff(M_LIN, c("EndpointDisp", "Contact")), "RadSpreadPres", "ContactCirc")  # revised
dr_ <- function(x) match(x, sort(unique(x)))
rank1 <- function(v, m, coil_high = FALSE) {
  if (m %in% HIGHER || (m == "Coil" && coil_high)) dr_(-v)
  else if (m %in% c("CrossingNorm", "CrossingSub", "CrossingPair")) dr_(v)
  else dr_(abs(v))
}
# tab: data frame with Method + metric columns at ONE density. Returns a named composite.
composite <- function(tab, mets, coil_high = FALSE) {
  r <- sapply(mets, function(m) rank1(tab[[m]], m, coil_high))
  setNames(rowMeans(r, na.rm = TRUE), tab$Method)
}
position <- function(comp) rank(comp, ties.method = "min")

# ---- agreement between two composites -------------------------------------
reversal <- function(a, b) {
  b <- b[names(a)]; ij <- combn(length(a), 2)
  mean(sign(a[ij[1, ]] - a[ij[2, ]]) * sign(b[ij[1, ]] - b[ij[2, ]]) < 0)
}
topk <- function(a, k) names(sort(a))[seq_len(k)]
agree <- function(a, b) {
  b <- b[names(a)]
  c(rho = cor(a, b, method = "spearman"), tau = cor(a, b, method = "kendall"),
    rev = reversal(a, b),
    top3 = length(intersect(topk(a, 3), topk(b, 3))) / 3,
    top5 = length(intersect(topk(a, 5), topk(b, 5))) / 5,
    maxshift = max(abs(position(a) - position(b))))
}

# ---- DR -------------------------------------------------------------------
METHODS <- c("CNPE","MDS","CISOMAP","DVE","LAPEIG","SPMDS","PHATE","TSNE",
             "FOSMOD","SPE","LPMIP","LPP","PFA","NNP","UMAP","DM")
run_dr <- function(m, X) {
  Y <- quiet(switch(m,
    UMAP = umap::umap(X)$layout,
    DM   = diffusionMap::diffuse(dist(X), eps.val = 10 * epsilonCompute(dist(X)))$X[, 1:2],
    getExportedValue("Rdimtools", paste0("do.", tolower(m)))(X, ndim = 2)$Y))
  unname(as.matrix(Y))
}
