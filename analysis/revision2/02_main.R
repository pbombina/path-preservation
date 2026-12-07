# Main reanalysis: scale alignment, composites, stability across all density pairs, ablation,
# metric redundancy. Uses the stored linear embeddings and the centred cyclic embeddings.
source("revision2/lib.R")
lin_emb <- readRDS(file.path(OUT, "lin_emb.rds"))[METHODS]
cyc_raw_emb <- readRDS(file.path(OUT, "cyc_emb_seed42.rds"))[METHODS]
# Only MDS is replaced (do.mds on centred data = classical MDS). The other 15 embeddings are the
# submitted ones: their objectives do not depend on centring. DVE is numerically unstable on this
# dataset (see 02b_check.R), so stability is also reported without it.
cyc_emb <- cyc_raw_emb
cyc_emb$MDS <- readRDS(file.path(OUT, "cyc_emb_centred_seed42.rds"))$MDS
saveRDS(cyc_emb, file.path(OUT, "cyc_emb_primary.rds"))
pca2 <- function(X) unname(prcomp(X)$x[, 1:2])

score_lin <- function(emb, f = function(Y, ix) Y) do.call(rbind, lapply(pct_grid, function(p) {
  ix <- build_idex(p)
  do.call(rbind, lapply(names(emb), function(m) {
    Y <- f(emb[[m]], ix)
    data.frame(Method = m, Level = paste0(round(100 * p), "%"), n = length(ix), t(run_lin(lin_X[ix, ], Y[ix, ])))
  }))
}))
score_cyc <- function(emb, f = function(Y, ix) Y) do.call(rbind, lapply(names(cyc_levels), function(lv) {
  ix <- cyc_path(cyc_levels[[lv]], cyc_L, cyc_g)
  do.call(rbind, lapply(names(emb), function(m) {
    Y <- f(emb[[m]], ix)
    data.frame(Method = m, Level = lv, n = length(ix), t(run_cyc(cyc_X[ix, ], Y[ix, ])))
  }))
}))
# alignment variants: all cells / least squares on distances of all cells / path cells only
S <- list(
  lin_raw    = score_lin(lin_emb),
  lin_glob   = score_lin(lin_emb, function(Y, ix) align_global(Y, lin_X)),
  lin_path   = score_lin(lin_emb, function(Y, ix) align_ls(Y[ix, ], lin_X[ix, ], Y)),
  cyc_rawsub = score_cyc(cyc_raw_emb),
  cyc_raw    = score_cyc(cyc_emb),
  cyc_glob   = score_cyc(cyc_emb, function(Y, ix) align_global(Y, cyc_X)),
  cyc_path   = score_cyc(cyc_emb, function(Y, ix) align_ls(Y[ix, ], cyc_X[ix, ], Y)))
saveRDS(S, file.path(OUT, "scores.rds"))
write.csv(S$lin_glob, file.path(OUT, "linear_scores_aligned.csv"), row.names = FALSE)
write.csv(S$cyc_glob, file.path(OUT, "cyclic_scores_aligned.csv"), row.names = FALSE)

# sanity: alignment must leave the scale-invariant metrics unchanged
chk <- function(a, b, ms) max(abs(as.matrix(a[, ms]) - as.matrix(b[, ms])))
cat("invariant metrics changed by alignment (lin, cyc):",
    chk(S$lin_raw, S$lin_glob, intersect(INV, M_LIN)), chk(S$cyc_raw, S$cyc_glob, c(intersect(INV, M_CYC), "Contact")), "\n")
cat("non-finite values:", sapply(S, function(d) sum(!is.finite(as.matrix(d[, -(1:3)])))), "\n")

levs <- function(d) unique(d$Level)
comps <- function(d, mets, ch = FALSE) sapply(levs(d), function(l) composite(d[d$Level == l, ], mets, ch))
stab <- function(C) {
  pr <- combn(ncol(C), 2)
  A <- apply(pr, 2, function(k) agree(C[, k[1]], C[, k[2]]))
  e <- agree(C[, 1], C[, ncol(C)])
  P <- apply(C, 2, position)
  c(tau_mean = mean(A["tau", ]), tau_min = min(A["tau", ]), rho_ends = e[["rho"]], tau_ends = e[["tau"]],
    rev_mean = mean(A["rev", ]), rev_max = max(A["rev", ]), top3 = mean(A["top3", ]), top5 = mean(A["top5", ]),
    maxrange = max(apply(P, 1, function(x) diff(range(x)))), meanrange = mean(apply(P, 1, function(x) diff(range(x)))))
}
i_l <- intersect(INV, M_LIN); d_l <- intersect(DEP, M_LIN)
i_c <- intersect(INV, M_CYC); d_c <- intersect(DEP, M_CYC)
cat("invariant linear:", i_l, "(", length(i_l), ")\ninvariant cyclic:", i_c, "(", length(i_c), ")\n")
geo <- function(M) setdiff(M, c("Contact", "ContactCirc", "CrossingNorm"))
ord <- function(M) intersect(M, c("Contact", "ContactCirc"))
bal <- function(d, M) (comps(d, geo(M)) + comps(d, ord(M)) + comps(d, "CrossingNorm")) / 3   # equal weight per property

spec <- list(
  L = list(
    "Submitted: raw, 12 metrics, Coil high" = comps(S$lin_raw, M_LIN0, TRUE),
    "Raw, 12 metrics, Coil to 0"            = comps(S$lin_raw, M_LIN),
    "PRIMARY: aligned, 12 metrics"          = comps(S$lin_glob, M_LIN),
    "Aligned on path cells (LS), 12 metrics"= comps(S$lin_path, M_LIN),
    "Scale-invariant only"                  = comps(S$lin_glob, i_l),
    "Scale-dependent only, raw"             = comps(S$lin_raw, d_l),
    "Scale-dependent only, aligned"         = comps(S$lin_glob, d_l),
    "Aligned, without Coil"                 = comps(S$lin_glob, setdiff(M_LIN, "Coil")),
    "Aligned, Coil high"                    = comps(S$lin_glob, M_LIN, TRUE),
    "Aligned, Contact with zero diagonal"   = comps(S$lin_glob, sub("^Contact$", "ContactDiag", M_LIN)),
    "Aligned, crossings per eligible pair"  = comps(S$lin_glob, sub("^CrossingNorm$", "CrossingPair", M_LIN)),
    "Aligned, Smoothness: 10-point span"    = comps(S$lin_glob, sub("^Smoothness$", "SmoothPts", M_LIN)),
    "Aligned, Smoothness: fixed-share span" = comps(S$lin_glob, sub("^Smoothness$", "SmoothFrac", M_LIN)),
    "Geometry only"                         = comps(S$lin_glob, geo(M_LIN)),
    "Ordering only"                         = comps(S$lin_glob, ord(M_LIN)),
    "Crossing only"                         = comps(S$lin_glob, "CrossingNorm"),
    "Aligned, without DVE (15 methods)"     = comps(S$lin_glob[S$lin_glob$Method != "DVE", ], M_LIN),
    "Property-balanced (1/3 each)"          = bal(S$lin_glob, M_LIN)),
  C = list(
    "Submitted: raw, 12 metrics, Coil high" = comps(S$cyc_rawsub, M_CYC0, TRUE),
    "Raw, 12 metrics, Coil to 0"            = comps(S$cyc_raw, M_CYC),
    "PRIMARY: aligned, 12 metrics"          = comps(S$cyc_glob, M_CYC),
    "Aligned on path cells (LS), 12 metrics"= comps(S$cyc_path, M_CYC),
    "Scale-invariant only"                  = comps(S$cyc_glob, i_c),
    "Scale-dependent only, raw"             = comps(S$cyc_raw, d_c),
    "Scale-dependent only, aligned"         = comps(S$cyc_glob, d_c),
    "Aligned, without Coil"                 = comps(S$cyc_glob, setdiff(M_CYC, "Coil")),
    "Aligned, Coil high"                    = comps(S$cyc_glob, M_CYC, TRUE),
    "Aligned, linear (not circular) Contact"= comps(S$cyc_glob, sub("ContactCirc", "Contact", M_CYC)),
    "Aligned, Contact with zero diagonal"   = comps(S$cyc_glob, sub("^ContactCirc$", "ContactDiag", M_CYC)),
    "Aligned, crossings per eligible pair"  = comps(S$cyc_glob, sub("^CrossingNorm$", "CrossingPair", M_CYC)),
    "Aligned, Smoothness: 10-point span"    = comps(S$cyc_glob, sub("^Smoothness$", "SmoothPts", M_CYC)),
    "Aligned, Smoothness: fixed-share span" = comps(S$cyc_glob, sub("^Smoothness$", "SmoothFrac", M_CYC)),
    "Geometry only"                         = comps(S$cyc_glob, geo(M_CYC)),
    "Ordering only"                         = comps(S$cyc_glob, ord(M_CYC)),
    "Crossing only"                         = comps(S$cyc_glob, "CrossingNorm"),
    "Aligned, without DVE (15 methods)"     = comps(S$cyc_glob[S$cyc_glob$Method != "DVE", ], M_CYC),
    "Property-balanced (1/3 each)"          = bal(S$cyc_glob, M_CYC)))
saveRDS(spec, file.path(OUT, "composites.rds"))
# n is the same for all methods at a given density, so the denominator cannot change any rank
for (k in c("L", "C")) stopifnot(identical(spec[[k]][["PRIMARY: aligned, 12 metrics"]],
                                           spec[[k]][["Aligned, crossings per eligible pair"]]))
cat("crossings / n^2 and crossings / eligible pairs: identical composites at every density\n")
tab <- do.call(rbind, lapply(names(spec), function(k) {
  prim <- rowMeans(spec[[k]][["PRIMARY: aligned, 12 metrics"]])
  do.call(rbind, lapply(names(spec[[k]]), function(nm) {
    C <- spec[[k]][[nm]]
    data.frame(Structure = k, Composite = nm, t(stab(C)), tau_vs_primary = cor(rowMeans(C), prim[rownames(C)], method = "kendall"))
  }))
}))
write.csv(tab, file.path(OUT, "stability_by_composite.csv"), row.names = FALSE)
options(width = 250); print(format(tab, digits = 2), row.names = FALSE)

# leave one metric out
loo <- do.call(rbind, lapply(c("L", "C"), function(k) {
  d <- if (k == "L") S$lin_glob else S$cyc_glob; M <- if (k == "L") M_LIN else M_CYC
  prim <- rowMeans(comps(d, M))
  do.call(rbind, lapply(M, function(x) { C <- comps(d, setdiff(M, x)); s <- stab(C)
    data.frame(Structure = k, Dropped = x, tau_mean = s[["tau_mean"]], rev_mean = s[["rev_mean"]],
               maxrange = s[["maxrange"]], tau_vs_primary = cor(rowMeans(C), prim, method = "kendall"),
               maxshift_vs_primary = max(abs(position(rowMeans(C)) - position(prim)))) }))
}))
write.csv(loo, file.path(OUT, "leave_one_metric_out.csv"), row.names = FALSE)
cat("\nLeave-one-metric-out\n"); print(format(loo, digits = 2), row.names = FALSE)

# metric redundancy: Spearman correlation of per-metric ranks across methods, averaged over densities
mcor <- function(d, M) Reduce(`+`, lapply(levs(d), function(l) { s <- d[d$Level == l, ]
  cor(sapply(M, function(m) rank1(s[[m]], m)), method = "spearman") })) / length(levs(d))
CL <- mcor(S$lin_glob, M_LIN); CC <- mcor(S$cyc_glob, M_CYC)
saveRDS(list(L = CL, C = CC), file.path(OUT, "metric_cor.rds"))
for (x in list(CL, CC)) { ij <- which(upper.tri(x), arr.ind = TRUE); v <- x[ij]; o <- order(-abs(v))[1:8]
  cat("\nStrongest metric correlations (mean |rho| over all pairs", round(mean(abs(v), na.rm = TRUE), 2), "):\n")
  for (i in o) cat("  ", rownames(x)[ij[i, 1]], colnames(x)[ij[i, 2]], round(v[i], 2), "\n") }

# positions, submitted vs primary
pos <- do.call(rbind, lapply(c("L", "C"), function(k) {
  s <- spec[[k]]; g <- function(n) rowMeans(s[[n]]); p <- g("PRIMARY: aligned, 12 metrics")
  P <- apply(s[["PRIMARY: aligned, 12 metrics"]], 2, position)
  o <- data.frame(Structure = k, Method = names(p), submitted = position(g("Submitted: raw, 12 metrics, Coil high"))[names(p)],
    primary = position(p), minpos = apply(P, 1, min), maxpos = apply(P, 1, max), sdpos = round(apply(P, 1, sd), 2),
    invariant = position(g("Scale-invariant only"))[names(p)], balanced = position(g("Property-balanced (1/3 each)"))[names(p)])
  o[order(p), ] }))
write.csv(pos, file.path(OUT, "positions_summary.csv"), row.names = FALSE)
cat("\nPositions (mean composite over densities)\n"); print(pos, row.names = FALSE)

# PCA added as a 17th method (equals MDS on centred data)
cat("\nPCA vs MDS, max |distance difference| lin/cyc:",
    max(abs(dist(pca2(lin_X)[1:500, ]) - dist(lin_emb$MDS[1:500, ]))), max(abs(dist(pca2(cyc_X)) - dist(cyc_emb$MDS))), "\n")
