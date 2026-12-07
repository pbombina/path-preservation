# Editor's minor points (third round): (3) average instead of dense ranks, ties;
# (4) arbitrary starting point of the reference cycle. Run from analysis/.
options(fast = TRUE)          # skip the extra sensitivity columns
source("revision2/lib.R")
S <- readRDS(file.path(OUT, "scores.rds"))
spec <- readRDS(file.path(OUT, "composites.rds"))
levs <- function(d) unique(d$Level)
comps_r <- function(d, mets, rk) sapply(levs(d), function(l) {
  s <- d[d$Level == l, ]
  setNames(rowMeans(sapply(mets, function(m) rk(s[[m]], m))), s$Method)
})
stab <- function(C) {
  pr <- combn(ncol(C), 2)
  A <- apply(pr, 2, function(k) agree(C[, k[1]], C[, k[2]]))
  e <- agree(C[, 1], C[, ncol(C)])
  P <- apply(C, 2, position)
  c(tau_mean = mean(A["tau", ]), tau_min = min(A["tau", ]), rho_ends = e[["rho"]],
    rev_mean = mean(A["rev", ]), maxrange = max(apply(P, 1, function(x) diff(range(x)))))
}
# ---- (3) ties ---------------------------------------------------------------
avg_ <- function(x) rank(x, ties.method = "average")
rank_avg <- function(v, m) {
  if (m %in% HIGHER) avg_(-v) else if (m == "CrossingNorm") avg_(v) else avg_(abs(v))
}
rank_dense <- function(v, m) rank1(v, m)
D <- list(L = list(d = S$lin_glob, M = M_LIN), C = list(d = S$cyc_glob, M = M_CYC))
cat("== (3) tied values per metric (mean number of methods sharing a value with another, per density)\n")
for (k in names(D)) {
  d <- D[[k]]$d; M <- D[[k]]$M
  tie <- sapply(M, function(m) mean(sapply(levs(d), function(l) {
    v <- d[d$Level == l, m]; v <- if (m %in% c(HIGHER, "CrossingNorm")) v else abs(v)
    v <- signif(v, 12); sum(v %in% v[duplicated(v)]) })))
  cat(k, ":\n"); print(round(tie[tie > 0], 2))
  zc <- sapply(levs(d), function(l) sum(d[d$Level == l, "CrossingNorm"] == 0))
  cat("  methods with zero crossings, by density:", zc, "\n")
}
cat("\n== (3) dense vs average ranks\n")
res3 <- do.call(rbind, lapply(names(D), function(k) {
  d <- D[[k]]$d; M <- D[[k]]$M
  Cd <- comps_r(d, M, rank_dense); Ca <- comps_r(d, M, rank_avg)
  stopifnot(max(abs(Cd - spec[[k]][["PRIMARY: aligned, 12 metrics"]][rownames(Cd), ])) < 1e-12)
  pd <- rowMeans(Cd); pa <- rowMeans(Ca)
  # ties in the composite itself
  tiesD <- sum(apply(Cd, 2, function(x) sum(duplicated(signif(x, 12)))))
  tiesA <- sum(apply(Ca, 2, function(x) sum(duplicated(signif(x, 12)))))
  perlev <- sapply(seq_len(ncol(Cd)), function(j) cor(Cd[, j], Ca[, j], method = "kendall"))
  rbind(data.frame(Structure = k, Ranks = "dense", t(stab(Cd)), tau_vs_dense = 1, maxshift_vs_dense = 0,
                   tau_level_min = 1, composite_ties = tiesD),
        data.frame(Structure = k, Ranks = "average", t(stab(Ca)),
                   tau_vs_dense = cor(pd, pa, method = "kendall"),
                   maxshift_vs_dense = max(abs(position(pd) - position(pa))),
                   tau_level_min = min(perlev), composite_ties = tiesA))
}))
options(width = 200); print(format(res3, digits = 3), row.names = FALSE)
write.csv(res3, file.path(OUT, "editor_avg_ranks.csv"), row.names = FALSE)
for (k in names(D)) {
  d <- D[[k]]$d; M <- D[[k]]$M
  pd <- position(rowMeans(comps_r(d, M, rank_dense))); pa <- position(rowMeans(comps_r(d, M, rank_avg)))
  cat(k, "positions dense vs average (mean composite):\n"); print(rbind(dense = pd, average = pa[names(pd)]))
}

# ---- (4) starting point of the cycle ----------------------------------------
cat("\n== (4) rotating the start of the reference cycle\n")
cyc_emb <- readRDS(file.path(OUT, "cyc_emb_primary.rds"))
cyc_al <- lapply(cyc_emb, function(Y) align_global(Y, cyc_X))
K <- 10
rot <- function(ix, s) if (s == 0) ix else c(ix[(s + 1):length(ix)], ix[1:s])
R <- lapply(0:(K - 1), function(r) do.call(rbind, lapply(names(cyc_levels), function(lv) {
  ix0 <- cyc_path(cyc_levels[[lv]], cyc_L, cyc_g); ix <- rot(ix0, floor(r * length(ix0) / K))
  do.call(rbind, lapply(names(cyc_al), function(m)
    data.frame(Method = m, Level = lv, n = length(ix), t(run_cyc(cyc_X[ix, ], cyc_al[[m]][ix, ])))))
})))
saveRDS(R, file.path(OUT, "editor_cycle_rotations.rds"))
ref <- S$cyc_glob
cat("rotation 0 reproduces the primary scores (max diff over M_CYC):",
    max(abs(as.matrix(R[[1]][, M_CYC]) - as.matrix(ref[, M_CYC]))), "\n")
chg <- sapply(M_CYC, function(m) max(sapply(R, function(x) max(abs(x[[m]] - ref[[m]])))))
cat("max |change| per metric over rotations:\n"); print(signif(chg, 3))
Cp <- spec$C[["PRIMARY: aligned, 12 metrics"]]
res4 <- do.call(rbind, lapply(seq_along(R), function(r) {
  C <- comps_r(R[[r]], M_CYC, rank_dense)[rownames(Cp), ]
  perlev <- sapply(seq_len(ncol(C)), function(j) cor(C[, j], Cp[, j], method = "kendall"))
  data.frame(rotation = r - 1, t(stab(C)), tau_vs_primary = cor(rowMeans(C), rowMeans(Cp), method = "kendall"),
             maxshift_vs_primary = max(abs(position(rowMeans(C)) - position(rowMeans(Cp)))),
             tau_level_min = min(perlev), tau_level_mean = mean(perlev))
}))
print(format(res4, digits = 3), row.names = FALSE)
write.csv(res4, file.path(OUT, "editor_cycle_start.csv"), row.names = FALSE)
# per-metric: Spearman of the 16 metric values between rotations and the original, at each density
for (m in c("CurvSpear", "SegLenSpear", "Smoothness")) {
  v <- sapply(R[-1], function(x) sapply(levs(ref), function(l)
    cor(x[x$Level == l, m], ref[ref$Level == l, m], method = "spearman")))
  cat(m, ": rank correlation of method values with the original start, median",
      round(median(v), 3), "range", round(range(v), 3), "\n")
}
# positions over rotations
P <- sapply(R, function(x) position(rowMeans(comps_r(x, M_CYC, rank_dense))[rownames(Cp)]))
cat("position ranges over 10 starting points (mean composite):\n")
print(t(apply(P, 1, range)))
