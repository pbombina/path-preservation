# Reviewer 2, comment 1: separate the NUMBER of reference cells from the WIDTH of the band.
#   A (sampling): band fixed at its widest (10%), number of cells n varies (random subsamples).
#   B (width):    number of cells fixed, band width varies.
# All scores use scale-aligned embeddings and the revised 12-metric composite.
options(fast = TRUE); source("revision2/lib.R")
REPS <- 30
lin_emb <- lapply(readRDS(file.path(OUT, "lin_emb.rds"))[METHODS], function(Y) align_global(Y, lin_X))
cyc_emb <- lapply(readRDS(file.path(OUT, "cyc_emb_primary.rds"))[METHODS], function(Y) align_global(Y, cyc_X))
cfg <- list(
  L = list(X = lin_X, emb = lin_emb, run = run_lin, M = M_LIN, path = function(q) build_idex(q),
           ns = c(31, 62, 93, 155, 217, 310), nfix = 31),
  C = list(X = cyc_X, emb = cyc_emb, run = run_cyc, M = M_CYC, path = function(q) cyc_path(q, cyc_L, cyc_g),
           ns = c(38, 62, 87, 122, 157, 195), nfix = 38))
comp_path <- function(k, ix) {
  tab <- do.call(rbind, lapply(METHODS, function(m) data.frame(Method = m, t(k$run(k$X[ix, ], k$emb[[m]][ix, ])))))
  composite(tab, k$M)
}
sub <- function(ix, n) if (n >= length(ix)) ix else ix[sort(sample.int(length(ix), n))]   # keeps path order
out <- list()
for (s in names(cfg)) { k <- cfg[[s]]; set.seed(1)
  full <- k$path(0.10)
  A <- lapply(k$ns, function(n) replicate(if (n >= length(full)) 1 else REPS, comp_path(k, sub(full, n))))
  names(A) <- k$ns
  B <- lapply(pct_grid, function(q) { p <- k$path(q); replicate(if (length(p) <= k$nfix) 1 else REPS, comp_path(k, sub(p, k$nfix))) })
  names(B) <- paste0(1:10, "%")
  out[[s]] <- list(A = A, B = B); cat(s, "done\n")
}
saveRDS(out, file.path(OUT, "density_vs_width.rds"))

# Agreement between settings (composites averaged over replicates) and between replicates
pairs_tau <- function(C) { p <- combn(ncol(C), 2); apply(p, 2, function(i) cor(C[, i[1]], C[, i[2]], method = "kendall")) }
res <- do.call(rbind, lapply(names(out), function(s) do.call(rbind, lapply(c("A", "B"), function(d) {
  l <- out[[s]][[d]]; mean_comp <- sapply(l, rowMeans); t_set <- pairs_tau(mean_comp)
  rev_set <- { p <- combn(ncol(mean_comp), 2); apply(p, 2, function(i) reversal(mean_comp[, i[1]], mean_comp[, i[2]])) }
  rep_tau <- sapply(l, function(C) if (ncol(C) > 1) mean(pairs_tau(C)) else NA)
  data.frame(Structure = s, Design = c(A = "A: number of cells varies, width fixed (10%)", B = "B: width varies, number of cells fixed")[[d]],
    tau_between_settings_mean = mean(t_set), tau_min = min(t_set), tau_ends = cor(mean_comp[, 1], mean_comp[, ncol(mean_comp)], method = "kendall"),
    reversed_pairs_mean = mean(rev_set), max_pos_range = max(apply(apply(mean_comp, 2, position), 1, function(x) diff(range(x)))),
    replicate_tau_smallest_n = rep_tau[!is.na(rep_tau)][1], replicate_tau_mean = mean(rep_tau, na.rm = TRUE))
}))))
write.csv(res, file.path(OUT, "density_vs_width_summary.csv"), row.names = FALSE)
options(width = 250); print(format(res, digits = 2), row.names = FALSE)
for (s in names(out)) { cat("\n", s, "design A, replicate-to-replicate tau by n:\n")
  print(round(sapply(out[[s]]$A, function(C) if (ncol(C) > 1) mean(pairs_tau(C)) else NA), 2)) }
