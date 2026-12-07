# Embeddings for the revision: centred cyclic data (seed 42), PCA baseline, random projections,
# and repeated runs of the stochastic methods. Resumable: existing files are not recomputed.
source("revision2/lib.R")
args <- commandArgs(TRUE); what <- if (length(args)) args[1] else "cyc"
save_once <- function(f, expr) { f <- file.path(OUT, f); if (!file.exists(f)) saveRDS(expr, f); readRDS(f) }
safe <- function(m, X, s) { set.seed(s); tryCatch(run_dr(m, X), error = function(e) { cat("  ERROR", m, s, conditionMessage(e), "\n"); NULL }) }

if (what == "cyc") {
  # same protocol as submitted (one seed, methods in the same order), on centred data
  cen <- save_once("cyc_emb_centred_seed42.rds", { set.seed(42); sapply(METHODS, function(m) run_dr(m, cyc_X), simplify = FALSE) })
  raw <- readRDS(file.path(OUT, "cyc_emb_seed42.rds"))
  cat("Effect of centring on deterministic methods is judged with the same seed per method:\n")
  for (m in METHODS) {
    a <- safe(m, cyc_raw, 1); b <- safe(m, cyc_X, 1); a2 <- safe(m, cyc_X, 2)
    al <- function(Y) as.vector(dist(align_global(Y, cyc_X)))
    cat(sprintf("%-8s  cor(dist) raw vs centred %.4f | centred seed1 vs seed2 %.4f  -> %s\n", m,
      cor(al(a), al(b)), cor(al(b), al(a2)), if (isTRUE(all.equal(al(b), al(a2), tolerance = 1e-6))) "deterministic" else "STOCHASTIC"))
  }
  for (m in METHODS) save_once(sprintf("seeds_cyc_%s.rds", m), lapply(1:20, function(s) safe(m, cyc_X, s)))
  cat("cyclic seed runs done\n")
}
if (what == "lin") {
  # args[-1]: the methods to repeat on the linear data (3,096 cells), 10 seeds each
  for (m in args[-1]) {
    t0 <- proc.time()[3]
    save_once(sprintf("seeds_lin_%s.rds", m), lapply(1:10, function(s) safe(m, lin_X, s)))
    cat(m, round(proc.time()[3] - t0), "s\n")
  }
}
