source("revision2/lib.R")
S <- readRDS(file.path(OUT, "scores.rds"))
cat("== non-finite values, centred cyclic ==\n")
for (nm in c("cyc_raw", "cyc_glob")) { d <- S[[nm]]; M <- as.matrix(d[, -(1:3)])
  w <- which(!is.finite(M), arr.ind = TRUE); print(table(method = d$Method[w[, 1]], metric = colnames(M)[w[, 2]])); print(unique(d$Level[w[, 1]])) }
cat("\n== which invariant metrics move under alignment ==\n")
for (k in c("lin", "cyc")) { a <- S[[paste0(k, "_raw")]]; b <- S[[paste0(k, "_glob")]]
  for (m in intersect(INV, names(a))) { dd <- abs(a[[m]] - b[[m]]); i <- which(dd > 1e-8)
    cat(k, m, "max", signif(max(dd, na.rm = TRUE), 3), " rows:", paste(unique(paste(a$Method[i], a$Level[i])), collapse = "; "), "\n") } }
raw <- readRDS(file.path(OUT, "cyc_emb_seed42.rds")); cen <- readRDS(file.path(OUT, "cyc_emb_centred_seed42.rds"))
cat("\n== DVE ==\n")
for (nm in c("raw", "cen")) { Y <- get(nm)$DVE
  cat(nm, "sd", signif(apply(Y, 2, sd), 3), " distinct points (6 sig. digits):", nrow(unique(signif(Y, 6))), "of", nrow(Y), " max|z|:", round(max(abs(scale(Y))), 1), "\n") }
cat("DVE embeddings under 1e-12 jitter of the input, cor(dist) with the unjittered run:\n")
al <- function(Y) as.vector(dist(Y))
for (nm in c("raw", "cen")) { X <- if (nm == "raw") cyc_raw else cyc_X; base <- al(run_dr("DVE", X))
  cat(nm, sapply(1:6, function(s) { set.seed(s); round(cor(base, al(run_dr("DVE", X + rnorm(length(X), 0, 1e-12)))), 3) }), "\n") }
print(Rdimtools::do.dve)
