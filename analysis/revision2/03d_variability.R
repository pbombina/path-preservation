# Reviewer 2, comments 3, 6, 7: how large is the effect of density compared with (a) the random
# seed of the stochastic DR methods and (b) the construction of the reference?
# Needs seeds_*.rds (01_embeddings.R) and alt_cycles.rds (03a_altcycles.R).
options(fast = TRUE); source("revision2/lib.R")
lin_emb <- readRDS(file.path(OUT, "lin_emb.rds"))[METHODS]
cyc_emb <- readRDS(file.path(OUT, "cyc_emb_primary.rds"))[METHODS]
STO <- c("UMAP", "TSNE", "SPE", "SPMDS", "NNP")
AL <- function(E, X) lapply(E, function(Y) align_global(Y, X))
comp_at <- function(X, E, ix, run, M) composite(do.call(rbind, lapply(names(E), function(m)
  data.frame(Method = m, t(run(X[ix, ], E[[m]][ix, ]))))), M)
pair <- function(C) { C <- C[, colSums(!is.finite(C)) == 0, drop = FALSE]; p <- combn(ncol(C), 2)
  c(tau = mean(apply(p, 2, function(i) cor(C[, i[1]], C[, i[2]], method = "kendall"))),
    rev = mean(apply(p, 2, function(i) reversal(C[, i[1]], C[, i[2]]))),
    sdpos = mean(apply(apply(C, 2, position), 1, sd)), maxsd = max(apply(apply(C, 2, position), 1, sd)), k = ncol(C)) }
row <- function(s, src, x) data.frame(Structure = s, Source = src, t(x))
avg <- function(L) Reduce(`+`, L) / length(L)
res <- list()

## ---- linear -------------------------------------------------------------------------------
Pq <- c(.01, .04, .07, .10); E0 <- AL(lin_emb, lin_X); paths <- lapply(pct_grid, build_idex)
D <- sapply(paths, function(ix) comp_at(lin_X, E0, ix, run_lin, M_LIN))
res$a <- row("Linear", "Reference density (10 levels)", pair(D))
ns <- 10
seeds <- sapply(STO, function(m) readRDS(file.path(OUT, sprintf("seeds_lin_%s.rds", m))), simplify = FALSE)
Es <- lapply(1:ns, function(s) { E <- E0; for (m in STO) E[[m]] <- align_global(seeds[[m]][[s]], lin_X); E })
SC <- lapply(Pq, function(p) { ix <- build_idex(p); sapply(Es, function(E) comp_at(lin_X, E, ix, run_lin, M_LIN)) })
res$b <- row("Linear", "DR random seed (10 seeds)", avg(lapply(SC, pair)))
# reference resampling: PC1 and the path recomputed on a random 80% of the cells; embeddings fixed
RC <- lapply(Pq, function(p) sapply(1:20, function(s) { set.seed(s); id <- sort(sample(nrow(lin_X), round(.8 * nrow(lin_X))))
  pc <- prcomp(lin_X[id, ])$x; pdd <- sqrt(rowSums(pc[, -1]^2)); k <- which(pdd < quantile(pdd, p)); k <- k[order(pc[k, 1])]
  comp_at(lin_X, E0, id[k], run_lin, M_LIN) }))
res$c <- row("Linear", "Reference resampling (80% of cells, 20x)", avg(lapply(RC, pair)))

## ---- cyclic -------------------------------------------------------------------------------
Cq <- c(NA, .03, .06, .10); F0 <- AL(cyc_emb, cyc_X)
Dc <- sapply(cyc_levels, function(q) comp_at(cyc_X, F0, cyc_path(q, cyc_L, cyc_g), run_cyc, M_CYC))
res$d <- row("Cyclic", "Reference density (11 levels)", pair(Dc))
cs <- sapply(STO, function(m) readRDS(file.path(OUT, sprintf("seeds_cyc_%s.rds", m))), simplify = FALSE)
Fs <- lapply(1:20, function(s) { E <- F0; for (m in STO) E[[m]] <- align_global(cs[[m]][[s]], cyc_X); E })
SCc <- lapply(Cq, function(q) { ix <- cyc_path(q, cyc_L, cyc_g); sapply(Fs, function(E) comp_at(cyc_X, E, ix, run_cyc, M_CYC)) })
res$e <- row("Cyclic", "DR random seed (20 seeds)", avg(lapply(SCc, pair)))
alt <- readRDS(file.path(OUT, "alt_cycles.rds"))
key <- function(n) paste(sort(n), collapse = "-")
uniq <- function(l) { n <- Filter(Negate(is.null), lapply(l, `[[`, "nodes")); n[!duplicated(sapply(n, key))] }
cyc_for <- function(Ls) lapply(Cq, function(q) sapply(Ls, function(L) comp_at(cyc_X, F0, cyc_path(q, L, seg_geom(cyc_X, L)), run_cyc, M_CYC)))
reps <- uniq(c(list(list(nodes = cyc_L)), alt$perm))
cat("distinct simple representatives of the class (incl. the paper's):", length(reps), "\n")
if (length(reps) > 1) { RR <- cyc_for(reps); res$f <- row("Cyclic", sprintf("Alternative representatives of the class (%d)", length(reps)), avg(lapply(RR, pair))) } else RR <- NULL
subs <- uniq(alt$sub)
SS <- cyc_for(subs); res$g <- row("Cyclic", sprintf("PH on 90%% of cells (%d distinct cycles)", length(subs)), avg(lapply(SS, pair)))

tab <- do.call(rbind, res)
write.csv(tab, file.path(OUT, "variability_sources.csv"), row.names = FALSE)
options(width = 200); print(format(tab, digits = 2), row.names = FALSE)

## ---- does density stability itself hold for every seed / representative? --------------------
dens_tau <- function(X, Elist, pl, run, M) sapply(Elist, function(E) pair(sapply(pl, function(ix) comp_at(X, E, ix, run, M)))[["tau"]])
dl <- dens_tau(lin_X, Es, lapply(Pq, build_idex), run_lin, M_LIN)
dc <- dens_tau(cyc_X, Fs, lapply(Cq, cyc_path, L = cyc_L, g = cyc_g), run_cyc, M_CYC)
q3 <- function(x) sprintf("median %.2f (2.5-97.5%%: %.2f-%.2f)", median(x), quantile(x, .025), quantile(x, .975))
cat("\nmean tau between densities (4 levels), across seeds: linear", q3(dl), "| cyclic", q3(dc), "\n")

## ---- position intervals over seeds x densities ----------------------------------------------
iv <- function(L) { P <- do.call(cbind, lapply(L, function(C) apply(C, 2, position)))
  data.frame(Method = rownames(P), median = apply(P, 1, median), lo = apply(P, 1, quantile, .025), hi = apply(P, 1, quantile, .975)) }
I <- rbind(cbind(Structure = "Linear", iv(SC)), cbind(Structure = "Cyclic", iv(SCc)))
write.csv(I, file.path(OUT, "position_intervals.csv"), row.names = FALSE)
cat("\nPositions over seeds and 4 densities (median, 2.5-97.5% range)\n"); print(I[order(I$Structure, I$median), ], row.names = FALSE)
saveRDS(list(SC = SC, RC = RC, SCc = SCc, RR = RR, SS = SS, D = D, Dc = Dc, dl = dl, dc = dc), file.path(OUT, "variability_raw.rds"))
