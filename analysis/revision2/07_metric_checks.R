# Checks for the metric definitions (Reviewer 2, comment 8). Run after 02_main.R, from analysis/
#  (1) the submitted scoring still uses the package's own Contact and matches the submitted CSVs;
#  (2) share of the entries selected by the package's Contact that are zero diagonal entries;
#  (3) how much the corrected Contact changes the Contact ranks, the composites and the positions;
#  (4) Smoothness: the number of points in the loess window, and the alternative spans.
source("revision2/lib.R"); options(width = 200)
S <- readRDS(file.path(OUT, "scores.rds")); C <- readRDS(file.path(OUT, "composites.rds"))
P_ <- "PRIMARY: aligned, 12 metrics"

## (1) submitted values -------------------------------------------------------------------------
ol <- read.csv("cava_pct_sweep_metrics.csv"); oc <- read.csv("cytof_loop_density_sweep.csv")
i <- match(paste(S$lin_raw$Method, S$lin_raw$Level), paste(ol$Method, paste0(round(100 * ol$pct), "%")))
j <- match(paste(S$cyc_rawsub$Method, S$cyc_rawsub$Level), paste(oc$Method, oc$Level))
stopifnot(!anyNA(i), !anyNA(j))
cat("Contact, submitted minus recomputed (max abs): path, all 10 densities", max(abs(S$lin_raw$ContactPkg - ol$Contact[i])),
    "; cycle by level (the explicit tie order can change the path):\n")
print(signif(tapply(abs(S$cyc_rawsub$ContactPkg - oc$Contact[j]), factor(S$cyc_rawsub$Level, names(cyc_levels)), max), 2))
d1 <- max(abs(S$lin_raw$ContactDiag - S$lin_raw$ContactPkg))
cat("diag = TRUE reproduces the package function on the open path (max difference):", d1, "\n"); stopifnot(d1 < 1e-12)

## (2) diagonal entries -------------------------------------------------------------------------
share <- function(X, ix) { ed <- as.matrix(dist(X[ix, ])); s <- ed < quantile(ed, .1); c(n = length(ix), selected = sum(s), diagonal = sum(diag(s)), share = round(mean(which(s, arr.ind = TRUE)[, 1] == which(s, arr.ind = TRUE)[, 2]), 3)) }
cat("\nZero diagonal entries among those the package's Contact selects (original space)\n")
print(rbind(t(sapply(setNames(pct_grid, paste("path", 100 * pct_grid)), function(p) share(lin_X, build_idex(p)))),
            t(sapply(cyc_levels, function(q) share(cyc_X, cyc_path(q, cyc_L, cyc_g))))))

## (3) effect of the corrected Contact ----------------------------------------------------------
for (k in c("L", "C")) {
  d <- if (k == "L") S$lin_glob else S$cyc_glob; new <- if (k == "L") "Contact" else "ContactCirc"
  lv <- unique(d$Level)
  r <- sapply(lv, function(l) { x <- d[d$Level == l, ]; cor(rank1(x[[new]], new), rank1(x$ContactDiag, new), method = "kendall") })
  A <- C[[k]][[P_]]; B <- C[[k]][["Aligned, Contact with zero diagonal"]]
  cat("\n", k, ": tau between Contact ranks with and without the diagonal, by density\n"); print(round(r, 2))
  cat("largest change in a position at any density:", max(abs(apply(A, 2, position) - apply(B, 2, position))),
      "; in mean-composite position:", max(abs(position(rowMeans(A)) - position(rowMeans(B)))), "\n")
}

## (4) Smoothness span --------------------------------------------------------------------------
ns <- c(sapply(pct_grid, function(p) length(build_idex(p))), sapply(cyc_levels, function(q) length(cyc_path(q, cyc_L, cyc_g))))
cat("\npoints in the package's loess window (n, points):\n"); print(rbind(n = ns, points = round(ns * pmax(.1, 10 / ns), 1)))
bad <- sapply(S, function(d) colSums(!is.finite(as.matrix(d[, -(1:3)]))))
cat("non-finite values by column (all score sets):\n"); print(Filter(length, lapply(bad, function(b) b[b > 0])))

## summary --------------------------------------------------------------------------------------
st <- read.csv(file.path(OUT, "stability_by_composite.csv"))
keep <- c("Submitted: raw, 12 metrics, Coil high", P_, "Aligned, Contact with zero diagonal", "Aligned, crossings per eligible pair",
          "Aligned, Smoothness: 10-point span", "Aligned, Smoothness: fixed-share span", "Aligned, linear (not circular) Contact",
          "Scale-invariant only", "Ordering only")
cat("\n"); print(format(st[st$Composite %in% keep, c(1:2, 3:8, 11, 13)], digits = 3), row.names = FALSE)
