# Alternative representatives of the SAME most persistent H1 class: the representative returned by
# the persistence algorithm depends on the order of the simplices, so permuting the cells can
# return a different one ("perm"). Also PH recomputed on random 90% subsamples of cells ("sub").
#
# Filtration cap: maxscale = 5, as in the paper. A cap of 3.3 was tried first, but one class of the
# full data is still alive there; such a class is reported with death = cap and has NO
# representative. At 5 no class of the full data reaches the cap, and the run is not slower.
# Runs that still have a class at the cap are counted in the summary, not dropped.
# Each run is saved as soon as it finishes; finished runs are not repeated.
#
# Usage (from analysis/):
#   Rscript revision2/03a_altcycles.R check             full data: classes at the cap, time at 5
#   Rscript revision2/03a_altcycles.R run <K> <workers>  K permutations and K subsamples
#   Rscript revision2/03a_altcycles.R collect <K>        combine the runs and summarise
source("revision2/lib.R"); suppressMessages(library(TDA))
RUNS <- file.path(OUT, "alt_runs"); dir.create(RUNS, showWarnings = FALSE)
CAPS <- 5

ph_once <- function(idx, cap) {
  r <- ripsDiag(dist(cyc_X[idx, ]), maxdimension = 1, maxscale = cap, dist = "arbitrary",
                library = "Dionysus", location = TRUE)
  d <- r$diagram; one <- which(d[, 1] == 1)
  at_cap <- sum(d[one, 3] >= cap - 1e-8)
  b <- one[which.max(d[one, 3] - d[one, 2])]
  loc <- r$cycleLocation[[b]]
  list(cap = cap, at_cap = at_cap, birth = d[b, 2], death = d[b, 3],
       edges = if (length(loc)) matrix(idx[loc], ncol = 2) else NULL)
}
ph_cycle <- function(idx) {            # idx: cells, in the order given to ripsDiag
  for (cap in CAPS) { x <- ph_once(idx, cap); if (x$at_cap == 0) break }
  x$nedge <- if (is.null(x$edges)) 0L else nrow(x$edges)
  x$nodes <- if (is.null(x$edges)) NULL else order_edges(x$edges)   # NULL: not one simple closed loop
  x
}
one_run <- function(job) {
  f <- file.path(RUNS, sprintf("%s_%02d.rds", job$type, job$s))
  if (file.exists(f)) return(f)
  n <- nrow(cyc_X)
  if (job$type == "perm") { set.seed(job$s); idx <- sample(n) }
  else { set.seed(1000 + job$s); idx <- sort(sample(n, round(0.9 * n))) }
  t0 <- proc.time()[3]
  x <- tryCatch(ph_cycle(idx), error = function(e) list(error = conditionMessage(e)))
  x$sec <- unname(proc.time()[3] - t0); x$type <- job$type; x$s <- job$s
  saveRDS(x, f); f
}

args <- commandArgs(TRUE); mode <- if (length(args)) args[1] else "check"
K <- if (length(args) > 1) as.integer(args[2]) else 20L

if (mode == "check") {
  n <- seq_len(nrow(cyc_X))
  for (cap in c(3.3, 5)) {
    t0 <- proc.time()[3]; x <- ph_once(n, cap)
    cat(sprintf("cap %.1f: %.0f s, H1 classes at the cap: %d, birth %.4f, death %.4f, edges %d, same nodes as the paper: %s, peak R memory %.0f MB\n",
                cap, proc.time()[3] - t0, x$at_cap, x$birth, x$death, nrow(x$edges),
                setequal(order_edges(x$edges), cyc_L), sum(gc()[, 6])))
  }
}
if (mode == "run") {
  W <- if (length(args) > 2) as.integer(args[3]) else 3L
  jobs <- c(lapply(1:K, function(s) list(type = "perm", s = s)), lapply(1:K, function(s) list(type = "sub", s = s)))
  cl <- parallel::makePSOCKcluster(W)
  invisible(parallel::clusterEvalQ(cl, { source("revision2/lib.R"); suppressMessages(library(TDA)); NULL }))
  parallel::clusterExport(cl, c("RUNS", "CAPS", "ph_once", "ph_cycle", "one_run"))
  invisible(parallel::parLapplyLB(cl, jobs, function(j) one_run(j), chunk.size = 1))
  parallel::stopCluster(cl); mode <- "collect"
}
if (mode == "collect") {
  get_runs <- function(type) lapply(sprintf("%s/%s_%02d.rds", RUNS, type, 1:K), function(f) if (file.exists(f)) readRDS(f) else NULL)
  key <- function(v) paste(sort(v), collapse = "-")
  ref <- .rd[.one[which.max(.rd[.one, 3] - .rd[.one, 2])], 2:3]
  all <- list()
  for (type in c("perm", "sub")) {
    l <- get_runs(type); all[[type]] <- Filter(Negate(is.null), l); l <- all[[type]]
    err <- sapply(l, function(x) !is.null(x$error)); g <- l[!err]
    ok <- sapply(g, function(x) !is.null(x$nodes))
    cat("\n==", type, ": finished", length(l), "of", K, "; errors", sum(err), "\n")
    for (x in l[err]) cat("   error in run", x$s, ":", x$error, "\n")
    cat("caps used:", paste(names(table(sapply(g, `[[`, "cap"))), table(sapply(g, `[[`, "cap")), sep = " x", collapse = ", "),
        "; runs with a class still at the last cap:", sum(sapply(g, `[[`, "at_cap") > 0), "\n")
    cat("simple closed cycle:", sum(ok), "; no representative:", sum(sapply(g, `[[`, "nedge") == 0),
        "; not a simple closed loop:", sum(!ok & sapply(g, `[[`, "nedge") > 0), "\n")
    cat("same birth and death as the paper's class:",
        sum(sapply(g, function(x) max(abs(c(x$birth, x$death) - ref)) < 1e-6)), "\n")
    cat("distinct node sets among simple cycles:", length(unique(sapply(g[ok], function(x) key(x$nodes)))), "\n")
    cat("edges per cycle:", sapply(g, `[[`, "nedge"), "\nnodes shared with the paper's 15:", sapply(g[ok], function(x) sum(x$nodes %in% cyc_L)), "\n")
    cat("persistence:", round(sapply(g, function(x) x$death - x$birth), 2), "\n")
  }
  saveRDS(all, file.path(OUT, "alt_cycles.rds"))
}
