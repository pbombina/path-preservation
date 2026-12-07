# Run the analysis chunks of the v07 code stage (everything before the first figure) and compare
# them with the standalone analysis (02_main.R). Run from analysis/.
f <- file.path(tempdir(), "v07.R")
invisible(knitr::purl("revision2/v07_code_stage.Rmd", output = f, documentation = 1, quiet = TRUE))
l <- readLines(f)
stop_at <- grep("fig1-reference", l)[1]
stopifnot(!is.na(stop_at))
writeLines(l[seq_len(stop_at - 1)], f)
pdf(NULL); source(f, echo = FALSE); invisible(dev.off())

S <- readRDS("revision2/out/scores.rds")
key <- function(d) paste(d$Method, d$Level)
a <- sweep_df; a$Level <- paste0(round(100 * a$pct), "%")
b <- S$lin_glob[match(key(a), key(S$lin_glob)), ]
cat("\nlinear: max |v07 - 02_main| =", max(abs(as.matrix(a[, M_LIN]) - as.matrix(b[, M_LIN]))), "\n")
a <- as.data.frame(cyc_sweep_df); a$Level <- as.character(a$Level)
b <- S$cyc_glob[match(key(a), key(S$cyc_glob)), ]; b$Contact <- b$ContactCirc
mc <- names(cyc_metric_direction)
cat("cyclic: max |v07 - 02_main| =", max(abs(as.matrix(a[, mc]) - as.matrix(b[, mc]))), "\n")
C <- readRDS("revision2/out/composites.rds")
pc1 <- function(df, lv, M) max(abs(df$Rank_Composite - M[cbind(df$Method, as.character(df[[lv]]))]))
cat("composite differences (linear, cyclic):", pc1(rank_df, "pct_label", C$L[["PRIMARY: aligned, 12 metrics"]]),
    pc1(cyc_rank_df, "Level", C$C[["PRIMARY: aligned, 12 metrics"]]), "\n")
cat("rho ends:", lin_rho, cyc_rho, " max position range:", max(lin_sum$PosRange), max(cyc_sum$PosRange), "\n")
cat("top/bottom separated? linear", cross_lin, "(", top_lin, "|", bot_lin, ") cyclic", cross_cyc, "(", top_cyc, "|", bot_cyc, ")\n\n")
cat("Invariant metrics used for TopoAE: linear", intersect(names(metric_direction), inv_metrics),
    "\n  cyclic", intersect(names(cyc_metric_direction), inv_metrics), "\n")
options(width = 200); print(format(tae_tab, digits = 3), row.names = FALSE)
cat("TopoAE better than AE, SpatDistSpear:", tae_better_sds, "of 6; invariant position:", tae_better_inv, "of 6\n")
cat("lin 12-metric position TopoAE", range(tt("TOPOAE", "LinPos")), "AE", range(tt("AE", "LinPos")),
    "| cyc TopoAE", range(tt("TOPOAE", "CycPos")), "AE", range(tt("AE", "CycPos")), "\n")
write.csv(tae_tab, "revision2/out/topoae_v07.csv", row.names = FALSE)
