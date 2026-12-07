# Print the corrected values that the manuscript text quotes. Run from analysis/.
S <- readRDS("revision2/out/scores.rds"); options(width = 220)
r <- function(d, lv) { x <- d[d$Level == lv, ]; x <- x[order(-x$SpatDistSpear), ]
  x[] <- lapply(x, function(v) if (is.numeric(v)) round(v, 3) else v); x }
cat("LINEAR 10%, aligned\n"); print(r(S$lin_glob, "10%"), row.names = FALSE)
cat("\nCYCLE 15 nodes, aligned\n"); print(r(S$cyc_glob, "15 nodes"), row.names = FALSE)
cat("\nCYCLE 10%: CrossingNorm and SpatDistSpear\n"); print(r(S$cyc_glob, "10%")[, c("Method", "SpatDistSpear", "CrossingNorm")], row.names = FALSE)
ch <- function(d, a, b, ms) sapply(ms, function(m) { x <- d[d$Level == a, ]; y <- d[d$Level == b, ]
  round(mean(y[[m]][match(x$Method, y$Method)] - x[[m]]), 3) })
m <- c("LenDistort","CurvRatio","SegVarRatio","SpatSimRatio","CurvSpear","SegLenSpear","SpatDistSpear","Smoothness","Coil","CrossingNorm")
cat("\nmean change across methods, linear 1% -> 10%:\n"); print(ch(S$lin_glob, "1%", "10%", c(m, "EndpointDisp", "Contact")))
cat("mean change across methods, cycle 15 nodes -> 10%:\n"); print(ch(S$cyc_glob, "15 nodes", "10%", c(m, "RadSpreadPres", "ContactCirc")))
cat("\nAgreement between the two structures (mean composite, Spearman):\n")
C <- readRDS("revision2/out/composites.rds"); p <- "PRIMARY: aligned, 12 metrics"
a <- rowMeans(C$L[[p]]); b <- rowMeans(C$C[[p]])[names(a)]; print(cor(a, b, method = "spearman"))
X <- list(linear = as.matrix(read.csv("topoae/linear_input.csv")), cyclic = as.matrix(read.csv("topoae/cyclic_input.csv")))
for (k in names(X)) { v <- prcomp(X[[k]])$sdev^2; cat(k, "variance in PC1, PC2, first two:", round(100 * c(v[1:2], sum(v[1:2])) / sum(v), 1), "%\n") }
ix <- NULL; cat("\nposition summary\n"); print(read.csv("revision2/out/positions_summary.csv"), row.names = FALSE)
