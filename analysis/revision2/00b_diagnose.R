source("revision2/lib.R")
B <- as.matrix(readRDS("data/B_cells_1.Rds"))
cat("dim", dim(B), " max |RDS - csv|:", max(abs(B - cyc_X)), " storage:", typeof(B), "\n")
cat("column means of the cyclic data (is it centred?):", round(colMeans(B), 2), "\n\n")
cat("---- do.mds source ----\n"); print(Rdimtools::do.mds)
Y <- run_dr("MDS", B)
P <- prcomp(B)$x[, 1:2]
S <- B %*% svd(B, nu = 0, nv = 2)$v                  # uncentred SVD projection
cm <- cmdscale(dist(B), k = 2)                       # classical MDS
dd <- function(a, b) max(abs(dist(a) - dist(b)))
cat("\ncyclic MDS vs centred PCA:", dd(Y, P), " vs uncentred SVD:", dd(Y, S), "; cmdscale vs PCA:", dd(cm, P), "\n")
Yc <- run_dr("MDS", scale(B, scale = FALSE))
cat("do.mds on centred data vs PCA:", dd(Yc, P), "\n\n")

# exact reproduction using the RDS rather than the CSV copy
g <- seg_geom(B, cyc_L)
g0 <- cyc_g
for (lv in names(cyc_levels)) {
  a <- cyc_path(cyc_levels[[lv]], cyc_L, g); b <- cyc_path(cyc_levels[[lv]], cyc_L, g0)
  cat(lv, "same cells:", setequal(a, b), " same order:", identical(a, b), " positions differing:", if (length(a) == length(b)) sum(a != b) else NA, "\n")
}
old_c <- read.csv("cytof_loop_density_sweep.csv")
set.seed(42); emb <- list()
for (m in METHODS) emb[[m]] <- tryCatch(run_dr(m, B), error = function(e) { cat(m, "ERROR", conditionMessage(e), "\n"); NULL })
f <- c("LenDistort", "CurvRatio", "SegVarRatio"); r <- setdiff(M_CYC0, f)
for (m in METHODS) {
  o <- sapply(names(cyc_levels), function(lv) {
    ix <- cyc_path(cyc_levels[[lv]], cyc_L, g)
    v <- run_cyc(B[ix, ], emb[[m]][ix, ])
    old <- unlist(old_c[old_c$Method == m & old_c$Level == lv, M_CYC0])
    c(max(abs(v[r] - old[r])), max(abs(v[f] + old[f])))
  })
  cat(sprintf("%-8s max|new-sub| %.1e ; flipped-sign max %.1e\n", m, max(o[1, ]), max(o[2, ])))
}
saveRDS(emb, file.path(OUT, "cyc_emb_seed42.rds"))
cat("DVE sd:", apply(emb$DVE, 2, sd), " any NA:", anyNA(emb$DVE), "\n")
