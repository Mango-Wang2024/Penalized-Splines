#!/usr/bin/env Rscript
# mgcv reference for the package's continuous (time-expanded) fit of the tutorial data.
# Input (written by comparison.jl): the time-expanded design matrix X as binary triplets,
# the EEG y, and the penalized columns of each spline. In the package's X every spline's
# columns are already split into unpenalized columns and penalized columns with an identity
# penalty, so one paraPen term per spline (one smoothing parameter shared by all lags) is
# the package's model. bam with fREML maximizes the same REML criterion as gam, in blocks of rows.
#
#   Rscript reference_tutorial.R <input dir> <output dir>
suppressPackageStartupMessages({ library(mgcv); library(Matrix) })
args <- commandArgs(trailingOnly = TRUE); stopifnot(length(args) == 2L)
inp <- args[1]; out <- args[2]
meta <- readLines(file.path(inp, "meta.txt"))
dims <- as.numeric(strsplit(meta[1], " ")[[1]]); n <- dims[1]; p <- dims[2]; nnz <- dims[3]
pen <- lapply(strsplit(meta[-1], ","), as.integer)
con <- file(file.path(inp, "X.bin"), "rb")
I <- readBin(con, "integer", nnz, size = 4); J <- readBin(con, "integer", nnz, size = 4)
V <- readBin(con, "double", nnz); close(con)
y <- readBin(file.path(inp, "y.bin"), "double", n)
X <- sparseMatrix(i = I, j = J, x = V, dims = c(n, p)); rm(I, J, V)
fixed <- setdiff(seq_len(p), unlist(pen))
Xf <- as.matrix(X[, fixed]); Z1 <- as.matrix(X[, pen[[1]]]); Z2 <- as.matrix(X[, pen[[2]]]); rm(X); invisible(gc())
start <- Sys.time()
fit <- bam(y ~ 0 + Xf + Z1 + Z2, method = "fREML",
           paraPen = list(Z1 = list(diag(ncol(Z1))), Z2 = list(diag(ncol(Z2)))))
seconds <- as.numeric(Sys.time() - start, units = "secs")
coef <- numeric(p); coef[c(fixed, pen[[1]], pen[[2]])] <- coef(fit)
write.table(data.frame(spline = c("x1", "x2"), lambda = unname(fit$sp), sigma2 = fit$sig2, seconds = seconds),
            file.path(out, "mgcv_lambda.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(coef = coef), file.path(out, "mgcv_coef.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
