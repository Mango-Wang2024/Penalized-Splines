#!/usr/bin/env Rscript
# Continuous (time-expanded) mgcv check, mgcv side.
# Fits the same time-expanded design matrix as the package: the spline columns of
# every lag are already split into fixed (null space) and penalized columns with an
# identity penalty, so one paraPen term with one smoothing parameter over all lags
# is the package's model. REML as in the package.
#
#   Rscript continuous/scripts/reference.R continuous/data continuous/outputs
suppressPackageStartupMessages({ library(mgcv); library(Matrix) })
args <- commandArgs(trailingOnly = TRUE); stopifnot(length(args) == 2L)
inp <- args[1]; out <- args[2]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
tr <- read.csv(file.path(inp, "X_triplets.csv"))
y <- read.csv(file.path(inp, "y.csv"))$y
X <- as.matrix(sparseMatrix(i = tr$i, j = tr$j, x = tr$v, dims = c(length(y), max(tr$j))))
pen <- read.csv(file.path(inp, "penalized_columns.csv"))$column
Xf <- X[, -pen, drop = FALSE]; Z <- X[, pen, drop = FALSE]
fit <- gam(y ~ 0 + Xf + Z, paraPen = list(Z = list(diag(ncol(Z)))), method = "REML",
           control = gam.control(epsilon = 1e-12, newton = list(conv.tol = 1e-12, maxNstep = 5, maxHalf = 60)))
pkg <- read.csv(file.path(inp, "package_fit.csv"))
pf <- read.csv(file.path(inp, "package_fitted.csv"))$fitted
res <- data.frame(lambda_mgcv = fit$sp[[1]], lambda_package = pkg$lambda,
                  rel_lambda_diff = abs(fit$sp[[1]] - pkg$lambda) / fit$sp[[1]],
                  sigma2_mgcv = fit$sig2, sigma2_package = pkg$sigma2,
                  max_fitted_diff = max(abs(fitted(fit) - pf)), rows = length(y), columns = ncol(X))
write.csv(res, file.path(out, "comparison.csv"), row.names = FALSE)
print(res)
