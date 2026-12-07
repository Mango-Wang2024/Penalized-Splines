#!/usr/bin/env Rscript
# mgcv reference for epoched EEG: one REML fit per time point, as UnfoldPenalizedSplines does.
# Usage: Rscript reference.R long.csv knots.csv out.tsv
#   long.csv:  one row per epoch and time point (columns time, x1, x2, y)
#   knots.csv: the package's full knot vectors (columns x1, x2)
suppressPackageStartupMessages(library(mgcv))
args <- commandArgs(trailingOnly = TRUE)
long <- read.csv(args[1])
knots <- as.list(read.csv(args[2]))
k <- length(knots$x1) - 4

rows <- lapply(sort(unique(long$time)), function(t) {
  # mgcv warns "step failure" where λ runs to infinity (spline = straight line); that is expected
  fit <- suppressWarnings(gam(y ~ s(x1, bs = "bs", m = c(3, 2), k = k) + s(x2, bs = "bs", m = c(3, 2), k = k),
             data = long[long$time == t, ], knots = knots, method = "REML",
             # tight convergence: REML is flat for large λ, and mgcv's default stops early there
             control = gam.control(epsilon = 1e-12, newton = list(conv.tol = 1e-12, maxNstep = 5, maxHalf = 60))))
  data.frame(time = t, lambda_x1 = fit$sp[[1]], lambda_x2 = fit$sp[[2]], sigma2 = fit$sig2)
})
write.table(do.call(rbind, rows), args[3], sep = "\t", quote = FALSE, row.names = FALSE)
