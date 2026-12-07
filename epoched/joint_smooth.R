#!/usr/bin/env Rscript
# mgcv joint smooth for epoched EEG: one fit over all time points, y ~ s(time, x1).
# Usage: Rscript joint_smooth.R long.csv grid.csv out.csv k
#   long.csv: one row per epoch and time point (columns time, x1, y)
#   grid.csv: where to predict (columns time, x1); out.csv gets a column yhat added
suppressPackageStartupMessages(library(mgcv))
args <- commandArgs(trailingOnly = TRUE)
long <- read.csv(args[1]); grid <- read.csv(args[2]); k <- as.integer(args[4])

# s(time, x1) is isotropic: one unit of time counts as much as one unit of x1.
# So both are first scaled to [0, 1], otherwise the result depends on their units.
scale01 <- function(v, ref) (v - min(ref)) / diff(range(ref))
add_scaled <- function(d) transform(d, t01 = scale01(time, long$time), x01 = scale01(x1, long$x1))
long <- add_scaled(long)

# bam is mgcv's gam for large data (here 1999 epochs × 61 time points)
fit <- bam(y ~ s(t01, x01, k = k), data = long, method = "fREML")
grid$yhat <- as.numeric(predict(fit, newdata = add_scaled(grid)))
write.csv(grid, args[3], row.names = FALSE)
cat("edf", round(sum(fit$edf), 1), "of k =", k, "\n")
