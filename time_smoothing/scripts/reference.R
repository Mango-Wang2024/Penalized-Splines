#!/usr/bin/env Rscript
# mgcv reference for t2 time smoothing: gamm with t2(x, lag) on the long table.
#
# The two marginals are those of UnfoldPenalizedSplines:
# - x: mgcv's cubic B-spline (bs="bs", m=c(3,2)) at the saved knots, centered over
#   the events by mgcv (absorb.cons), with its scaled curvature penalty;
# - lag: Unfold's FIR basis (one indicator per lag) with a second-difference penalty.
# The x marginal is already centered within each lag, so the t2 term gets no extra
# constraint. factor(lag) is Unfold's intercept ERP.
suppressPackageStartupMessages(library(mgcv))

smooth.construct.given.smooth.spec <- function(object, data, knots) {
  m <- object$xt
  object$X <- m$X[data[[object$term]], , drop = FALSE]
  object$S <- list(m$S)
  object$rank <- m$rank
  object$null.space.dim <- ncol(m$X) - m$rank
  object$bs.dim <- ncol(m$X)
  object$C <- matrix(0, 0, ncol(m$X))
  class(object) <- "given.smooth"
  object
}
Predict.matrix.given.smooth <- function(object, data) object$xt$X[data[[object$term]], , drop = FALSE]

fir <- function(lag, L) outer(lag, 0:(L - 1), "==") * 1
smooth.construct.fir.smooth.spec <- function(object, data, knots) {
  L <- object$xt$L
  D <- diff(diag(L), differences = 2)
  object$X <- fir(data[[object$term]], L)
  object$S <- list(crossprod(D))
  object$rank <- L - 2
  object$null.space.dim <- 2
  object$bs.dim <- L
  object$C <- matrix(0, 0, L)
  class(object) <- "fir.smooth"
  object
}
Predict.matrix.fir.smooth <- function(object, data) fir(data[[object$term]], object$xt$L)

# Row-wise Kronecker product: column (i, j) is A[, i] * B[, j].
rowkron <- function(A, B) A[, rep(seq_len(ncol(A)), each = ncol(B)), drop = FALSE] * B[, rep(seq_len(ncol(B)), ncol(A)), drop = FALSE]
# Split a penalty as UnfoldPenalizedSplines does: range U+ D+^(-1/2) first, then null U0.
split_penalty <- function(S, rank) {
  e <- eigen(S, symmetric = TRUE)
  list(range = e$vectors[, 1:rank] %*% diag(1 / sqrt(e$values[1:rank]), rank),
       null = e$vectors[, -(1:rank), drop = FALSE])
}

run <- function() {
  args <- commandArgs(trailingOnly = TRUE); stopifnot(length(args) == 2L)
  inputs <- args[1]; out <- args[2]
  if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE))) stop("Output directory is not empty")
  dir.create(out, recursive = TRUE)
  long <- read.csv(file.path(inputs, "long.csv"))
  knots <- scan(file.path(inputs, "knots_x.csv"), quiet = TRUE)
  L <- length(unique(long$lag)); k <- length(knots) - 4L
  events <- unique(long[, c("event", "x")]); stopifnot(all(events$event == seq_len(nrow(events))))
  xs <- smoothCon(s(x, bs = "bs", m = c(3, 2), k = k), data = events, knots = list(x = knots),
                  absorb.cons = TRUE, scale.penalty = TRUE)[[1]]
  xmargin <- list(X = xs$X, S = xs$S[[1]], rank = xs$rank)

  term <- t2(event, lag, bs = c("given", "fir"), xt = list(xmargin, list(L = L)))
  fit <- withCallingHandlers(
    gamm(y ~ 0 + factor(lag) + t2(event, lag, bs = c("given", "fir"), xt = list(xmargin, list(L = L))),
         data = long, method = "REML",
         control = list(niterEM = 0, msMaxIter = 200, msMaxEval = 1000, msTol = 1e-13, tolerance = 1e-10,
                        rel.tol = 1e-14, x.tol = 1e-12, sing.tol = 1e-25, returnObject = FALSE)),
    warning = function(w) stop(conditionMessage(w), call. = FALSE))
  sigma2 <- fit$lme$sigma^2
  fitted <- as.numeric(fitted(fit$lme))

  # mgcv rescales each marginal (nat.param, unit.fnorm), so each block's columns are
  # ours times c Q with Q orthogonal, and smoothCon scales each identity penalty by s.
  # mgcv's penalty sp * s * |u_mgcv|^2 equals lambda * |u_ours|^2 with lambda = sp * s / c^2.
  t2s <- smoothCon(term, data = long, absorb.cons = TRUE)[[1]]
  px <- split_penalty(xmargin$S, xmargin$rank)
  pt <- split_penalty(crossprod(diff(diag(L), differences = 2)), L - 2)
  Xx <- xmargin$X[long$event, ]; Ft <- fir(long$lag, L)
  ours <- list(x = rowkron(Xx %*% px$range, Ft %*% pt$null),
               time = rowkron(Xx %*% px$null, Ft %*% pt$range),
               `x × time` = rowkron(Xx %*% px$range, Ft %*% pt$range))
  labels <- c(rn = "x", nr = "time", rr = "x × time")
  rows <- list()
  for (j in seq_along(t2s$S)) {
    penalty <- labels[[names(t2s$S)[j]]]
    cols <- which(diag(t2s$S[[j]]) > 0)
    s <- unique(diag(t2s$S[[j]])[cols]); stopifnot(length(s) == 1L)
    stopifnot(max(abs(fit$gam$smooth[[1]]$S[[j]] - t2s$S[[j]])) < 1e-12 * s)
    Xo <- ours[[penalty]]; Xm <- t2s$X[, cols]
    stopifnot(ncol(Xo) == length(cols))
    M <- qr.solve(Xo, Xm)
    c2 <- mean(diag(crossprod(M)))
    span_error <- max(abs(Xo %*% M - Xm)) / max(abs(Xm))
    orthogonality_error <- max(abs(crossprod(M) / c2 - diag(ncol(M))))
    stopifnot(span_error < 1e-8, orthogonality_error < 1e-8)
    sp <- unname(fit$gam$sp[j])
    rows[[j]] <- data.frame(penalty = penalty, columns = length(cols), sp_mgcv = sp, penalty_scale = s,
                            column_scale2 = c2, lambda = sp * s / c2, r2 = sigma2 / (sp * s / c2), span_error = span_error,
                            orthogonality_error = orthogonality_error)
  }
  estimates <- do.call(rbind, rows)
  write.table(estimates, file.path(out, "estimates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(data.frame(key = c("sigma2", "rows", "fixed_columns"),
                         value = sprintf("%.17g", c(sigma2, nrow(long), length(fit$lme$coefficients$fixed)))),
              file.path(out, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.csv(data.frame(event = long$event, lag = long$lag, fitted = sprintf("%.17g", fitted)),
            file.path(out, "fitted.csv"), row.names = FALSE, quote = FALSE)
  write.table(data.frame(key = c("R", "mgcv", "nlme", "method"),
                         value = c(R.version.string, as.character(packageVersion("mgcv")),
                                   as.character(packageVersion("nlme")), "REML")),
              file.path(out, "versions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  print(estimates); cat("sigma2", sigma2, "\n")
}
run()
