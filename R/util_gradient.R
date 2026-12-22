# Internal finite-difference helpers.
#
# Vendored from richfitz/grader (gradient_points / gradient_extrapolate) so the
# package does not depend on that tiny, non-CRAN package. Reached only through
# R/derivatives.R, which decides whether a derivative comes from here or from
# the model.
#
# gradient_points() builds the set of evaluation points (a sequence of
# successively halved step sizes per dimension) needed for a central-difference
# estimate with optional Richardson extrapolation. gradient_extrapolate() turns
# the fitness values at those points into the gradient.

gradient_points <- function(x, eps = 1e-04, d = 1e-04, r = 4,
                            zero_tol = sqrt(.Machine$double.eps / 7e-07),
                            lower = NULL, upper = NULL) {
  v <- 2
  n <- length(x)
  h <- abs(d * x) + eps * (abs(x) < zero_tol)
  ## which way each coordinate's stencil faces: 0 central (x + h, x - h), or
  ## +1 / -1 one-sided into the box (x + s h, x + 2 s h) where the central one
  ## would leave it; see util_fd_sides()
  side <- util_fd_sides(x, h, lower, upper, reach = 2)
  pts <- vector("list", r * n)
  dim(pts) <- c(r, n)
  dx <- matrix(NA, r, n)
  j <- seq_len(n)
  for (k in seq_len(r)) {
    for (i in seq_len(n)) {
      dx_i <- h * (i == j)
      pts[[k, i]] <- if (side[[i]] == 0L) {
        rbind(x + dx_i, x - dx_i)
      } else {
        rbind(x + side[[i]] * dx_i, x + 2 * side[[i]] * dx_i)
      }
    }
    dx[k, ] <- 2 * h
    h <- h / v
  }
  ret <- do.call("rbind", pts)
  attr(ret, "dim_y") <- c(2L, r * n)
  attr(ret, "dx") <- dx
  attr(ret, "n") <- n
  attr(ret, "r") <- r
  attr(ret, "side") <- side
  class(ret) <- "gradient_points"
  ret
}

## `y0` is the value at the stencil's centre, which the one-sided differences
## need and the central ones do not.
gradient_extrapolate <- function(y, pts, y0 = NULL) {
  dx <- attr(pts, "dx")
  r <- attr(pts, "r")
  n <- attr(pts, "n")
  side <- attr(pts, "side")
  a <- (y[1, ] - y[2, ]) / dx
  if (!is.null(side) && any(side != 0L)) {
    if (is.null(y0) || !is.finite(y0)) {
      stop("gradient_extrapolate: a one-sided stencil needs the value at its centre")
    }
    ## second-order one-sided difference: s (4 f(x + s h) - f(x + 2 s h) - 3 f(x)) / 2h
    y1 <- matrix(y[1, ], r, n)
    y2 <- matrix(y[2, ], r, n)
    for (i in which(side != 0L)) {
      a[, i] <- side[[i]] * (4 * y1[, i] - y2[, i] - 3 * y0) / dx[, i]
    }
  }
  ## a central difference errs in even powers of the step (h^2, h^4, ...), a
  ## one-sided one in every power from the second (h^2, h^3, ...), so halving
  ## the step cancels the leading term with the factor 4^m for the one and
  ## 2^(m + 1) for the other
  onesided <- if (is.null(side)) rep(FALSE, n) else side != 0L
  for (m in seq_len(r - 1L)) {
    factor <- ifelse(onesided, 2^(m + 1L), 4^m)
    a_next <- matrix(NA, r - m, n)
    for (i in seq_len(nrow(a_next))) {
      a_next[i, ] <- (a[i + 1L, ] * factor - a[i, ]) / (factor - 1)
    }
    a <- a_next
  }
  drop(a)
}

## Which way each coordinate's stencil faces, given bounds on the coordinates.
## 0 is the central stencil, used wherever x - h and x + h are both inside
## [lower, upper]. Where the central stencil would leave the box the stencil
## faces inward instead: +1 (forward, from a lower bound) or -1 (backward, from
## an upper bound), reaching `reach` steps into the box (2 for a first
## derivative, 3 for a second). The step is never shrunk to fit: a step cut to
## the distance from a bound can be arbitrarily small, which puts the model's
## noise over it. A box too narrow for either stencil is an error.
## NULL bounds mean none, and every stencil is central; so is the stencil of
## a point that is itself outside the box.
util_fd_sides <- function(x, h, lower = NULL, upper = NULL, reach = 2, refuse = TRUE) {
  n <- length(x)
  side <- integer(n)
  if (is.null(lower) && is.null(upper)) {
    return(side)
  }
  ## the coordinates' names, for the error below: the point's own, or
  ## failing that the bounds' (stencil_bounds() names them by trait)
  nms <- names(x)
  if (is.null(nms)) nms <- names(lower)
  if (is.null(nms)) nms <- names(upper)
  lower <- if (is.null(lower)) rep(-Inf, n) else as.numeric(lower)
  upper <- if (is.null(upper)) rep(Inf, n) else as.numeric(upper)
  if (length(lower) != n || length(upper) != n) {
    stop("util_fd_sides: bounds must have one entry per coordinate")
  }
  ## a point on the bound itself is inside the box, to rounding: a trait
  ## carried through a transform and back can sit a rounding error outside
  slack <- 1e-12 * pmax(1, abs(x))
  ## a point already outside the box is not being held to it by its caller
  ## (the canonical equation follows a runaway trait past the bounds), and is
  ## differenced centrally, as it always was
  within <- x >= lower - slack & x <= upper + slack
  ## the slack is for where the centre is, not for where a stencil may go: no
  ## point of a stencil is placed outside the bounds by any margin
  over <- within & x + h > upper
  under <- within & x - h < lower
  side[over & !under] <- -1L
  side[under & !over] <- 1L
  narrow <- (over & under) |
    (side == -1L & x - reach * h < lower) |
    (side == 1L & x + reach * h > upper)
  if (any(narrow) && refuse) {
    i <- which(narrow)[[1L]]
    nm <- nms[i]
    stop(sprintf(paste0("The bounds [%g, %g] on %s are too narrow for a finite-difference ",
                        "stencil of step %g at %g; reduce the step in derivative_control()"),
                 lower[i], upper[i],
                 if (is.null(nm) || is.na(nm) || !nzchar(nm)) sprintf("coordinate %d", i) else nm,
                 h[i], x[i]), call. = FALSE)
  }
  side
}

## One-dimensional stencils on a unit step, as offsets and weights: the
## derivative is sum(weight * f(x + offset * h)) / h^order. Central where
## side is 0, one-sided into the box otherwise; all second-order accurate.
util_fd_stencil <- function(side, order = 1L) {
  if (order == 1L) {
    if (side == 0L) list(offset = c(-1, 1), weight = c(-0.5, 0.5))
    else list(offset = side * c(0, 1, 2), weight = side * c(-1.5, 2, -0.5))
  } else {
    if (side == 0L) list(offset = c(-1, 0, 1), weight = c(1, -2, 1))
    else list(offset = side * c(0, 1, 2, 3), weight = c(2, -5, 4, -1))
  }
}

## Step sizes used by the second-order helpers below. Same convention as
## gradient_points(): relative step `d` on each coordinate, falling back to the
## absolute step `eps` for coordinates that are (numerically) zero -- which is
## the usual case for the toy harnesses, whose singular strategies sit at 0.
util_fd_step <- function(x, d, eps,
                         zero_tol = sqrt(.Machine$double.eps / 7e-07)) {
  h <- abs(d * x) + eps * (abs(x) < zero_tol)
  if (any(h <= 0)) {
    stop("Non-positive finite-difference step; increase `eps`")
  }
  h
}

## The smallest step of a stencil relative to the coordinate it moves: `d`,
## or `eps` at a coordinate that is (numerically) zero, where the absolute
## step stands in for a relative one; halved at each further Richardson level.
util_fd_relative_step <- function(x, d, eps, r = 1L,
                                  zero_tol = sqrt(.Machine$double.eps / 7e-07)) {
  min(ifelse(abs(x) < zero_tol, eps, d)) / 2^(r - 1L)
}

## Richardson extrapolation over a list of estimates computed at successively
## halved step sizes (all O(h^2) accurate), as in gradient_extrapolate(). A
## central difference errs in even powers of the step, so pass m cancels its
## leading term with the factor 4^m; an entry that involves a one-sided
## stencil (`onesided`, one value or an array the shape of an estimate) errs
## in every power from the second, and takes 2^(m + 1).
util_richardson <- function(est, onesided = FALSE) {
  m <- 0L
  while (length(est) > 1L) {
    m <- m + 1L
    factor <- ifelse(onesided, 2^(m + 1L), 4^m)
    nxt <- vector("list", length(est) - 1L)
    for (i in seq_along(nxt)) {
      nxt[[i]] <- (factor * est[[i + 1L]] - est[[i]]) / (factor - 1)
    }
    est <- nxt
  }
  est[[1L]]
}

##' Hessian of a scalar function by central differences.
##'
##' Companion to \code{gradient_points()}/\code{gradient_extrapolate()}: the
##' second-order analogue used by \code{\link{community_classify_singularity}}
##' to get the curvature of invasion fitness in the mutant direction. All
##' evaluation points are assembled first and \code{f} is called \emph{once},
##' because a community's \code{fitness_function} is vectorised over mutants
##' (one SCM mutant sweep against a cached resident environment) and calling it
##' per point would be far slower.
##'
##' Diagonal entries use the standard three-point second difference and
##' off-diagonals the four-point mixed difference; both are O(h^2), so estimates
##' at \code{r} successively halved steps are combined by Richardson
##' extrapolation.
##'
##' @title Finite-difference Hessian
##' @param f Function taking a matrix of points (one per row) and returning a
##' numeric vector of values.
##' @param x Point at which to evaluate the Hessian.
##' @param d Relative step size.
##' @param eps Absolute step size, used for coordinates that are ~0.
##' @param r Number of successively halved step sizes to extrapolate over
##' (\code{r = 1} disables extrapolation).
##' @return A symmetric \code{length(x)} by \code{length(x)} matrix.
##' @author Daniel Falster
##' @noRd
util_hessian <- function(f, x, d = 1e-3, eps = 1e-3, r = 2L, lower = NULL, upper = NULL) {
  nms <- names(x)
  x <- as.numeric(x)
  n <- length(x)
  h0 <- util_fd_step(x, d, eps)
  hs <- lapply(seq_len(r), function(k) h0 / 2^(k - 1L))
  side <- util_fd_sides(stats::setNames(x, nms), h0, lower, upper, reach = 3)
  if (any(side != 0L)) {
    return(util_hessian_sided(f, x, hs, side))
  }

  unit <- diag(1, n)

  ## Points: the centre once, then per level the +/- pairs (diagonal) and the
  ## four-point stencils (off-diagonal).
  pts <- list(x)
  for (h in hs) {
    for (i in seq_len(n)) {
      for (j in seq_len(i)) {
        hi <- h[i] * unit[i, ]
        if (i == j) {
          pts <- c(pts, list(x + hi, x - hi))
        } else {
          hj <- h[j] * unit[j, ]
          pts <- c(pts, list(x + hi + hj, x + hi - hj,
                             x - hi + hj, x - hi - hj))
        }
      }
    }
  }

  P <- do.call(rbind, pts)
  y <- as.numeric(f(P))
  if (length(y) != nrow(P)) {
    stop("util_hessian: `f` must return one value per row of its argument")
  }
  if (!all(is.finite(y))) {
    stop("util_hessian: non-finite fitness at a finite-difference point")
  }

  y0 <- y[[1L]]
  pos <- 1L
  est <- vector("list", r)
  for (k in seq_len(r)) {
    h <- hs[[k]]
    H <- matrix(NA_real_, n, n)
    for (i in seq_len(n)) {
      for (j in seq_len(i)) {
        if (i == j) {
          H[i, i] <- (y[pos + 1L] - 2 * y0 + y[pos + 2L]) / (h[i] * h[i])
          pos <- pos + 2L
        } else {
          H[i, j] <- H[j, i] <-
            (y[pos + 1L] - y[pos + 2L] - y[pos + 3L] + y[pos + 4L]) /
            (4 * h[i] * h[j])
          pos <- pos + 4L
        }
      }
    }
    est[[k]] <- H
  }

  util_richardson(est)
}

##' Jacobian of a vector-valued function by central differences.
##'
##' Used by \code{\link{community_classify_singularity}} for the derivative of
##' the selection gradient with respect to the resident trait(s) --- the
##' convergence-stability condition. Unlike \code{\link{util_hessian}} each
##' evaluation here is expensive (one demographic equilibrium solve per point),
##' so \code{g} is called point by point and \code{r = 1} (a plain central
##' difference, \code{2 * length(x)} evaluations) is the default.
##'
##' Every point of every level is built first and handed to \code{evaluate} in
##' one call, so a caller whose points can be solved apart (in parallel) can
##' do so; by default they are evaluated one after another, each level's
##' columns in turn, the step up before the step down. \code{evaluate} is also
##' given the stencil's smallest relative step, so that a caller whose
##' \code{g} is itself the result of a solve can solve each point to a
##' tolerance in proportion to it: an error in \code{g} enters the Jacobian
##' divided by the step.
##'
##' @title Finite-difference Jacobian
##' @param g Function taking a numeric vector and returning a numeric vector.
##' @param x Point at which to evaluate the Jacobian.
##' @param d Relative step size.
##' @param eps Absolute step size, used for coordinates that are ~0.
##' @param r Number of successively halved step sizes to extrapolate over.
##' @param evaluate Function taking the list of stencil points, in that order,
##' and the stencil's smallest relative step (\code{util_fd_relative_step()}),
##' and returning the list of \code{g} at each point.
##' @return A matrix with \code{J[i, j] = d g_i / d x_j}.
##' @author Daniel Falster
##' @noRd
## The Hessian where some coordinate's stencil faces into the box
## (util_fd_sides()): diagonal entries from the second-derivative stencil of
## that coordinate, off-diagonal entries from the product of the two
## first-derivative stencils. With every stencil central this is the formula
## of util_hessian(), which keeps its own code so that interior Hessians are
## unchanged to the bit.
util_hessian_sided <- function(f, x, hs, side) {
  n <- length(x)
  unit <- diag(1, n)
  first <- lapply(side, util_fd_stencil, order = 1L)
  second <- lapply(side, util_fd_stencil, order = 2L)
  pts <- list()
  terms <- list()
  add <- function(p) {
    pts[[length(pts) + 1L]] <<- p
    length(pts)
  }
  for (k in seq_along(hs)) {
    h <- hs[[k]]
    for (i in seq_len(n)) {
      for (j in seq_len(i)) {
        if (i == j) {
          s <- second[[i]]
          idx <- vapply(s$offset, function(o) add(x + o * h[i] * unit[i, ]), integer(1))
          terms[[length(terms) + 1L]] <- list(k = k, i = i, j = j, idx = idx,
                                              w = s$weight / (h[i] * h[i]))
        } else {
          si <- first[[i]]
          sj <- first[[j]]
          grid <- expand.grid(a = seq_along(si$offset), b = seq_along(sj$offset))
          idx <- vapply(seq_len(nrow(grid)), function(q) {
            add(x + si$offset[grid$a[q]] * h[i] * unit[i, ] + sj$offset[grid$b[q]] * h[j] * unit[j, ])
          }, integer(1))
          terms[[length(terms) + 1L]] <- list(k = k, i = i, j = j, idx = idx,
                                              w = si$weight[grid$a] * sj$weight[grid$b] / (h[i] * h[j]))
        }
      }
    }
  }
  P <- do.call(rbind, pts)
  y <- as.numeric(f(P))
  if (length(y) != nrow(P)) {
    stop("util_hessian: `f` must return one value per row of its argument")
  }
  if (!all(is.finite(y))) {
    stop("util_hessian: non-finite fitness at a finite-difference point")
  }
  est <- lapply(seq_along(hs), function(k) matrix(NA_real_, n, n))
  for (t in terms) {
    v <- sum(t$w * y[t$idx])
    est[[t$k]][t$i, t$j] <- v
    est[[t$k]][t$j, t$i] <- v
  }
  ## an entry is one-sided if the stencil of either of its coordinates is
  util_richardson(est, onesided = outer(side != 0L, side != 0L, "|"))
}

util_jacobian <- function(g, x, d = 1e-3, eps = 1e-3, r = 1L,
                          evaluate = function(points, step) lapply(points, g),
                          lower = NULL, upper = NULL) {
  nms <- names(x)
  x <- as.numeric(x)
  n <- length(x)
  h0 <- util_fd_step(x, d, eps)
  unit <- diag(1, n)
  side <- util_fd_sides(stats::setNames(x, nms), h0, lower, upper, reach = 2)
  if (any(side != 0L)) {
    return(util_jacobian_sided(x, h0, r, side, evaluate,
                               util_fd_relative_step(x, d, eps, r)))
  }

  h <- lapply(seq_len(r), function(k) h0 / 2^(k - 1L))
  points <- list()
  for (k in seq_len(r)) {
    for (j in seq_len(n)) {
      hj <- h[[k]][j] * unit[j, ]
      points <- c(points, list(x + hj, x - hj))
    }
  }
  values <- lapply(evaluate(points, util_fd_relative_step(x, d, eps, r)), as.numeric)

  est <- vector("list", r)
  pos <- 0L
  for (k in seq_len(r)) {
    J <- matrix(NA_real_, length(values[[1L]]), n)
    for (j in seq_len(n)) {
      J[, j] <- (values[[pos + 1L]] - values[[pos + 2L]]) / (2 * h[[k]][j])
      pos <- pos + 2L
    }
    est[[k]] <- J
  }

  util_richardson(est)
}

## The Jacobian where some coordinate's stencil faces into the box
## (util_fd_sides()): those columns by the second-order one-sided difference
## s (4 g(x + s h) - g(x + 2 s h) - 3 g(x)) / 2h, the others by the central
## difference of util_jacobian(). The centre is evaluated once, last.
util_jacobian_sided <- function(x, h0, r, side, evaluate, step) {
  n <- length(x)
  unit <- diag(1, n)
  h <- lapply(seq_len(r), function(k) h0 / 2^(k - 1L))
  points <- list()
  for (k in seq_len(r)) {
    for (j in seq_len(n)) {
      hj <- h[[k]][j] * unit[j, ]
      points <- c(points, if (side[[j]] == 0L) list(x + hj, x - hj)
                          else list(x + side[[j]] * hj, x + 2 * side[[j]] * hj))
    }
  }
  points <- c(points, list(x))
  values <- lapply(evaluate(points, step), as.numeric)
  v0 <- values[[length(values)]]

  est <- vector("list", r)
  pos <- 0L
  for (k in seq_len(r)) {
    J <- matrix(NA_real_, length(v0), n)
    for (j in seq_len(n)) {
      v1 <- values[[pos + 1L]]
      v2 <- values[[pos + 2L]]
      J[, j] <- if (side[[j]] == 0L) {
        (v1 - v2) / (2 * h[[k]][j])
      } else {
        side[[j]] * (4 * v1 - v2 - 3 * v0) / (2 * h[[k]][j])
      }
      pos <- pos + 2L
    }
    est[[k]] <- J
  }
  ## column j is one-sided where coordinate j's stencil is
  util_richardson(est, onesided = matrix(side != 0L, length(v0), n, byrow = TRUE))
}
