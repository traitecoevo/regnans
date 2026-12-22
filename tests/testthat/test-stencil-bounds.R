# Finite-difference stencils that stay inside the trait bounds.
#
# A resident on a bound used to send the model a trait outside the box: every
# stencil was central. Each coordinate's stencil now faces inward where the
# central one would leave the box, by second-order one-sided differences, and
# is the same central stencil as before, to the bit, wherever that fits.

smooth_f <- function(P) apply(P, 1, function(p) sin(p[1]) * exp(0.5 * p[2]) + p[1]^2 * p[2])
smooth_g <- function(p) c(cos(p[1]) * exp(0.5 * p[2]) + 2 * p[1] * p[2],
                          0.5 * sin(p[1]) * exp(0.5 * p[2]) + p[1]^2)
smooth_H <- function(p) {
  off <- 0.5 * cos(p[1]) * exp(0.5 * p[2]) + 2 * p[1]
  matrix(c(-sin(p[1]) * exp(0.5 * p[2]) + 2 * p[2], off, off, 0.25 * sin(p[1]) * exp(0.5 * p[2])), 2)
}
box <- rbind(a = c(0.2, 0.99), b = c(-1, 1))
colnames(box) <- c("lower", "upper")
corners <- list(c(0.99, 0.3), c(0.2, 1), c(0.99, -1), c(0.2, -1))

## f, recording every point it is asked for
recording <- function() {
  seen <- NULL
  list(f = function(P) {
         seen <<- rbind(seen, P)
         smooth_f(P)
       },
       seen = function() seen)
}
inside <- function(P, tol = 1e-12) {
  all(P[, 1] >= box[1, 1] - tol & P[, 1] <= box[1, 2] + tol &
      P[, 2] >= box[2, 1] - tol & P[, 2] <= box[2, 2] + tol)
}

test_that("a stencil faces into the box only where the central one would leave it", {
  h <- c(0.01, 0.01)
  expect_identical(util_fd_sides(c(0.5, 0), h, box[, 1], box[, 2]), c(0L, 0L))
  expect_identical(util_fd_sides(c(0.99, 0), h, box[, 1], box[, 2]), c(-1L, 0L))
  expect_identical(util_fd_sides(c(0.2, 1), h, box[, 1], box[, 2]), c(1L, -1L))
  ## within a step of a bound, not on it
  expect_identical(util_fd_sides(c(0.985, -0.995), h, box[, 1], box[, 2]), c(-1L, 1L))
  ## exactly a step away: the central stencil touches the bound and fits
  expect_identical(util_fd_sides(c(0.98, 0), h, box[, 1], box[, 2]), c(0L, 0L))
  ## no bounds, or infinite ones: central
  expect_identical(util_fd_sides(c(0.99, 1), h), c(0L, 0L))
  expect_identical(util_fd_sides(c(0.99, 1), h, c(-Inf, -Inf), c(Inf, Inf)), c(0L, 0L))
  expect_error(util_fd_sides(c(0.99, 1), h, box[, 1], 1), "one entry per coordinate")
  ## a point outside the box is not held to it: central, as before
  expect_identical(util_fd_sides(c(1.5, -3), h, box[, 1], box[, 2]), c(0L, 0L))
  expect_identical(fd_fitness_gradient(smooth_f, matrix(c(1.5, -3), 1), derivative_control(), bounds = box),
                   fd_fitness_gradient(smooth_f, matrix(c(1.5, -3), 1), derivative_control()))
})

test_that("a box too narrow for the stencil is refused, naming the trait", {
  expect_error(util_fd_sides(c(a = 0.5, b = 0), c(0.5, 0.01), box[, 1], box[, 2]),
               "bounds \\[0.2, 0.99\\] on a are too narrow")
  ## one-sided, but the box does not hold its reach
  expect_error(util_fd_sides(c(0.99, 0), c(0.3, 0.01), box[, 1], box[, 2], reach = 3), "too narrow")
  expect_silent(util_fd_sides(c(0.99, 0), c(0.3, 0.01), box[, 1], box[, 2], reach = 2))
})

test_that("gradient, Hessian and Jacobian on a bound match the analytic derivatives from inside the box", {
  ctrl <- derivative_control(list(d_gradient = 1e-3, eps_gradient = 1e-3))
  for (y in corners) {
    Y <- matrix(y, 1, dimnames = list(NULL, c("a", "b")))
    rec <- recording()
    g <- fd_fitness_gradient(rec$f, Y, ctrl, bounds = box)
    expect_equal(as.numeric(g), smooth_g(y), tolerance = 1e-6)
    H <- fd_fitness_hessian(rec$f, Y, ctrl, bounds = box)
    expect_equal(H, smooth_H(y), tolerance = 1e-6)
    expect_true(inside(rec$seen()))
    seen <- NULL
    J <- util_jacobian(NULL, y, lower = box[, 1], upper = box[, 2],
                       evaluate = function(points, step) {
                         seen <<- rbind(seen, do.call(rbind, points))
                         lapply(points, smooth_g)
                       })
    expect_equal(J, smooth_H(y), tolerance = 1e-5)
    expect_true(inside(seen))
  }
})

test_that("Richardson levels improve a one-sided gradient as they do a central one", {
  y <- c(0.99, 1)
  Y <- matrix(y, 1)
  err <- vapply(1:3, function(r) {
    ctrl <- derivative_control(list(d_gradient = 0.05, eps_gradient = 0.05, r_gradient = r))
    max(abs(as.numeric(fd_fitness_gradient(smooth_f, Y, ctrl, bounds = box)) - smooth_g(y)))
  }, numeric(1))
  expect_lt(err[2], err[1] / 4)
  expect_lt(err[3], err[2])
})

test_that("away from the bounds nothing changes, to the bit", {
  ctrl <- derivative_control()
  Y <- matrix(c(0.5, 0.3, 0.7, -0.4), 2, byrow = TRUE)
  expect_identical(fd_fitness_gradient(smooth_f, Y, ctrl, bounds = box),
                   fd_fitness_gradient(smooth_f, Y, ctrl))
  expect_identical(fd_fitness_hessian(smooth_f, Y[1, , drop = FALSE], ctrl, bounds = box),
                   fd_fitness_hessian(smooth_f, Y[1, , drop = FALSE], ctrl))
  expect_identical(util_jacobian(smooth_g, Y[1, ], lower = box[, 1], upper = box[, 2]),
                   util_jacobian(smooth_g, Y[1, ]))
})

test_that("respect_bounds = FALSE restores the central stencils everywhere", {
  expect_true(derivative_control()$respect_bounds)
  expect_error(derivative_control(list(respect_bounds = NA)), "TRUE or FALSE")
  plain <- derivative_control(list(respect_bounds = FALSE))
  Y <- matrix(c(0.99, 1), 1)
  rec <- recording()
  g <- fd_fitness_gradient(rec$f, Y, plain, bounds = box)
  expect_false(inside(rec$seen()))
  expect_identical(g, fd_fitness_gradient(smooth_f, Y, plain))
})

# ---- through a community ------------------------------------------------------
dd99_box_fitness <- function(lower, upper) {
  function(x_mut, x_res, n_res, pars) {
    if (any(x_mut < lower - 1e-12 | x_mut > upper + 1e-12)) {
      stop("fitness asked for outside the bounds")
    }
    kn <- dd99_kernels(pars$sigma_C, pars$sigma_K, pars$x0, pars$K0)
    pars$r * (1 - as.numeric(kn$C(outer(x_mut, x_res, "-")) %*% n_res) / kn$K(x_mut))
  }
}
dd99_boxed <- function(lower, upper) {
  pars <- list(r = 1, K0 = 500, x0 = 0, sigma_K = 1, sigma_C = 0.4)
  harness_explicit(fitness = dd99_box_fitness(lower, upper),
                   equilibrium = function(x_res, pars) {
                     do.call(dd99_coalition_density, c(list(x = x_res), pars[c("sigma_C", "sigma_K", "x0", "K0")]))
                   },
                   pars = pars, trait_names = "x", label = "dd99_boxed")
}
boxed_community <- function(x, lower = -1, upper = 0.7, ...) {
  community_start(bounds(x = c(lower, upper)), trait_scale = "linear",
                  harness = dd99_boxed(lower, upper), ...) |>
    community_add(trait_matrix(x, "x"), birth_rate = rep(100, length(x))) |>
    community_demography()
}

test_that("a resident on a bound has a gradient, a Hessian and a Jacobian, from a model undefined outside it", {
  ## the model refuses any trait outside the box, as plant refuses a_f8 >= 1
  comm <- boxed_community(0.7)
  g <- community_selection_gradient(comm)$selection_gradient
  expect_equal(as.numeric(g), dd99_coalition_gradient(0.7), tolerance = 1e-5)
  H <- community_fitness_hessian(comm)
  inner <- community_fitness_hessian(boxed_community(0.7, upper = 2))
  expect_equal(H, inner, tolerance = 1e-4)
  J <- community_selection_gradient_jacobian(comm)
  oracle <- oracle_jacobian(function(x) dd99_coalition_gradient(x), 0.7)
  expect_equal(as.numeric(J), as.numeric(oracle), tolerance = 1e-4)
  ## the old stencils step outside, which this model refuses
  plain <- boxed_community(0.7, derivative_control = list(respect_bounds = FALSE))
  expect_error(community_selection_gradient(plain), "outside the bounds")
})

test_that("two residents, one on a bound, are differentiated with a step that suits the other", {
  x <- c(-0.2, 0.7)
  comm <- boxed_community(x, derivative_control = list(d_gradient = 0.02, eps_gradient = 0.02))
  g <- community_selection_gradient(comm)$selection_gradient
  expect_equal(as.numeric(g), dd99_coalition_gradient(x), tolerance = 5e-3)
  J <- community_selection_gradient_jacobian(comm)
  oracle <- oracle_jacobian(function(z) dd99_coalition_gradient(z), x)
  expect_equal(unname(J[1:2, 1:2]), unname(oracle), tolerance = 1e-3)
  ## and by implicit differentiation of the equilibrium
  comm_i <- boxed_community(x, derivative_control = list(resident_jacobian = "implicit"))
  Ji <- community_selection_gradient_jacobian(comm_i)
  expect_equal(unname(Ji[1:2, 1:2]), unname(oracle), tolerance = 1e-3)
})
