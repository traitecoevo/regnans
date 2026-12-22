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

# ---- corners found in review of #118 -------------------------------------------

test_that("no stencil point is placed beyond a bound, by any margin", {
  ## a central step that would overshoot the bound by less than rounding
  ## slack still overshoots it: the stencil faces inward
  h <- c(0.01, 0.01)
  expect_identical(util_fd_sides(c(0.98 + 5e-13, 0), h, box[, 1], box[, 2]), c(-1L, 0L))
  expect_identical(util_fd_sides(c(0.5, -0.99 - 5e-13), h, box[, 1], box[, 2]), c(0L, 1L))
  ctrl <- derivative_control(list(d_gradient = 0.01 / (0.98 + 5e-13), eps_gradient = 0.01))
  rec <- recording()
  fd_fitness_gradient(rec$f, matrix(c(0.98 + 5e-13, 0.3), 1), ctrl, bounds = box)
  expect_true(inside(rec$seen(), tol = 0))
  rec <- recording()
  fd_fitness_hessian(rec$f, matrix(c(0.99, -1), 1), derivative_control(), bounds = box)
  expect_true(inside(rec$seen(), tol = 0))
  ## a centre a rounding error outside the bound is still held to the box
  expect_identical(util_fd_sides(c(0.99 + 1e-15, 0), h, box[, 1], box[, 2]), c(-1L, 0L))
})

test_that("each Richardson level of a one-sided gradient cancels the next power of the step", {
  ## a one-sided difference errs in h^2, h^3, h^4, ...: the factors are 4, 8, 16
  f <- function(P) exp(3 * P[, 1])
  bb <- rbind(x = c(lower = 0, upper = 1))
  err <- vapply(1:4, function(r) {
    ctrl <- derivative_control(list(d_gradient = 0.05, r_gradient = r))
    abs(as.numeric(fd_fitness_gradient(f, matrix(1, 1, 1), ctrl, bounds = bb)) - 3 * exp(3))
  }, numeric(1))
  expect_lt(err[2], err[1] / 30)
  expect_lt(err[3], err[2] / 60)
  expect_lt(err[4], err[3] / 120)
  ## and a central one, in h^2, h^4, ...: unchanged
  errc <- vapply(1:3, function(r) {
    ctrl <- derivative_control(list(d_gradient = 0.05, r_gradient = r))
    abs(as.numeric(fd_fitness_gradient(f, matrix(0.5, 1, 1), ctrl, bounds = bb)) - 3 * exp(1.5))
  }, numeric(1))
  expect_lt(errc[2], errc[1] / 1000)
  expect_lt(errc[3], errc[2] / 1000)
})

test_that("bounds are those of the community when the derivative is asked for", {
  ## the closures are built with the fitness function; a box narrowed since
  ## (community_viable_bounds()) is the one the stencil must stay inside
  comm <- community_start(bounds(x = c(-1, 1)), trait_scale = "linear", harness = harness_dd99()) |>
    community_add(trait_matrix(0.5, "x")) |>
    community_demography()
  seen <- NULL
  f <- comm$fitness_function
  comm$fitness_function <- function(y) {
    seen <<- c(seen, as.numeric(y))
    f(y)
  }
  comm$fitness_derivatives <- NULL
  comm <- fd_fill_fitness_derivatives(comm)
  comm$bounds["x", ] <- c(-1, 0.5)
  g <- community_fitness_gradient(comm)
  H <- community_fitness_hessian(comm)
  expect_lte(max(seen), 0.5)
  wide <- community_start(bounds(x = c(-1, 1)), trait_scale = "linear", harness = harness_dd99()) |>
    community_add(trait_matrix(0.5, "x")) |>
    community_demography()
  expect_equal(as.numeric(g), as.numeric(community_fitness_gradient(wide)), tolerance = 1e-5)
})

test_that("a box too narrow for a stencil is named by trait, and by resident, wherever it is met", {
  ## one trait: a point taken from a one-column matrix carries no name
  one <- boxed_community(0, lower = -5e-4, upper = 5e-4)
  expect_error(community_fitness_hessian(one), "on x are too narrow")
  expect_error(community_selection_gradient_jacobian(one), "on x are too narrow")
  b <- stencil_bounds(rbind(a = c(0, 1), b = c(2, 3)), derivative_control(), m = 2L)
  expect_identical(names(b$lower), c("a[1]", "a[2]", "b[1]", "b[2]"))
  expect_error(util_fd_sides(c(0.5, 0.5, 2.5, 2.999), c(0.01, 0.01, 0.01, 0.6), b$lower, b$upper),
               "on b\\[2\\] are too narrow")
})

test_that("residents and bounds stack in the same order: two traits, two residents", {
  ## stacked by trait, each trait's residents together: (a1, a2, b1, b2)
  b <- stencil_bounds(box, derivative_control(), m = 2L)
  expect_identical(unname(b$lower), c(0.2, 0.2, -1, -1))
  expect_identical(unname(b$upper), c(0.99, 0.99, 1, 1))
  ## resident 1 on a's upper bound, resident 2 on b's lower: only those two
  ## coordinates face inward, each the right way
  traits <- rbind(c(0.99, 0.3), c(0.5, -1))
  x <- as.numeric(traits)
  expect_identical(util_fd_sides(x, rep(0.01, 4), b$lower, b$upper), c(-1L, 0L, 0L, 1L))
  ## and a Jacobian over the stacked traits stays in the box and is right
  g <- function(u) {
    t <- matrix(u, 2, 2)
    c(smooth_g(t[1, ]), smooth_g(t[2, ]))[c(1, 3, 2, 4)]
  }
  seen <- NULL
  J <- util_jacobian(function(u) {
    seen <<- rbind(seen, u)
    g(u)
  }, x, lower = b$lower, upper = b$upper)
  expect_true(all(seen[, 1:2] <= 0.99 & seen[, 1:2] >= 0.2 & seen[, 3:4] <= 1 & seen[, 3:4] >= -1))
  expect_equal(J, oracle_jacobian(g, x), tolerance = 1e-4, ignore_attr = TRUE)
})

test_that("on a log trait scale the stencil is laid on the trait itself, inside its bounds", {
  lower <- 0.5
  upper <- 2
  fitness <- function(x_mut, x_res, n_res, pars) {
    if (any(x_mut < lower | x_mut > upper)) {
      stop("fitness asked for outside the bounds")
    }
    kn <- dd99_kernels(pars$sigma_C, pars$sigma_K, pars$x0, pars$K0)
    pars$r * (1 - as.numeric(kn$C(outer(x_mut, x_res, "-")) %*% n_res) / kn$K(x_mut))
  }
  pars <- list(r = 1, K0 = 500, x0 = 0, sigma_K = 1, sigma_C = 0.4)
  h <- harness_explicit(fitness = fitness,
                        equilibrium = function(x_res, pars) {
                          do.call(dd99_coalition_density,
                                  c(list(x = x_res), pars[c("sigma_C", "sigma_K", "x0", "K0")]))
                        },
                        pars = pars, trait_names = "x", label = "dd99_boxed_log")
  for (x in c(lower, upper)) {
    comm <- community_start(bounds(x = c(lower, upper)), trait_scale = "log", harness = h) |>
      community_add(trait_matrix(x, "x"), birth_rate = 100) |>
      community_demography()
    g <- community_fitness_gradient(comm)
    expect_equal(as.numeric(g), dd99_coalition_gradient(x), tolerance = 1e-4)
    expect_true(all(is.finite(community_fitness_hessian(comm))))
    expect_true(is.finite(community_selection_gradient_jacobian(comm)[1, 1]))
  }
})

test_that("residents close enough for an inward-facing stencil to merge them count as merged", {
  ## a central stencil reaches one step from a resident, so residents two
  ## steps apart are safe; one facing in from a bound reaches two, so a
  ## neighbour up to three steps away is not
  ctrl <- derivative_control()
  bnd <- bounds(x = c(-1, 1))
  x <- c(0.9975, 1)   # 2.5 steps of 1e-3 apart, the second on its bound
  expect_identical(nrow(residents_merged(x, 2L, 1L, ctrl, reach = 2)), 0L)
  expect_identical(nrow(residents_merged(x, 2L, 1L, ctrl, reach = 2, bounds = bnd)), 1L)
  ## away from the bound, and for the plain test of coincidence, nothing changes
  expect_identical(nrow(residents_merged(x - 0.5, 2L, 1L, ctrl, reach = 2, bounds = bnd)), 0L)
  expect_identical(nrow(residents_merged(x, 2L, 1L, ctrl, bounds = bnd)), 0L)
  expect_identical(nrow(residents_merged(x, 2L, 1L, derivative_control(list(respect_bounds = FALSE)),
                                         reach = 2, bounds = bnd)), 0L)
  ## so the canonical equation merges such a pair where it used to stop
  comm <- community_start(bnd, trait_scale = "linear",
                          harness = harness_dd99(x0 = 2, sigma_C = 0.4, sigma_K = 1))
  out <- community_canonical_equation(comm, x0 = trait_matrix(x, "x"),
                                      control = canonical_control(list(t_max = 5)))
  expect_true("merge" %in% out$events$event)
})

test_that("Richardson levels of the Hessian and Jacobian cancel the right power, central or one-sided", {
  ## three levels: a central difference's second pass takes the factor 16, a
  ## one-sided one's 8. With 4 at every pass the third level made a central
  ## estimate worse than the second.
  f <- function(P) exp(2 * P[, 1]) * cos(P[, 2])
  H <- function(p) exp(2 * p[1]) * matrix(c(4 * cos(p[2]), -2 * sin(p[2]), -2 * sin(p[2]), -cos(p[2])), 2)
  g <- function(p) exp(2 * p[1]) * c(2 * cos(p[2]), -sin(p[2]))
  J <- H
  lower <- c(0, -1)
  upper <- c(1, 1)
  for (p in list(c(0.5, 0.2), c(1, 0.2), c(1, -1))) {
    eh <- vapply(1:3, function(r) {
      max(abs(util_hessian(f, p, d = 0.1, eps = 0.1, r = r, lower = lower, upper = upper) - H(p)))
    }, numeric(1))
    expect_lt(eh[2], eh[1] / 8)
    expect_lt(eh[3], eh[2] / 8)
    ej <- vapply(1:3, function(r) {
      max(abs(util_jacobian(g, p, d = 0.1, eps = 0.1, r = r, lower = lower, upper = upper) - J(p)))
    }, numeric(1))
    expect_lt(ej[2], ej[1] / 8)
    expect_lt(ej[3], ej[2] / 8)
  }
  ## two levels, the default for the Hessian, are what they were, to the bit
  expect_identical(util_richardson(list(1.5, 1.25)), (4 * 1.25 - 1.5) / 3)
})
