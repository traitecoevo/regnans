# A landscape of sites that share seed (harness_landscape), tested on a model
# with closed forms: on a site of kind j a strategy x multiplies by
# exp(r_j(x) - a n), with n the residents' total seed rain there and
# r_j(x) = r0_j - (x - theta_j)^2.

landscape_toy_site <- function(r0, theta, a = 0.01) {
  harness_explicit(
    fitness = function(x_mut, x_res, n_res, pars) {
      pars$r0 - (x_mut - pars$theta)^2 - pars$a * sum(n_res)
    },
    equilibrium = function(x_res, pars) (pars$r0 - (x_res - pars$theta)^2) / pars$a,
    pars = list(r0 = r0, theta = theta, a = a), trait_names = "x", label = "toy")
}
landscape_toy <- function(local, share = c(0.5, 0.5), r0 = c(1, 0.6), theta = c(0.5, -0.5),
                          eps = 1e-12) {
  h <- harness_landscape(list(landscape_toy_site(r0[1], theta[1]), landscape_toy_site(r0[2], theta[2])),
                         share = share, local = local)
  community_start(bounds(x = c(-3, 3)), trait_scale = "linear", harness = h,
                  demography_control = demographic_step_control(
                    list(equilibrium_eps = eps, equilibrium_nsteps = 5000)))
}
landscape_toy_solve <- function(local, x, ...) {
  landscape_toy(local, ...) |>
    community_add(trait_matrix(x, "x"), birth_rate = 50) |>
    community_demography()
}
r_site <- function(x, r0 = c(1, 0.6), theta = c(0.5, -0.5)) r0 - (x - theta)^2

test_that("a landscape is solved by its own solver and says so", {
  comm <- landscape_toy(0.3)
  expect_equal(comm$demography_control$equilibrium_solver_name, "model")
  expect_true(harness_provides(comm$harness, "equilibrium"))
  expect_error(harness_landscape(list(landscape_toy_site(1, 0)), share = c(0.5, 0.5)), "one positive share")
  expect_error(harness_landscape(list(landscape_toy_site(1, 0)), local = 1.2), "between 0 and 1")
  wrong <- community_start(bounds(x = c(-3, 3)), trait_scale = "linear",
                           harness = harness_landscape(list(landscape_toy_site(1, 0), landscape_toy_site(1, 0))),
                           demography_control = demographic_step_control(
                             list(equilibrium_solver_name = "equilibrium_iteration"))) |>
    community_add(trait_matrix(0.1, "x"), birth_rate = 50)
  expect_error(community_demography(wrong), "solved by its own iteration")
})

test_that("with full mixing every site receives the same seed rain, and fitness is the mean over sites", {
  x <- 0.2
  q <- c(0.3, 0.7)
  comm <- landscape_toy_solve(0, x, share = q)
  expect_true(attr(comm, "converged"))
  n <- log(sum(q * exp(r_site(x)))) / 0.01
  expect_equal(as.numeric(comm$birth_rate), n, tolerance = 1e-9)
  b <- comm$model_support$landscape$birth_rate
  expect_equal(as.numeric(b), c(n, n), tolerance = 1e-9)
  expect_equal(as.numeric(comm$resident_fitness), 0, tolerance = 1e-9)
  y <- c(-1, 0, 0.5, 1)
  expect_equal(comm$fitness_function(y),
               vapply(y, function(v) log(sum(q * exp(r_site(v)))), 1) - log(sum(q * exp(r_site(x)))),
               tolerance = 1e-9)
})

test_that("with no mixing each kind of site is its own population", {
  x <- 0.2
  comm <- landscape_toy_solve(1, x)
  b <- comm$model_support$landscape$birth_rate
  expect_equal(as.numeric(b), r_site(x) / 0.01, tolerance = 1e-9)
  expect_equal(as.numeric(comm$birth_rate), mean(r_site(x)) / 0.01, tolerance = 1e-9)
  y <- c(-0.5, 0.6)
  expect_equal(comm$fitness_function(y),
               vapply(y, function(v) max(r_site(v) - r_site(x)), 1), tolerance = 1e-9)
})

test_that("identical sites give the single site's answer at any mixing", {
  x <- 0.4
  for (local in c(0, 0.35, 0.9, 1)) {
    comm <- landscape_toy_solve(local, x, r0 = c(1, 1), theta = c(0, 0), share = c(0.2, 0.8))
    expect_equal(as.numeric(comm$birth_rate), (1 - x^2) / 0.01, tolerance = 1e-9)
    expect_equal(comm$fitness_function(c(0, 0.7)), c(x^2, x^2 - 0.49), tolerance = 1e-9)
  }
})

test_that("with partial mixing the equilibrium and fitness match the map iterated by hand", {
  x <- 0.2
  q <- c(0.4, 0.6)
  m <- 0.6
  comm <- landscape_toy_solve(m, x, share = q)
  expect_true(attr(comm, "converged"))
  b <- c(50, 50)
  for (i in 1:20000) {
    R <- b * exp(r_site(x) - 0.01 * b)
    b <- m * R + (1 - m) * sum(q * R)
  }
  expect_equal(as.numeric(comm$model_support$landscape$birth_rate), b, tolerance = 1e-8)
  expect_equal(as.numeric(comm$birth_rate), sum(q * b), tolerance = 1e-8)
  # the good site exports seed and the poor one imports it
  R <- b * exp(r_site(x) - 0.01 * b)
  expect_gt(R[1], b[1])
  expect_lt(R[2], b[2])
  expect_equal(as.numeric(comm$resident_fitness), 0, tolerance = 1e-8)
  fit <- function(y) {
    w <- exp(r_site(y) - 0.01 * b)
    log(max(Re(eigen(m * diag(w) + (1 - m) * outer(q, w))$values)))
  }
  y <- c(-1, 0.1, 0.9)
  expect_equal(comm$fitness_function(y), vapply(y, fit, 1), tolerance = 1e-8)
  expect_equal(dim(comm$site_fitness_function(y)), c(3L, 2L))
})

test_that("two residents on a landscape each have a seed rain on each kind of site", {
  q <- c(0.5, 0.5)
  m <- 0.8
  comm <- landscape_toy(m, share = q) |>
    community_add(trait_matrix(c(0.5, -0.5), "x"), birth_rate = c(30, 20)) |>
    community_demography()
  expect_true(attr(comm, "converged"))
  b <- comm$model_support$landscape$birth_rate
  expect_equal(dim(b), c(2L, 2L))
  expect_true(all(b > 1))
  expect_equal(as.numeric(comm$resident_fitness), c(0, 0), tolerance = 1e-8)
  # each resident is the commoner one on the kind of site it suits
  expect_gt(b[1, 1], b[2, 1])
  expect_gt(b[2, 2], b[1, 2])
  expect_equal(as.numeric(comm$birth_rate), as.numeric(b %*% q), tolerance = 1e-12)
})

test_that("a resident the landscape excludes ends at no seed rain with negative fitness", {
  # nothing tests a declining resident for exclusion: it converges on zero
  comm <- landscape_toy(0.5) |>
    community_add(trait_matrix(c(0.5, -0.9), "x"), birth_rate = c(30, 20)) |>
    community_demography()
  expect_lt(comm$birth_rate[2], 1e-6)
  expect_lt(comm$resident_fitness[2], -1e-3)
  expect_equal(comm$resident_fitness[1], 0, tolerance = 1e-8)
  expect_true(attr(community_check_for_inviable_strategies(comm), "drop")[2])
})

test_that("the fitness function refuses a landscape that has not been solved for its residents", {
  comm <- landscape_toy_solve(0.5, 0.2)
  moved <- community_add(community_clear_residents(comm), trait_matrix(0.3, "x"), birth_rate = 50)
  expect_error(community_update_fitness_function(moved), "has not been solved")
  # the last solve's distribution over sites warm-starts the next
  again <- community_demography(moved)
  expect_true(attr(again, "converged"))
  expect_equal(as.numeric(again$resident_fitness), 0, tolerance = 1e-8)
})

test_that("a walk by pairwise invasion on a landscape ends where the landscape's fitness peaks", {
  # full mixing: fitness of y is log(sum q exp(r(y))) less a constant, the same
  # whatever the resident, so the walk ends at its maximum
  q <- c(0.5, 0.5)
  comm <- landscape_toy_solve(0, -0.5, share = q, eps = 1e-10)
  out <- community_walk(comm, step = 0.2, step_min = 0.002, step_max = 0.4, scale = 1)
  best <- optimize(function(y) log(sum(q * exp(r_site(y)))), c(-3, 3), maximum = TRUE)$maximum
  expect_equal(as.numeric(out$traits), best, tolerance = 0.01)
})
