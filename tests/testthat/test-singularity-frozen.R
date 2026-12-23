# community_solve_singularity(frozen_rounds = ): the search in rounds, each on
# one frozen discretisation. harness_dd99_adaptive() is DD99 with a selection
# gradient that jumps by 2 * eps as the resident's trait crosses cells of 1e-5,
# as plant's does when refinement adds a node; frozen, it is smooth.

adaptive_start <- function(h) {
  community_start(bounds(x = c(-2, 2)), trait_scale = "linear", harness = h)
}

test_that("a refined search cannot stop where the discretisation's scatter exceeds tol", {
  h <- harness_dd99_adaptive(sigma_C = 1.5)
  expect_warning(sol <- community_solve_singularity(adaptive_start(h), x0 = 0.5),
                 "did not converge")
  expect_false(attr(sol, "converged"))
  # it arrived: within the scatter of the singular strategy at 0
  expect_lt(abs(sol$traits[1, 1]), 2 * h$eps)
  expect_null(attr(sol, "rounds"))
})

test_that("in rounds on frozen discretisations it converges, and says how far the rounds moved", {
  h <- harness_dd99_adaptive(sigma_C = 1.5)
  sol <- community_solve_singularity(adaptive_start(h), x0 = 0.5, frozen_rounds = 4,
                                     frozen_tol = 1e-2, frozen_scale = 1)
  expect_true(attr(sol, "converged"))
  rounds <- attr(sol, "rounds")
  expect_equal(nrow(rounds), 2L)
  # frozen at d the root is eps * d: +eps from the start's cell, -eps from there
  expect_equal(rounds$x, c(h$eps, -h$eps), tolerance = 1e-8)
  expect_equal(rounds$move, c(0.5 - h$eps, 2 * h$eps), tolerance = 1e-8)
  expect_equal(unname(attr(sol, "singularity")), -h$eps, tolerance = 1e-8)
  expect_named(attr(sol, "singularity"), "x")
  # each round's root meets tol on its own discretisation; the point it
  # started from does not on that point's
  expect_true(all(rounds$residual_frozen < 1e-6))
  expect_equal(rounds$residual_refined[2], 2 * h$eps, tolerance = 1e-8)
  expect_true(all(rounds$converged))
  # one refined solve a round, the rest replayed, all counted
  expect_equal(h$counts$refined, 2L)
  expect_equal(attr(sol, "evaluations"), sum(rounds$evaluations))
  expect_equal(attr(sol, "evaluations"), h$counts$refined + h$counts$replayed)
  # the community returned is the last round's, and not left frozen
  expect_null(sol$frozen)
  expect_true(community_discretisation_adaptive(sol))
  expect_equal(as.numeric(sol$selection_gradient), 0, tolerance = 1e-6)
  expect_identical(attr(sol, "solver"), "nleqslv")
})

test_that("roots that keep moving between rounds are not convergence", {
  h <- harness_dd99_adaptive(sigma_C = 1.5)
  expect_warning(sol <- community_solve_singularity(adaptive_start(h), x0 = 0.5, frozen_rounds = 3,
                                                    frozen_tol = 1e-4, frozen_scale = 1),
                 "did not converge across discretisations")
  expect_false(attr(sol, "converged"))
  rounds <- attr(sol, "rounds")
  expect_equal(nrow(rounds), 3L)
  expect_true(all(rounds$converged))
  expect_equal(rounds$move[2:3], rep(2 * h$eps, 2), tolerance = 1e-8)
  # without a scale the move is relative to the trait, which near zero it
  # cannot meet either
  h <- harness_dd99_adaptive(sigma_C = 1.5)
  expect_warning(sol <- community_solve_singularity(adaptive_start(h), x0 = 0.5, frozen_rounds = 2),
                 "did not converge across discretisations")
  expect_equal(attr(sol, "rounds")$move[2], 2, tolerance = 1e-8)
})

test_that("a start at the root converges in one round", {
  h <- harness_dd99_adaptive(sigma_C = 1.5)
  # frozen at -eps's own discretisation (d = +1 there) the root is +eps
  sol <- community_solve_singularity(adaptive_start(h), x0 = h$eps, frozen_rounds = 4,
                                     frozen_tol = 1e-2, frozen_scale = 1)
  expect_true(attr(sol, "converged"))
  expect_equal(nrow(attr(sol, "rounds")), 1L)
})

test_that("a coalition is solved in rounds as one resident is", {
  plain <- community_solve_singularity(adaptive_start(harness_dd99(sigma_C = 0.4)),
                                       x0 = trait_matrix(c(-0.3, 0.6), "x"))
  h <- harness_dd99_adaptive(sigma_C = 0.4)
  sol <- community_solve_singularity(adaptive_start(h), x0 = trait_matrix(c(-0.3, 0.6), "x"),
                                     frozen_rounds = 4, frozen_tol = 1e-2, frozen_scale = 1)
  expect_true(attr(sol, "converged"))
  expect_equal(nrow(sol$traits), 2L)
  expect_equal(as.numeric(sol$traits), as.numeric(plain$traits), tolerance = 5e-3)
  expect_true(all(c("x[1]", "x[2]") %in% names(attr(sol, "rounds"))))
  expect_null(sol$frozen)
})

test_that("with nothing to freeze the rounds are ignored", {
  start <- adaptive_start(harness_dd99(sigma_C = 1.5))
  plain <- community_solve_singularity(start, x0 = 0.5)
  sol <- community_solve_singularity(start, x0 = 0.5, frozen_rounds = 3)
  expect_identical(sol$traits, plain$traits)
  expect_identical(attr(sol, "evaluations"), attr(plain, "evaluations"))
  expect_null(attr(sol, "rounds"))
  # a community that already replays a discretisation is solved on it as it is
  h <- harness_dd99_adaptive(sigma_C = 1.5)
  frozen <- adaptive_start(h)
  frozen$frozen <- list(d = 1)
  sol <- community_solve_singularity(frozen, x0 = 0.5, frozen_rounds = 3)
  expect_true(attr(sol, "converged"))
  expect_null(attr(sol, "rounds"))
  expect_equal(unname(sol$traits[1, 1]), h$eps, tolerance = 1e-8)
  expect_identical(sol$frozen, list(d = 1))
})

test_that("on a log trait scale the rounds report the residual the solver compares with tol", {
  # an optimum at 0.04: the gradient by log trait is 25 times smaller than by trait
  h <- harness_dd99_adaptive(sigma_C = 1.5, x0 = 0.04, sigma_K = 0.1)
  start <- community_start(bounds(x = c(0.01, 2)), trait_scale = "log", harness = h)
  sol <- community_solve_singularity(start, x0 = 0.1, frozen_rounds = 3, frozen_tol = 0.2)
  rounds <- attr(sol, "rounds")
  expect_true(all(rounds$converged))
  expect_true(all(rounds$residual_frozen <= 1e-6))
  last <- nrow(rounds)
  expect_equal(rounds$residual_frozen[last], abs(sol$traits[1, 1] * as.numeric(sol$selection_gradient)),
               tolerance = 1e-12, ignore_attr = TRUE)
  # the move is a change in log trait
  expect_equal(rounds$move[1], abs(log(rounds$x[1] / 0.1)), tolerance = 1e-10)
})

test_that("the move between rounds is measured trait by trait across the stacked residents", {
  # two residents, two traits, stacked trait by trait: (r1 t1, r2 t1, r1 t2, r2 t2)
  x <- c(1, 2, 10, 20)
  x_new <- c(1, 2.2, 10, 23)
  expect_equal(singularity_round_move(x, x_new, 2L, FALSE), 3 / 23)
  # a scale per trait is repeated for each resident: 0.2 / 1 against 3 / 10
  expect_equal(singularity_round_move(x, x_new, 2L, FALSE, scale = c(1, 10)), 0.3)
  expect_equal(singularity_round_move(x, x_new, 2L, FALSE, scale = c(1, 100)), 0.2)
  expect_equal(singularity_round_move(x, x_new, 2L, TRUE), log(23 / 20))
  expect_equal(singularity_round_move(x, x, 2L, FALSE), 0)
  expect_equal(singularity_round_move(c(0, 1), c(0, 1), 1L, FALSE), 0)
})

test_that("a round whose root-find fails ends the rounds, unconverged", {
  h <- harness_dd99_adaptive(sigma_C = 1.5)
  # the singular strategy at 0 is outside these bounds, so the first round's
  # search ends pinned on the edge
  start <- community_start(bounds(x = c(0.2, 2)), trait_scale = "linear", harness = h)
  expect_warning(sol <- community_solve_singularity(start, x0 = 0.5, frozen_rounds = 4,
                                                    frozen_tol = 1e-2, frozen_scale = 1),
                 "Bounds do not include a singularity")
  expect_false(attr(sol, "converged"))
  rounds <- attr(sol, "rounds")
  expect_equal(nrow(rounds), 1L)
  expect_false(rounds$converged)
  expect_null(sol$frozen)
})

test_that("where a solve records no discretisation the ordinary solve is made, its costs counted", {
  silent <- harness_dd99_adaptive(sigma_C = 1.5)
  silent$fns$discretisation <- function(community) NULL
  plain <- suppressWarnings(community_solve_singularity(adaptive_start(harness_dd99_adaptive(sigma_C = 1.5)),
                                                        x0 = 0.5))
  expect_warning(sol <- community_solve_singularity(adaptive_start(silent), x0 = 0.5, frozen_rounds = 3),
                 "did not converge")
  expect_null(attr(sol, "rounds"))
  expect_identical(sol$traits, plain$traits)
  # the solve at the start that looked for a discretisation is counted
  expect_equal(attr(sol, "evaluations"), attr(plain, "evaluations") + 1L)
})

test_that("a later solve does not carry the rounds of an earlier one", {
  h <- harness_dd99_adaptive(sigma_C = 1.5)
  sol <- community_solve_singularity(adaptive_start(h), x0 = 0.5, frozen_rounds = 4,
                                     frozen_tol = 1e-2, frozen_scale = 1)
  again <- suppressWarnings(community_solve_singularity(sol, maxit = 2))
  expect_null(attr(again, "rounds"))
})

test_that("the arguments are validated", {
  start <- adaptive_start(harness_dd99_adaptive(sigma_C = 1.5))
  expect_error(community_solve_singularity(start, x0 = 0.5, frozen_rounds = -1), "frozen_rounds")
  expect_error(community_solve_singularity(start, x0 = 0.5, frozen_rounds = 1.5), "frozen_rounds")
  expect_error(community_solve_singularity(start, x0 = 0.5, frozen_rounds = Inf), "frozen_rounds")
  expect_error(community_solve_singularity(start, x0 = 0.5, frozen_rounds = 2, frozen_tol = Inf), "frozen_tol")
  expect_error(community_solve_singularity(start, x0 = 0.5, frozen_rounds = 2, frozen_tol = 0), "frozen_tol")
  expect_error(community_solve_singularity(start, x0 = 0.5, frozen_rounds = 2, frozen_scale = c(1, 1)),
               "frozen_scale")
})

test_that("the classification of one resident with several traits prints", {
  # it counted the traits as residents, and failed indexing a vector as a matrix
  comm <- community_start(bounds(x1 = c(-2, 2), x2 = c(-2, 2)), trait_scale = "linear",
                          harness = harness_dd99_nd(x0 = c(0, 0), sigma_K = c(1, 1), sigma_C = c(0.4, 1.5)))
  sol <- community_solve_singularity(comm, x0 = c(0.3, -0.2))
  cls <- community_classify_singularity(sol)
  expect_output(print(cls), "traits: x1 = .*, x2 = ")
  out <- utils::capture.output(print(cls))
  expect_false(any(grepl("coalition", out)))
})
