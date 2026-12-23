# community_walk(): residents replaced by their best invading neighbour.
# DD99 has analytic answers: one resident is drawn to x0, which is a CSS when
# competition is wider than the resource and a branching point when narrower.

walk_start <- function(h, bounds = c(-2, 2), trait_scale = "linear") {
  community_start(bounds(x = bounds), trait_scale = trait_scale, harness = h)
}

test_that("one resident walks to a CSS and stops when nothing invades", {
  end <- community_walk(walk_start(harness_dd99(sigma_C = 1.5)), x0 = 0.5)
  expect_identical(attr(end, "ended_by"), "nothing invades")
  expect_true(attr(end, "converged"))
  expect_lt(abs(end$traits[1, 1]), 0.00125)
  # the community returned is solved, at the walk's end
  expect_equal(as.numeric(end$birth_rate), 500, tolerance = 1e-4)
  expect_true(is.function(end$fitness_function))
  walk <- attr(end, "walk")
  expect_s3_class(walk, "data.frame")
  expect_true(all(c("move", "cpu", "step", "resident", "floor", "n_neighbours", "n_invade", "w_best",
                    "w_worst", "w_taken", "back", "coexist", "not_viable", "decision", "x",
                    "birth_rate") %in% names(walk)))
  expect_equal(attr(end, "moves"), sum(walk$decision == "replaced"))
  expect_gte(attr(end, "evaluations"), attr(end, "moves") + 1L)
  # every replacement invaded, and what it replaced could not invade back
  taken <- walk[walk$decision == "replaced", ]
  expect_true(all(taken$w_taken > 1e-6))
  expect_true(all(taken$back <= 1e-6))
  # the step halved down to the smallest before the walk ended
  expect_equal(min(walk$step), 0.00125)
  expect_equal(walk$decision[nrow(walk)], "nothing invades")
  # from the other side it ends at the same place
  other <- community_walk(walk_start(harness_dd99(sigma_C = 1.5)), x0 = -0.7)
  expect_identical(attr(other, "ended_by"), "nothing invades")
  expect_lt(abs(other$traits[1, 1] - end$traits[1, 1]), 0.0025)
})

test_that("at a branching point the neighbours invade and coexist", {
  end <- community_walk(walk_start(harness_dd99(sigma_C = 0.4)), x0 = 0.5)
  expect_identical(attr(end, "ended_by"), "invaders coexist")
  expect_false(attr(end, "converged"))
  expect_lt(abs(end$traits[1, 1]), 0.02)
  last <- utils::tail(attr(end, "walk"), 1L)
  expect_gt(last$n_invade, 0L)
  expect_gt(last$coexist, 0L)
  expect_equal(last$not_viable, 0L)
})

test_that("two residents walk to the coalition the singularity solve finds", {
  start <- walk_start(harness_dd99(sigma_C = 0.4))
  x0 <- trait_matrix(c(-0.3, 0.6), "x")
  coalition <- community_solve_singularity(start, x0 = x0)
  end <- community_walk(start, x0 = x0)
  expect_equal(nrow(end$traits), 2L)
  expect_lt(max(abs(as.numeric(end$traits) - as.numeric(coalition$traits))), 0.01)
  # that coalition is itself a branching point
  expect_identical(attr(end, "ended_by"), "invaders coexist")
  walk <- attr(end, "walk")
  expect_true(all(c("x[1]", "x[2]", "birth_rate[1]", "birth_rate[2]") %in% names(walk)))
  expect_setequal(walk$resident, 1:2)
  # with several residents the walk's solves share a discretisation, unless told not to
  expect_true(end$demography_control$equilibrium_common_schedule)
  apart <- community_walk(start, x0 = x0, common_schedule = FALSE, max_moves = 2L)
  expect_false(apart$demography_control$equilibrium_common_schedule)
  one <- community_walk(walk_start(harness_dd99(sigma_C = 1.5)), x0 = 0.5, max_moves = 2L)
  expect_false(one$demography_control$equilibrium_common_schedule)
})

test_that("on a log trait scale a step is a relative change", {
  start <- walk_start(harness_dd99(sigma_C = 1.5, x0 = 1), bounds = c(0.2, 5), trait_scale = "log")
  end <- community_walk(start, x0 = 2)
  expect_identical(attr(end, "ended_by"), "nothing invades")
  expect_lt(abs(log(end$traits[1, 1])), 0.00125)
  walk <- attr(end, "walk")
  # the first replacement is one step of 2% in log trait
  expect_equal(abs(log(walk$x[2] / walk$x[1])), 0.02, tolerance = 1e-8)
})

test_that("scale sets the size of a step, as numbers or a function of the resident", {
  start <- walk_start(harness_dd99(sigma_C = 1.5))
  wide <- community_walk(start, x0 = 0.5, scale = 5, max_moves = 1L)
  expect_equal(unname(abs(wide$traits[1, 1] - 0.5)), 0.1, tolerance = 1e-8)
  seen <- NULL
  by_fn <- community_walk(start, x0 = 0.5, scale = function(x) { seen <<- x; 2 }, max_moves = 1L)
  expect_named(seen, "x")
  expect_equal(unname(abs(by_fn$traits[1, 1] - 0.5)), 0.04, tolerance = 1e-8)
  expect_error(community_walk(start, x0 = 0.5, scale = c(1, 1)), "one positive number per trait")
  expect_error(community_walk(start, x0 = 0.5, scale = function(x) -1), "one positive number per trait")
})

test_that("the budgets end a walk with their own ending and return the community reached", {
  start <- walk_start(harness_dd99(sigma_C = 1.5))
  end <- community_walk(start, x0 = 0.5, max_moves = 3L)
  expect_identical(attr(end, "ended_by"), "move budget")
  expect_false(attr(end, "converged"))
  expect_equal(attr(end, "moves"), 3L)
  expect_lt(end$traits[1, 1], 0.5)
  expect_equal(nrow(attr(end, "walk")), 3L)
  end <- community_walk(start, x0 = 0.5, max_cpu = 0)
  expect_identical(attr(end, "ended_by"), "cpu budget")
  expect_equal(attr(end, "moves"), 0L)
  expect_equal(unname(end$traits[1, 1]), 0.5)
})

test_that("progress is called with each row", {
  seen <- list()
  end <- community_walk(walk_start(harness_dd99(sigma_C = 1.5)), x0 = 0.5, max_moves = 2L,
                        progress = function(row) seen[[length(seen) + 1L]] <<- row)
  expect_length(seen, nrow(attr(end, "walk")))
  expect_identical(seen[[1]]$decision, "replaced")
})

test_that("a walk gets through a selection gradient that jumps, where a root-find cannot stop", {
  # harness_dd99_adaptive(): the gradient steps by 2 * eps from cell to cell and
  # has no root (test-singularity-frozen.R)
  h <- harness_dd99_adaptive(sigma_C = 1.5)
  end <- community_walk(walk_start(h), x0 = 0.5)
  expect_true(attr(end, "ended_by") %in% c("nothing invades", "going round", "invaders coexist"))
  expect_lt(abs(end$traits[1, 1]), 0.005)
})

test_that("the start and the arguments are validated", {
  start <- walk_start(harness_dd99(sigma_C = 1.5))
  expect_error(community_walk(start), "needs residents to start from")
  expect_error(community_walk(start, x0 = c(0.1, 0.2)), "one resident, with one value per trait")
  expect_error(community_walk(start, x0 = trait_matrix(c(0.3, 0.3), "x")), "distinct residents")
  expect_error(community_walk(start, x0 = 0.5, step = 0.001), "step_min <= step <= step_max")
  expect_error(community_walk(start, x0 = 0.5, threshold = 0), "threshold")
  expect_error(community_walk(start, x0 = 0.5, tries = 0), "tries")
  # the community's own residents are the default start
  resident <- community_add(start, trait_matrix(0.5, "x"), birth_rate = 400)
  end <- community_walk(resident, max_moves = 1L)
  expect_equal(unname(end$traits[1, 1]), 0.48)
})

test_that("an FF16 resident is walked towards its attractor in leaf mass per area (SCM)", {
  skip_on_cran()
  # the evolutionary attractor of this stand is near lma 0.045
  # (test-plant-smoke.R); two replacements from 0.06, each 4% down
  start <- community_start(bounds(lma = c(0.01, 2)), model_support = assembly_model_support())
  end <- community_walk(start, x0 = 0.06, step = 0.04, max_moves = 2L, birth_rate = 80)
  expect_identical(attr(end, "ended_by"), "move budget")
  expect_equal(unname(end$traits[1, 1]), 0.06 * exp(-0.08), tolerance = 1e-8)
  walk <- attr(end, "walk")
  expect_true(all(walk$w_taken > 10 * walk$floor))
  expect_true(all(walk$back < 0))
  expect_true(all(walk$floor < 1e-6))
})
