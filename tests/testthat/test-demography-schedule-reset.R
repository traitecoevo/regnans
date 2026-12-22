# The integration-schedule reset guard inside the demography runner.
#
# The runner rebuilds the node schedule from its defaults whenever the birth
# rate has moved a long way "in the last iteration" (its own comment). It is
# worth testing because getting it wrong is invisible: the answer is unchanged
# either way, only the cost moves -- and it moves by a lot. On a plant SCM with
# a steep allocation surface one refine-from-default run costs ~7 s against
# ~1.4 s from an already-refined schedule, so a guard that fires on every
# iteration makes an equilibrium solve five times more expensive than it needs
# to be.

test_that("the reset guard compares against the previous birth rate", {
  # 0 -> 100 is a large jump and must rebuild; 100 -> 101 is not and must not.
  expect_true(demography_schedule_needs_reset(100, 0, tol = 10))
  expect_false(demography_schedule_needs_reset(101, 100, tol = 10))
  # multi-resident: any one resident jumping is enough
  expect_true(demography_schedule_needs_reset(c(100, 1), c(100, 50), tol = 10))
  expect_false(demography_schedule_needs_reset(c(100, 50), c(101, 49), tol = 10))
})

test_that("a converging solve rebuilds the schedule only when it jumps", {
  # The regression this guards. Seeded far from its equilibrium, the solve
  # takes one large step and then several small ones. The guard must fire on
  # the large step and then stop -- it must not go on comparing every later
  # iteration against the seed, which would rebuild the schedule for the whole
  # run.
  skip_on_cran()
  comm <- community_start(bounds(lma = c(0.01, 2)),
                          model_support = assembly_model_support(30)) |>
    community_add(trait_matrix(0.0825, "lma"), birth_rate = 200) |>
    community_demography()

  progress <- attr(comm, "progress")
  rebuilds <- attr(comm, "schedule_rebuilds")
  tol <- demographic_step_control()$equilibrium_large_birth_rate_change

  # The solve has to have actually iterated for the test to mean anything, and
  # it has to have started far enough away to trip the guard at least once.
  expect_gt(nrow(progress), 2)
  expect_gte(rebuilds, 1)

  # The guard's own semantics, computed from the trajectory it recorded: a
  # rebuild on every step whose birth rate moved more than the tolerance since
  # the step before it. The first evaluation is at the seed, so it never
  # rebuilds; nor does the first evaluation of the canonicalising pass, which
  # starts from the answer the search reached.
  arriving <- as.numeric(progress[, "in"])
  expected <- sum(abs(diff(arriving)) > tol)
  expect_equal(rebuilds, expected)

  # And the consequence that makes it worth fixing: the schedule settles, so
  # the count is far below one-per-iteration.
  expect_lt(rebuilds, nrow(progress) - 1)
})

test_that("the equilibrium does not depend on the seed it was reached from", {
  # The invariant that reusing the schedule puts at risk, and the reason
  # community_demography() re-solves from the default schedule before
  # returning. Refinement is incremental and many schedules satisfy
  # schedule_eps, so a solve that keeps whatever schedule its own path built
  # lands on an equilibrium that depends on where it started -- for this stand,
  # by ~3e-3 relative, two hundred times equilibrium_eps.
  #
  # Everything downstream that differences across solves (the Jacobian in
  # community_classify_singularity(), any sweep that moves a resident and
  # re-solves) turns that straight into noise, so it is worth two SCM solves to
  # hold onto.
  skip_on_cran()
  solve_from <- function(seed) {
    community_start(bounds(lma = c(0.01, 2)),
                    model_support = assembly_model_support(30)) |>
      community_add(trait_matrix(0.0825, "lma"), birth_rate = seed) |>
      community_demography()
  }
  far <- solve_from(200)
  near <- solve_from(50)
  expect_equal(as.numeric(far$birth_rate), as.numeric(near$birth_rate),
               tolerance = 1e-5)
})

test_that("a node schedule past equilibrium_max_nodes stops the solve, and batch_size = Inf runs (SCM)", {
  skip_on_cran()
  start <- function(batch_size = 1L) {
    community_start(bounds(lma = c(0.01, 2)), model_support = assembly_model_support(30),
                    fitness_control = fitness_landscape_control(list(batch_size = batch_size))) |>
      community_add(trait_matrix(0.0825, "lma"), birth_rate = 200)
  }
  ## a ceiling under the default schedule's own length: the first run trips it
  low <- start()
  low$demography_control$equilibrium_max_nodes <- 10
  expect_error(community_demography(low), "equilibrium_max_nodes")
  ## every mutant in one patch gives the fitness that one at a time does
  y <- trait_matrix(c(0.07, 0.0825, 0.1), "lma")
  one <- community_demography(start())
  all <- community_demography(start(batch_size = Inf))
  expect_equal(all$fitness_function(y), one$fitness_function(y), tolerance = 1e-6)
})
