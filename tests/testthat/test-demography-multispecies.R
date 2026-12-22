# The fixed-point iteration for communities of several species, and the CPU
# budget of an equilibrium solve.
#
# Lotka-Volterra with K = 1 (helper-coalition.R): species i rare in a
# monoculture of j has fitness 1 - A_ij, so a competition matrix decides by
# inspection who is excluded and who coexists, and how slowly the iteration
# says so: a species with fitness -0.03 when rare declines 3% an iteration.

lv_pair <- function(A, birth_rate, control = list(), solver = "equilibrium_iteration") {
  community_start(bounds(x = c(0, nrow(A) + 1)), trait_scale = "linear",
                  harness = lv_matrix_harness(A),
                  demography_control = demographic_step_control(
                    c(list(equilibrium_solver_name = solver), control))) |>
    community_add(trait_matrix(seq_len(nrow(A)), "x"), birth_rate = birth_rate) |>
    community_demography()
}
runs <- function(comm) NROW(attr(comm, "progress"))

## 2 cannot invade 1 (fitness -0.03) and 1 invades 2: exclusion of 2
A_excl <- matrix(c(1, 1.03, 0.9, 1), 2)
## each invades the other at +0.03: coexistence at 1 / 1.97 each, nearly neutral
A_coex <- matrix(c(1, 0.97, 0.97, 1), 2)

test_that("the new controls default to off and are validated with the rest", {
  ctrl <- demographic_step_control()
  expect_false(ctrl$equilibrium_exclusion_check)
  expect_false(ctrl$equilibrium_accelerate)
  expect_identical(ctrl$equilibrium_exclusion_patience, 10)
  expect_identical(ctrl$equilibrium_max_cpu, Inf)
  expect_error(demographic_step_control(list(equilibrium_exclude = TRUE)), "Unknown control")
})

test_that("plain iteration does not finish a slow exclusion, and the exclusion test does", {
  plain <- lv_pair(A_excl, c(0.5, 0.5))
  expect_false(attr(plain, "converged"))
  expect_gt(plain$birth_rate[[2]], 1e-3)
  expect_null(attr(plain, "excluded"))

  tested <- lv_pair(A_excl, c(0.5, 0.5), list(equilibrium_exclusion_check = TRUE))
  expect_true(attr(tested, "converged"))
  expect_identical(attr(tested, "excluded"), 2L)
  expect_equal(as.numeric(tested$birth_rate), c(1, 0), tolerance = 1e-5)
  expect_lt(runs(tested), 40)
  ## the survivor is at equilibrium and the excluded species cannot invade it
  expect_equal(tested$resident_fitness[[1]], 0, tolerance = 1e-4)
  expect_lt(tested$resident_fitness[[2]], 0)
})

test_that("a declining species that can invade is not excluded, and is tested once", {
  ## species 2 starts above its equilibrium and declines towards it for
  ## hundreds of iterations
  tested <- lv_pair(A_coex, c(0.3, 0.9),
                    list(equilibrium_exclusion_check = TRUE, equilibrium_nsteps = 2000))
  expect_true(attr(tested, "converged"))
  expect_null(attr(tested, "excluded"))
  ## the iteration stops when its steps fall under eps, which near neutrality
  ## is still a slow mode's distance (about eps / 0.015) from the equilibrium
  expect_equal(as.numeric(tested$birth_rate), rep(1 / 1.97, 2), tolerance = 3e-3)
  plain <- lv_pair(A_coex, c(0.3, 0.9), list(equilibrium_nsteps = 2000))
  expect_equal(as.numeric(tested$birth_rate), as.numeric(plain$birth_rate), tolerance = 1e-6)
  ## one test: the others settled without it, one probe, and back
  expect_lt(runs(tested) - runs(plain), 30)
})

test_that("a test that runs out of iterations returns the species where it stood", {
  short <- lv_pair(A_coex, c(0.3, 0.9),
                   list(equilibrium_exclusion_check = TRUE, equilibrium_exclusion_patience = 3,
                        equilibrium_nsteps = 5))
  expect_false(attr(short, "converged"))
  expect_gt(short$birth_rate[[2]], 0.1)
  expect_null(attr(short, "excluded"))
})

test_that("three species: the one that cannot invade the other two is excluded, the others coexist", {
  ## row i is what species i feels. 1 and 2 coexist at 1 / 1.6 each; 3 feels
  ## 0.82 from each, so its fitness there is 1 - 1.64 / 1.6 = -0.025
  A <- rbind(c(1, 0.6, 0.7),
             c(0.6, 1, 0.7),
             c(0.82, 0.82, 1))
  tested <- lv_pair(A, c(0.4, 0.4, 0.4), list(equilibrium_exclusion_check = TRUE,
                                              equilibrium_nsteps = 300))
  expect_true(attr(tested, "converged"))
  expect_identical(attr(tested, "excluded"), 3L)
  expect_equal(as.numeric(tested$birth_rate), c(1 / 1.6, 1 / 1.6, 0), tolerance = 1e-4)
})

test_that("extrapolation reaches a nearly neutral coexistence in a fraction of the iterations", {
  plain <- lv_pair(A_coex, c(0.9, 0.05), list(equilibrium_nsteps = 2000))
  fast <- lv_pair(A_coex, c(0.9, 0.05), list(equilibrium_nsteps = 2000, equilibrium_accelerate = TRUE))
  expect_true(attr(plain, "converged"))
  expect_true(attr(fast, "converged"))
  expect_gt(runs(plain), 300)
  expect_lt(runs(fast), runs(plain) / 4)
  ## the same equilibrium, to the slack the stopping rule leaves near
  ## neutrality (steps under eps, a slow mode's distance still to go)
  exact <- rep(1 / 1.97, 2)
  expect_equal(as.numeric(fast$birth_rate), exact, tolerance = 3e-3)
  expect_equal(as.numeric(plain$birth_rate), exact, tolerance = 3e-3)
  ## and within the default 100 steps, which the plain iteration is not
  expect_false(attr(lv_pair(A_coex, c(0.9, 0.05)), "converged"))
  expect_true(attr(lv_pair(A_coex, c(0.9, 0.05), list(equilibrium_accelerate = TRUE)), "converged"))
})

test_that("extrapolation and the exclusion test together settle both kinds of pair", {
  both <- list(equilibrium_exclusion_check = TRUE, equilibrium_accelerate = TRUE)
  coex <- lv_pair(A_coex, c(0.3, 0.9), both)
  expect_true(attr(coex, "converged"))
  expect_equal(as.numeric(coex$birth_rate), rep(1 / 1.97, 2), tolerance = 3e-3)
  excl <- lv_pair(A_excl, c(0.5, 0.5), both)
  expect_true(attr(excl, "converged"))
  expect_identical(attr(excl, "excluded"), 2L)
  expect_equal(as.numeric(excl$birth_rate), c(1, 0), tolerance = 1e-5)
})

test_that("the extrapolate is refused unless two steps describe a geometric approach", {
  live <- c(TRUE, TRUE)
  last <- structure(c(0.02, -0.01), live = live)
  ## steps shrinking by 0.9: 0.9 / 0.1 = 9 steps ahead
  ok <- demography_extrapolation(0.9 * as.numeric(last), last, 2L, live)
  expect_equal(attr(ok, "steps"), 9)
  expect_equal(as.numeric(ok), 9 * 0.9 * c(0.02, -0.01))
  expect_null(demography_extrapolation(0.9 * as.numeric(last), last, 1L, live))   # no chain yet
  expect_null(demography_extrapolation(1.1 * as.numeric(last), last, 2L, live))   # growing
  expect_null(demography_extrapolation(c(-0.01, 0.015), last, 2L, live))          # turned round
  expect_null(demography_extrapolation(c(0.01, 0.01), last, 2L, live))            # not aligned
  expect_null(demography_extrapolation(0.9 * as.numeric(last), last, 2L, c(TRUE, FALSE)))
  ## capped at 20 steps, and at 0.2 in log birth rate
  expect_equal(attr(demography_extrapolation(0.999 * as.numeric(last), last, 2L, live), "steps"),
               0.2 / (0.999 * 0.02))
  tiny <- structure(c(2e-4, -1e-4), live = live)
  expect_equal(attr(demography_extrapolation(0.999 * as.numeric(tiny), tiny, 2L, live), "steps"), 20)
})

test_that("one species, and the defaults, iterate exactly as before", {
  one <- function(control = list()) {
    community_start(bounds(x = c(-2, 2)), harness = harness_dd99(),
                    demography_control = demographic_step_control(
                      c(list(equilibrium_solver_name = "equilibrium_iteration"), control))) |>
      community_add(trait_matrix(0.3, "x"), birth_rate = 100) |>
      community_demography()
  }
  ref <- one()
  on <- one(list(equilibrium_exclusion_check = TRUE))
  expect_identical(on$birth_rate, ref$birth_rate)
  expect_identical(attr(on, "progress"), attr(ref, "progress"))
})

# ---- the CPU budget -----------------------------------------------------------
## a clock that advances one second each time it is read
local_ticking_clock <- function(env = parent.frame()) {
  t <- 0
  testthat::local_mocked_bindings(demography_cpu_time = function() {
    t <<- t + 1
    t
  }, .env = env)
}

test_that("an equilibrium solve past its CPU budget stops with a classed condition, in every solver", {
  for (solver in c("equilibrium_iteration", "equilibrium_solve_newton", "equilibrium_solve_nleqslv",
                   "equilibrium_solve_dfsane", "equilibrium_hybrid")) {
    local_ticking_clock()
    e <- tryCatch(lv_pair(A_coex, c(0.9, 0.05), list(equilibrium_max_cpu = 5), solver = solver),
                  regnans_budget_exceeded = function(e) e)
    expect_s3_class(e, "regnans_budget_exceeded")
    expect_s3_class(e, "error")
    expect_identical(e$budget, 5)
    expect_gt(e$cpu, 5)
    expect_identical(e$runs, 5L)
    expect_length(e$birth_rate, 2L)
    expect_match(conditionMessage(e), "limit of the harness, not a property of the model")
  }
})

test_that("a budget that is not reached, and no budget, change nothing", {
  ref <- lv_pair(A_excl, c(0.5, 0.5), list(equilibrium_exclusion_check = TRUE))
  roomy <- lv_pair(A_excl, c(0.5, 0.5), list(equilibrium_exclusion_check = TRUE,
                                             equilibrium_max_cpu = 1e6))
  expect_identical(roomy$birth_rate, ref$birth_rate)
  expect_null(roomy$demography_budget)
  expect_null(demography_budget(demographic_step_control()))
  expect_error(lv_pair(A_excl, c(0.5, 0.5), list(equilibrium_max_cpu = -1)), "single positive number")
})

test_that("the budget of a call covers the solves a derivative makes, one call at a time", {
  ## each stencil point of the resident Jacobian is its own call, with its own clock
  comm <- community_start(bounds(x = c(-2, 2)), trait_scale = "linear",
                          harness = harness_dd99(),
                          demography_control = demographic_step_control(
                            list(equilibrium_solver_name = "equilibrium_iteration",
                                 equilibrium_max_cpu = 1e6)),
                          derivative_control = derivative_control(list(resident_jacobian = "stencil"))) |>
    community_add(trait_matrix(0.3, "x"), birth_rate = 100) |>
    community_demography()
  ## (no error and no warning: what the call logs is not this test's business,
  ## and under R CMD check it logs to the console)
  expect_no_warning(J <- expect_no_error(community_selection_gradient_jacobian(comm)))
  expect_true(is.finite(J[1, 1]))
})

# ---- the exclusion test's corners (review of #118) ----------------------------

test_that("a test that ends on the last iteration returns every species where it stood before it", {
  ## species 2 has declined three times in a row by the fifth iteration and
  ## is set aside there; whatever iteration the solve runs out on (during the
  ## test, or on the run that ends it), neither species comes back at the
  ## zero, or at the settling state, of the test
  before <- lv_pair(A_coex, c(0.3, 0.9), list(equilibrium_nsteps = 5))
  for (nsteps in 5:14) {
    short <- lv_pair(A_coex, c(0.3, 0.9),
                     list(equilibrium_exclusion_check = TRUE, equilibrium_exclusion_patience = 3,
                          equilibrium_nsteps = nsteps))
    expect_false(attr(short, "converged"))
    expect_null(attr(short, "excluded"))
    expect_gt(short$birth_rate[[2]], 0.7)
    expect_lt(short$birth_rate[[1]], 0.3)
  }
  mid <- lv_pair(A_coex, c(0.3, 0.9),
                 list(equilibrium_exclusion_check = TRUE, equilibrium_exclusion_patience = 3,
                      equilibrium_nsteps = 7))
  expect_equal(as.numeric(mid$birth_rate), as.numeric(before$birth_rate))
})

test_that("species that all decline together are tested one at a time, each against the other", {
  ## both start above their carrying capacity and fall together; x = 0.2
  ## cannot invade x = 0 (fitness -0.0011), and is the only one excluded
  comm <- community_start(bounds(x = c(-3, 3)), trait_scale = "linear",
                          harness = harness_dd99(r = 0.1, K0 = 500, sigma_C = 1.5, sigma_K = 1),
                          demography_control = demographic_step_control(
                            list(equilibrium_solver_name = "equilibrium_iteration",
                                 equilibrium_exclusion_check = TRUE, equilibrium_nsteps = 500))) |>
    community_add(trait_matrix(c(0, 0.2), "x"), birth_rate = c(400, 400)) |>
    community_demography()
  expect_true(attr(comm, "converged"))
  expect_identical(attr(comm, "excluded"), 2L)
  expect_equal(as.numeric(comm$birth_rate), c(500, 0), tolerance = 1e-3)
  expect_lt(comm$resident_fitness[[2]], 0)
})

test_that("two species declining at once are not judged against a community missing the other", {
  ## 1 and 2 coexist at 1 / 1.97 each; 3 cannot invade the pair (-0.005) but
  ## can invade either alone (+0.01). 2 approaches its equilibrium from above
  ## while 3 declines: tested together, 3 would be judged against 1 alone
  A <- rbind(c(1, 0.97, 0.7),
             c(0.97, 1, 0.7),
             c(0.99, 0.99, 1))
  tested <- lv_pair(A, c(0.3, 0.9, 0.05), list(equilibrium_exclusion_check = TRUE,
                                               equilibrium_nsteps = 3000))
  expect_true(attr(tested, "converged"))
  expect_identical(attr(tested, "excluded"), 3L)
  expect_equal(as.numeric(tested$birth_rate), c(1 / 1.97, 1 / 1.97, 0), tolerance = 3e-3)
})

test_that("a second species excluded once the first is gone is found in the same solve", {
  ## 1 excludes 2 slowly (-0.03) and 3 fast (-0.2): with 3 set aside, 2 is
  ## still being excluded, and is tested in its turn
  A <- rbind(c(1, 0.5, 0.5),
             c(1.03, 1, 0.5),
             c(1.20, 1.20, 1))
  tested <- lv_pair(A, c(0.2, 0.2, 0.5), list(equilibrium_exclusion_check = TRUE))
  expect_true(attr(tested, "converged"))
  expect_identical(attr(tested, "excluded"), c(2L, 3L))
  expect_equal(as.numeric(tested$birth_rate), c(1, 0, 0), tolerance = 1e-5)
  expect_lt(runs(tested), 60)
})

test_that("an exclusion found inside a test is dropped when the species tested persists", {
  ## 1 starts far above its equilibrium and is tested first. Without it 3
  ## excludes 2 (-0.05); but 1 invades 3 alone (+0.5), so it persists, and
  ## with 1 there it is 3 that is excluded (1 and 2 coexist at 1 / 1.6)
  A <- rbind(c(1, 0.6, 0.5),
             c(0.6, 1, 1.05),
             c(1.5, 0.5, 1))
  tested <- lv_pair(A, c(1.6, 0.3, 0.3), list(equilibrium_exclusion_check = TRUE,
                                              equilibrium_exclusion_patience = 2,
                                              equilibrium_nsteps = 2000))
  expect_true(attr(tested, "converged"))
  expect_identical(attr(tested, "excluded"), 3L)
  expect_equal(as.numeric(tested$birth_rate), c(1 / 1.6, 1 / 1.6, 0), tolerance = 1e-3)
  progress <- attr(tested, "progress")
  ## the test of 1 did happen, and found 2 excluded on the way: some run had
  ## 1 and 2 both at zero
  zeros <- vapply(progress, function(run) sum(run$`in` == 0), numeric(1))
  expect_true(any(zeros == 2))
})

test_that("what one solve found excluded does not outlive it", {
  tested <- lv_pair(A_excl, c(0.5, 0.5), list(equilibrium_exclusion_check = TRUE))
  expect_identical(attr(tested, "excluded"), 2L)
  ## the survivor alone
  expect_null(attr(community_drop(tested, 2), "excluded"))
  expect_null(attr(community_reset(tested), "excluded"))
  ## the same residents solved again, this time without the test
  again <- tested
  again$birth_rate <- c(0.5, 0.5)
  again$demography_control$equilibrium_exclusion_check <- FALSE
  again$demography_control$equilibrium_nsteps <- 5
  expect_null(attr(community_demography(again), "excluded"))
})

test_that("the budget is validated before it is read, and counts a single step", {
  for (bad in list(NA, NaN, -Inf, "5", c(1, 2), 0)) {
    expect_error(lv_pair(A_coex, c(0.3, 0.9), list(equilibrium_max_cpu = bad)),
                 "single positive number")
  }
  ## at the control, and again at the solve for a control edited since
  expect_error(demographic_step_control(list(equilibrium_max_cpu = NA)), "single positive number")
  expect_error(demographic_step_control(list(equilibrium_exclusion_check = NA)), "TRUE or FALSE")
  expect_error(demographic_step_control(list(equilibrium_accelerate = "yes")), "TRUE or FALSE")
  expect_error(demographic_step_control(list(equilibrium_exclusion_patience = 0)), "positive whole number")
  edited <- lv_pair(A_coex, c(0.3, 0.9))
  edited$demography_control$equilibrium_max_cpu <- "5"
  expect_error(community_demography(edited), "single positive number")
  local_ticking_clock()
  e <- tryCatch(lv_pair(A_coex, c(0.3, 0.9), list(equilibrium_max_cpu = 0.5), solver = "single_step"),
                regnans_budget_exceeded = function(e) e)
  expect_s3_class(e, "regnans_budget_exceeded")
  expect_identical(e$runs, 0L)
})

test_that("each stencil point of a derivative has its own budget, not a share of one", {
  ## on a clock that ticks once a reading, each solve of the Jacobian's
  ## stencil reads it three times after starting and the stencil as a whole
  ## eight: a budget of 3 holds each solve and not their sum
  local_ticking_clock()
  ticks <- function() demography_cpu_time()
  comm <- community_start(bounds(x = c(-2, 2)), trait_scale = "linear",
                          harness = harness_dd99(),
                          demography_control = demographic_step_control(
                            list(equilibrium_solver_name = "equilibrium_iteration")),
                          derivative_control = derivative_control(list(resident_jacobian = "stencil"))) |>
    community_add(trait_matrix(0.3, "x"), birth_rate = 100) |>
    community_demography()
  comm$demography_control$equilibrium_max_cpu <- 3
  t0 <- ticks()
  J <- community_selection_gradient_jacobian(comm)
  expect_true(is.finite(J[1, 1]))
  expect_gt(ticks() - t0, 3 + 1)
  ## and the budget does bind a solve that does not fit it
  comm$demography_control$equilibrium_max_cpu <- 2
  expect_error(community_selection_gradient_jacobian(comm), class = "regnans_budget_exceeded")
})
