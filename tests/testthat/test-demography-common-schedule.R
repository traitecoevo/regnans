# Every resident on one discretisation
# (demographic_step_control(equilibrium_common_schedule = )).
#
# plant integrates a rare invader on the union of the residents' node
# schedules and each resident on its own, so with two residents a resident
# scored as an invader of its own stand does not score zero. The control
# solves the community a second time with every resident on the union.

two_ricker_common <- function(n) c(n[1] * exp(1.5 * (1 - n[1] / 10)), n[2] * exp(1.5 * (1 - n[2] / 4)))

## harness_map_adaptive() with a connector that makes a discretisation common:
## it marks it, and answers NULL for one already marked. Calls are counted.
harness_map_common <- function() {
  h <- harness_map_adaptive(two_ricker_common)
  h$counts$common <- 0L
  counts <- h$counts
  h$fns$common_discretisation <- function(discretisation) {
    counts$common <- counts$common + 1L
    if (isTRUE(discretisation$common)) return(NULL)
    c(discretisation, list(common = TRUE))
  }
  h
}

common_community <- function(h, n0, common, solver = "equilibrium_solve_newton") {
  community_start(bounds(x = c(-2, 2)), harness = h, trait_scale = "linear",
                  demography_control = demographic_step_control(list(
                    equilibrium_solver_name = solver, equilibrium_eps = 1e-8,
                    equilibrium_common_schedule = common))) |>
    community_add(trait_matrix(rep(0, length(n0)), "x"), birth_rate = n0)
}

test_that("the control is validated and off by default", {
  expect_false(demographic_step_control()$equilibrium_common_schedule)
  expect_error(demographic_step_control(list(equilibrium_common_schedule = NA)), "TRUE or FALSE")
  expect_error(demographic_step_control(list(equilibrium_common_schedule = "yes")), "TRUE or FALSE")
})

test_that("with the control on, two residents are solved again on the common discretisation", {
  h <- harness_map_common()
  off <- community_demography(common_community(h, c(3, 8), common = FALSE))
  expect_equal(h$counts$common, 0L)
  expect_null(attr(off, "common_schedule"))
  runs_off <- h$counts$refined + h$counts$replayed

  h <- harness_map_common()
  on <- community_demography(common_community(h, c(3, 8), common = TRUE))
  expect_equal(h$counts$common, 1L)
  expect_true(attr(on, "common_schedule"))
  expect_true(attr(on, "converged"))
  expect_equal(as.numeric(on$birth_rate), c(10, 4), tolerance = 1e-7)
  # the second pass replays the common discretisation, and its runs are in the record
  expect_gt(h$counts$refined + h$counts$replayed, runs_off)
  expect_length(attr(on, "progress"), h$counts$refined + h$counts$replayed)
  # the community is not left replaying it
  expect_null(on$frozen)
  expect_true(community_discretisation_adaptive(on))
  # the mark describes this solve only: a solve that skips the pass drops it
  on$demography_control$equilibrium_common_schedule <- FALSE
  expect_null(attr(community_demography(on), "common_schedule"))
  expect_null(attr(community_reset(on), "common_schedule"))
})

test_that("nothing is done for one resident, a frozen community, or a harness with nothing to make common", {
  h <- harness_map_common()
  one <- community_start(bounds(x = c(-2, 2)), harness = h, trait_scale = "linear",
                         demography_control = demographic_step_control(list(
                           equilibrium_solver_name = "equilibrium_solve_newton",
                           equilibrium_common_schedule = TRUE))) |>
    community_add(trait_matrix(0, "x"), birth_rate = 3)
  h$map <- function(n) n * exp(1.5 * (1 - n / 10))
  one$harness <- h
  sol <- community_demography(one)
  expect_equal(h$counts$common, 0L)
  expect_null(attr(sol, "common_schedule"))

  # a stencil point replays its centre's discretisation, common or not
  h <- harness_map_common()
  comm <- common_community(h, c(3, 8), common = TRUE)
  comm$frozen <- list(d = c(10, 4))
  sol <- community_demography(comm)
  expect_equal(h$counts$common, 0L)
  expect_identical(sol$frozen, list(d = c(10, 4)))

  # no connector: the control is ignored
  h <- harness_map_adaptive(two_ricker_common)
  sol <- community_demography(common_community(h, c(3, 8), common = TRUE))
  expect_true(attr(sol, "converged"))
  expect_null(attr(sol, "common_schedule"))

  # a community in which a species was found excluded is left as it is
  h <- harness_map_common()
  solved <- community_demography(common_community(h, c(3, 8), common = FALSE))
  attr(solved, "excluded") <- 2L
  untouched <- demography_common_schedule(solved, function(community) stop("not solved again"))
  expect_equal(h$counts$common, 0L)
  expect_null(attr(untouched, "common_schedule"))

  # a discretisation that is already common is not solved on again
  h <- harness_map_common()
  h$fns$common_discretisation <- function(discretisation) NULL
  sol <- community_demography(common_community(h, c(3, 8), common = TRUE))
  expect_null(attr(sol, "common_schedule"))
})

test_that("plant's common discretisation is the union of the node schedules, or NULL", {
  disc <- list(node_schedule_times = list(a = c(0, 1, 2, 4), b = c(0, 2, 3, 4)), ode_times = 1:3)
  common <- plant_common_discretisation(disc)
  expect_identical(common$node_schedule_times, list(a = c(0, 1, 2, 3, 4), b = c(0, 1, 2, 3, 4)))
  expect_identical(common$ode_times, 1:3)
  expect_null(plant_common_discretisation(common))
})

test_that("two FF16 residents score zero in their own stand only on a common schedule (SCM)", {
  skip_on_cran()
  # leaf mass per area 0.045 and 0.2 invade each other under a 60-year patch
  # lifetime (17-year mean disturbance interval)
  solve <- function(common) {
    community_start(bounds(lma = c(0.01, 2)), model_support = assembly_model_support(max_patch_lifetime = 60),
                    demography_control = demographic_step_control(list(
                      equilibrium_common_schedule = common))) |>
      community_add(trait_matrix(c(0.045, 0.2), "lma"), birth_rate = c(200, 50)) |>
      community_demography()
  }
  own <- function(cm) as.numeric(cm$fitness_function(trait_matrix(c(0.045, 0.2), "lma")))

  off <- solve(FALSE)
  expect_true(attr(off, "converged"))
  times <- off$model_support$node_schedule_times
  expect_false(identical(times[[1]], times[[2]]))
  # the defect: the rarer resident, integrated as an invader on the union of
  # the two schedules, is 1e-3 from the zero it scores as a resident. A plant
  # that integrates the two alike fails here, and the control can then go.
  expect_lt(max(abs(off$resident_fitness)), 1e-5)
  expect_gt(max(abs(own(off))), 1e-4)

  on <- solve(TRUE)
  expect_true(attr(on, "converged"))
  expect_true(attr(on, "common_schedule"))
  times <- on$model_support$node_schedule_times
  expect_identical(times[[1]], times[[2]])
  expect_identical(times[[1]], sort(unique(unlist(off$model_support$node_schedule_times))))
  expect_lt(max(abs(own(on))), 1e-5)
  # it moves the equilibrium by no more than the schedule's slack
  expect_equal(as.numeric(on$birth_rate), as.numeric(off$birth_rate), tolerance = 5e-3)
  # the community is not left frozen, and still has a discretisation to read,
  # so a stencil around it can be taken on it
  expect_null(on$model_support$frozen)
  disc <- community_discretisation(on)
  expect_identical(disc$node_schedule_times, times)
  expect_gt(length(disc$ode_times), 0L)
  expect_gt(length(disc$ode_step_sizes), 0L)
})
