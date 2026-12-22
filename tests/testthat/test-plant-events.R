# A plant community runs in the events its model_support names. Before this,
# an `events` entry was carried and silently ignored, so these tests check the
# community against plant run directly with the same events, not only that
# something changed.

events_support <- function(events = NULL) {
  ms <- assembly_model_support()
  ms$events <- events
  ms
}

# A knock-down of half of every cohort at patch age 10 (max_patch_lifetime 30).
knock_down <- function() plant::events(plant::harvest(time = 10, fraction = 0.5))

# The resident at its community's equilibrium, as plant Parameters run directly.
direct_parameters <- function(birth_rate) {
  p <- plant_default_assembly_pars(max_patch_lifetime = 30)
  plant::add_strategies(p, trait_matrix(0.0825, "lma"), birth_rate = list(birth_rate))
}

test_that("events are checked where they are declared", {
  expect_error(community_start(bounds(lma = c(0.01, 2)),
                               model_support = events_support(list(time = 10))),
               "must be plant Events")
  expect_null(plant_community_events(list(model_support = events_support())))
  ev <- knock_down()
  expect_identical(plant_community_events(list(model_support = events_support(ev))), ev)
  # plain data, so the parallel map can send it to a worker
  expect_identical(regnans_pointers(list(ev)), 0L)
})

test_that("a resident's equilibrium and invaders run in its model_support's events (SCM)", {
  ev <- knock_down()
  solve <- function(events) {
    community_start(bounds(lma = c(0.01, 2)), model_support = events_support(events)) |>
      community_add(trait_matrix(0.0825, "lma"), birth_rate = 200) |>
      community_demography()
  }
  without <- solve(NULL)
  with <- solve(ev)
  expect_true(attr(with, "converged"))
  n <- as.numeric(with$birth_rate)
  # the removal moves the equilibrium, by far more than its tolerance
  expect_gt(abs(n / as.numeric(without$birth_rate) - 1), 0.05)

  # and it is plant's equilibrium with the removal: run directly at that birth
  # rate, with the events, the stand replaces itself; without them it does not
  ctrl <- plant_default_assembly_control()
  p <- direct_parameters(n)
  with_direct <- plant::run(p, control = ctrl, events = ev, refine_schedule = TRUE)
  expect_equal(with_direct$offspring_production, n, tolerance = 1e-3)
  # the harvest reached cohorts: (fraction applied, cohorts touched, density)
  expect_gt(with_direct$event_log$applied[[1]][[2]], 0)
  without_direct <- plant::run(p, control = ctrl, refine_schedule = TRUE)
  expect_gt(abs(without_direct$offspring_production / n - 1), 0.05)

  # the resident is at equilibrium in the environment its invaders read
  expect_equal(as.numeric(with$resident_fitness), 0, tolerance = 1e-4)
  # an invader's fitness is plant's run_mutant() on the community's own resident
  # run, which replays the same events
  res <- plant::run(plant_community_parameters(with), control = ctrl, events = ev)
  pm <- plant::add_mutant(res$scenario$p, trait_matrix(c(0.06, 0.12), "lma"),
                          birth_rate = c(0, 0))
  direct <- log(plant::run_mutant(res, pm)$net_reproduction_ratios)
  expect_equal(with$fitness_function(c(0.06, 0.12)), direct, tolerance = 1e-10)
  expect_false(isTRUE(all.equal(without$fitness_function(c(0.06, 0.12)), direct)))
})

test_that("invaders of an empty community meet the events (SCM)", {
  ev <- knock_down()
  fitness <- function(events) {
    community_start(bounds(lma = c(0.01, 2)), model_support = events_support(events)) |>
      plant_community_update_fitness_function()
  }
  f_with <- fitness(ev)$fitness_function(0.0825)
  f_without <- fitness(NULL)$fitness_function(0.0825)
  p <- plant::add_mutant(plant_default_assembly_pars(max_patch_lifetime = 30),
                         trait_matrix(0.0825, "lma"), birth_rate = 0)
  direct <- log(plant::run(p, control = plant_default_assembly_control(),
                           events = ev)$net_reproduction_ratios)
  expect_equal(f_with, direct, tolerance = 1e-12)
  expect_gt(abs(f_with - f_without), 0.01)
})
