plant_log_eq <- function(...) {
  plant_log_info(..., routine = "equilibrium")
}

##' Controls how community assembly works.
##'
##' Returns a list. Passing in a list of value via \code{
##' control} will override the defaults. Options include
##' run_type determines whether population is stepped to
##' demographic equilibrium ("to_equilibrium") or not ("single_step").
##' "birth_type" determines sampling of new types -- "stochastic" or
##' "maximum" (on fitness peak). With "stochastic" births,
##' "n_mutants" and "n_immigrants" determine the frequency of
##' resident mutations and immigrations from global pool.
##' "vcv" is variance-covariance matrix for mutations.
##' If "birth_move_tol" is trait distance
##' within which we attempt to move an existing resident rather introduce
##' a new type (this helps reduce the number of types).
##' "compute_viable_fitness" asks whether to check bounds of viable
##' trait space. "check_positive" determines whether the fitness of an
##' invader is checked before it is introduced. If
##' "check_inviable" causes dead residents to be removed when birth rate
##' drops below "dead_birth_rate".
##' "eps_too_close" is tolerance in trait values when searching for maxima.
##'
##' @title Options controllings community assembly process.
##' @param control A list of values to modify from defaults.
##' @return A list with elements run_type, birth_type, birth_move_tol,
##' compute_viable_fitness, n_mutants, n_immigrants, check_positive,
##' vcv, check_inviable, dead_birth_rate, eps_too_close
##' @author Rich FitzJohn, Daniel Falster
##' @export

demographic_step_control <- function(control=NULL) {

  ## Demography / equilibrium parameters. These live on the community in
  ## community$demography_control. (The plant SCM control() lives separately in
  ## community$model_support$plant_control and is passed to run().)
  ##
  ## Note: plant renamed "seed_rain" -> "birth_rate"/"offspring"; the names here
  ## follow the current plant terminology.
  defaults <- list(
    # which solver community_demography() dispatches to:
    #   "model" (the equilibrium the harness supplies itself, where it can),
    #   "single_step", "equilibrium_iteration",
    #   "equilibrium_solve_newton", "equilibrium_solve_nleqslv",
    #   "equilibrium_solve_dfsane", "equilibrium_hybrid".
    # NULL means the harness's default, resolved by community_start(): "model"
    # for the reference models; for plant, "equilibrium_iteration" for FF16
    # and "equilibrium_solve_newton" for TF24.
    equilibrium_solver_name = NULL,
    equilibrium_eps = 1e-5,
    # CPU seconds (user + system, this process) one call to
    # community_demography() may spend, counted across the solver and the
    # canonicalising pass and checked before each run of the model. Exceeding
    # it stops the solve with a condition of class "regnans_budget_exceeded".
    # Inf: no check.
    equilibrium_max_cpu = Inf,
    # iteration solver
    equilibrium_nsteps = 100,
    # iteration solver, communities of several species (both off by default):
    # test whether a species that has declined for `patience` iterations in a
    # row is excluded -- set it aside, settle the others, and ask for its
    # invasion fitness there -- and extrapolate a geometric approach to the
    # equilibrium (Irons-Tuck, in log birth rate). See
    # demography_solve_equilibrium_iteration().
    equilibrium_exclusion_check = FALSE,
    equilibrium_exclusion_patience = 10,
    equilibrium_accelerate = FALSE,
    # runner: reset the integration schedule when birth rates jump more than this
    equilibrium_large_birth_rate_change = 10,
    # birth rate below which a species is treated as extinct
    equilibrium_extinct_birth_rate = 1e-3,
    # root-finding solvers (nleqslv / dfsane)
    equilibrium_min_offspring_arriving = 1e-10,
    equilibrium_solver_logN = TRUE,
    equilibrium_solver_try_keep = TRUE,
    # root-finding on a model that re-chooses its discretisation at every run
    # (plant): at most this many solves on a frozen discretisation, each
    # checked by one run that refines it; 0 refines at every run
    equilibrium_discretisation_rounds = 5,
    # hybrid solver
    equilibrium_nattempts = 5,
    # Fail-fast ceiling on the refined node-introduction schedule, per species.
    # A patch's memory footprint grows super-linearly in its node count, so a
    # strategy whose refinement error never falls below `schedule_eps` will
    # allocate until the machine gives out rather than raise anything. Erroring
    # at a stated ceiling turns that into a catchable failure of one solve.
    # Inf disables the check.
    equilibrium_max_nodes = 1500
  )

  control <- as.list(control)
  extra <- setdiff(names(control), names(defaults))
  if (length(extra) > 0L) {
    stop("Unknown control parameters ", paste(extra, collapse=", "))
  }
  ret <- modifyList(defaults, control, keep.null = TRUE)
  if (!is.null(ret$equilibrium_solver_name)) {
    ret$equilibrium_solver_name <- match.arg(ret$equilibrium_solver_name, equilibrium_solver_names)
  }
  ret
}

## Should the integration schedule be thrown away and rebuilt from its
## defaults?
##
## Yes when the birth rate has moved a long way since the *previous*
## evaluation: a schedule refined at one density is a poor (and sometimes
## invalid) starting point at a very different one. The comparison is against
## the previous evaluation and not against the birth rate the solve started
## from, and the distinction is the whole point of the function existing
## separately. A solve seeded far from its equilibrium takes one large step and
## then a series of small ones; comparing against the seed would rebuild the
## schedule on every one of those small steps, for as long as the solve ran,
## at several times the cost of reusing it.
##
## Extracted from the runner closure so it can be tested without running the
## SCM.
demography_schedule_needs_reset <- function(birth_rates, last_birth_rates,
                                            tol) {
  any(abs(birth_rates - last_birth_rates) > tol)
}

equilibrium_solver_names <- c("model", "single_step", "equilibrium_iteration",
                              "equilibrium_solve_newton", "equilibrium_solve_nleqslv",
                              "equilibrium_solve_dfsane", "equilibrium_hybrid")

## The solver a community uses: what its control names, or the harness's
## default where the control leaves it open.
community_equilibrium_solver <- function(community) {
  name <- community$demography_control$equilibrium_solver_name
  if (is.null(name)) {
    name <- community$harness$equilibrium_solver_default
    if (is.null(name)) name <- "equilibrium_iteration"
  }
  name
}

##' Solve a community to demographic equilibrium.
##'
##' Dispatches on \code{community$demography_control$equilibrium_solver_name}
##' (see \code{\link{demographic_step_control}}). Every solver except
##' \code{"model"} works from the harness's demography runner, the map from
##' resident birth rates to next-generation offspring production: a single
##' application, fixed-point iteration, root-finding on \eqn{n - f(n)} with the
##' package's Newton--Broyden iteration (\code{"equilibrium_solve_newton"}),
##' \code{nleqslv} or \code{dfsane}, or the hybrid. Fixed-point iteration
##' slows as the map's multiplier approaches one, which is where strongly
##' interacting communities live; Newton converges quadratically there, and
##' carries its Jacobian on the community so the next solve of a nearby
##' community starts from it (\code{community$demography_state}). \code{"model"} asks the
##' harness for its equilibrium directly --- analytic or from the model's own
##' internal solver --- which only the reference models can answer; it is their
##' default; plant's is iteration for FF16 and Newton for TF24, whose map
##' overcompensates so that iteration settles on a two-cycle. Afterwards the
##' invasion-fitness closure is rebuilt.
##'
##' @title Update demography of community
##' @param community A \code{community} object.
##' @return  A \code{community} object with \code{birth_rate} at equilibrium
##' and \code{attr(., "converged")}, \code{attr(., "progress")} describing
##' the solve.
##' @export
##' @author Rich FitzJohn, Daniel Falster
community_demography <- function(community){

  solver <- community_equilibrium_solver(community)

  plant_log_assembler(sprintf("Updating demography using %s", solver))
  plant_log_assembler_state(community)
  
  if(nrow(community$traits) > 0L) {
    community$demography_budget <- demography_budget(community$demography_control)
    community <- 
      switch(solver,
         model = demography_model_equilibrium(community),
         single_step = demography_single_step(community),
         equilibrium_iteration = demography_solve_equilibrium_iteration(community),
         equilibrium_hybrid = demography_solve_equilibrium_hybrid(community),
         equilibrium_solve_newton = demography_solve_equilibrium_solve(community, solver = "newton"),
         equilibrium_solve_nleqslv = demography_solve_equilibrium_solve(community, solver = "nleqslv"),
         equilibrium_solve_dfsane = demography_solve_equilibrium_solve(community, solver = "dfsane"),
         stop("Unknown solver ", solver))
    ## community is now the updated community returned by the solver via
    ## community_demography_runner_cleanup() (birth_rate, schedule times and
    ## fitness_points are all set there).
    ## Fixed-point iteration (FF16's default) refines the schedule as it goes,
    ## so its answer depends on the route; the root-finders solve on a frozen
    ## schedule in rounds instead, and a frozen discretisation is never
    ## refined, so neither is canonicalised.
    if (solver == "equilibrium_iteration" &&
        is.null(community$model_support$frozen)) {
      community <- demography_canonicalise_schedule(community)
    }
    community$demography_budget <- NULL
  }

  community_update_fitness_function(community)
}

## The model's own equilibrium, where it can supply one. Recorded as a
## one-evaluation solve so cost accounting stays comparable.
demography_model_equilibrium <- function(community) {
  n <- as.numeric(community_model_equilibrium(community))
  if (length(n) != nrow(community$traits) || any(!is.finite(n))) {
    stop("The harness's equilibrium must return one finite density per resident")
  }
  before <- community$birth_rate
  community$birth_rate <- n
  community$fitness_points <- NULL
  attr(community, "converged") <- TRUE
  attr(community, "progress") <- list(list(`in` = before, out = n))
  community
}

## Re-solve from the *default* integration schedule, so the equilibrium does
## not depend on the route taken to it.
##
## The schedule is refined incrementally: each run starts from the schedule the
## previous one left and adds nodes until the refinement tolerance
## (`schedule_eps`) is met. Many different schedules meet that tolerance, and
## which one a solve ends on depends on the birth rates it happened to visit.
## For an FF16 stand the resulting spread in the equilibrium birth rate is
## ~3e-3 relative -- two hundred times `equilibrium_eps` -- so without this
## step the same community solved from two different seeds, or by two different
## solvers, gives two different answers:
##
##   seed 200 -> 112.6547    seed 500 -> 112.8236    seed 50 -> 112.9424
##
## That is not a tolerable property of an equilibrium solver. Resident-side
## derivatives (the Jacobian in community_classify_singularity(), any sweep
## that moves a resident and re-solves) difference *across* solves, so a
## path-dependent equilibrium turns straight into noise in the derivative, and
## a singular strategy tracked across an environmental gradient would appear to
## move when only the seed had changed.
##
## Discarding the schedule and re-solving from the answer makes the result a
## function of the community alone. It costs one refine-from-defaults run plus
## the one or two cheap iterations needed to settle, against the one
## refine-from-defaults *per iteration* that the pre-#50 code was paying for
## the same determinism.
##
## Note what this does and does not buy. It buys reproducibility, not accuracy:
## the ~3e-3 is the slack in `schedule_eps` itself, and only a tighter
## `schedule_eps` narrows it. What it guarantees is that the same question
## always gets the same answer.
demography_canonicalise_schedule <- function(community) {
  ## Nothing to canonicalise unless the harness carries an integration
  ## schedule -- the toy harnesses return their equilibrium directly.
  if (is.null(community$model_support$node_schedule_times)) {
    return(community)
  }
  converged <- attr(community, "converged")
  rebuilds <- attr(community, "schedule_rebuilds")
  progress <- attr(community, "progress")
  excluded <- attr(community, "excluded")
  community$model_support$node_schedule_times <- NULL
  community$model_support$node_schedule_ode_times <- NULL
  community$model_support$node_schedule_ode_step_sizes <- NULL
  community$model_support$node_schedule_ode_soil_input_slopes <- NULL
  community$model_support$node_schedule_ode_soil_substep_ends <- NULL
  out <- demography_solve_equilibrium_iteration(community)
  ## A canonicalising pass that fails to settle does not overrule the solve it
  ## was cleaning up after; report the conjunction.
  attr(out, "converged") <- isTRUE(converged) && isTRUE(attr(out, "converged"))
  ## `progress` is the record of what the solver did, so it has to carry both
  ## passes: reporting only the canonicalising one would hide the search that
  ## preceded it and make a solve seeded badly look like a solve seeded well.
  attr(out, "progress") <- rbind(progress, attr(out, "progress"))
  ## The counter stays a count of *guard firings* -- times the birth rate moved
  ## far enough to invalidate the schedule -- and so excludes the deliberate
  ## rebuild this function performs. That is what makes it a diagnostic of the
  ## seed rather than a constant.
  attr(out, "schedule_rebuilds") <-
    (if (is.null(rebuilds)) 0L else rebuilds) + attr(out, "schedule_rebuilds")
  ## a species the first pass found excluded enters this one at zero and stays
  ## there; the finding is the first pass's
  if (length(excluded) > 0L) {
    attr(out, "excluded") <- excluded
  }
  out
}

## The CPU budget of one call to community_demography()
## (demographic_step_control(equilibrium_max_cpu = )): NULL when there is
## none, otherwise an environment holding the limit, the CPU clock at the
## start and a count of model runs. An environment, so that the solver and the
## canonicalising pass that follows it count against the same clock.
demography_budget <- function(ctrl) {
  limit <- ctrl$equilibrium_max_cpu
  if (is.null(limit) || !is.finite(limit)) {
    return(NULL)
  }
  if (!is.numeric(limit) || length(limit) != 1L || limit <= 0) {
    stop("equilibrium_max_cpu must be a single positive number of seconds, or Inf")
  }
  budget <- new.env(parent = emptyenv())
  budget$limit <- limit
  budget$start <- demography_cpu_time()
  budget$runs <- 0L
  budget
}

demography_cpu_time <- function() {
  p <- proc.time()
  p[["user.self"]] + p[["sys.self"]]
}

## Called before each run of the model inside an equilibrium solve. Past the
## budget it stops the solve with a classed condition, so that a caller can
## tell a harness limit from a failure of the model and never receives an
## unconverged equilibrium in place of an answer. One run of the model is not
## interrupted: the check is between runs.
demography_budget_check <- function(budget, birth_rates) {
  if (is.null(budget)) {
    return(invisible(NULL))
  }
  used <- demography_cpu_time() - budget$start
  if (used > budget$limit) {
    msg <- sprintf(paste0("The demographic equilibrium used %.1f s of CPU against its budget of %g s ",
                          "(equilibrium_max_cpu) after %d runs of the model, at birth rates %s: ",
                          "a limit of the harness, not a property of the model"),
                   used, budget$limit, budget$runs,
                   paste(signif(as.numeric(birth_rates), 6), collapse = ", "))
    plant_log_eq(msg, stage = "budget")
    cond <- structure(class = c("regnans_budget_exceeded", "error", "condition"),
                      list(message = msg, call = NULL, budget = budget$limit, cpu = used,
                           runs = budget$runs, birth_rate = as.numeric(birth_rates)))
    ## kept, because a root-finder that calls the model from compiled code
    ## reports an error in it as its own failure: demography_budget_resignal()
    if (is.null(budget$condition)) {
      budget$condition <- cond
    }
    stop(cond)
  }
  budget$runs <- budget$runs + 1L
  invisible(NULL)
}

## Raise the budget's condition again if a solve has been stopped by it: a
## root-finder (nleqslv, dfsane) catches an error in the function it is
## solving and returns a failure of its own, which would otherwise be read as
## the solver failing.
demography_budget_resignal <- function(budget) {
  if (!is.null(budget) && !is.null(budget$condition)) {
    stop(budget$condition)
  }
  invisible(NULL)
}

## This is the simplest update: it simply takes a single step
demography_single_step <- function(community) {

  runner <- community_make_demography_runner(community)
  ## A single step always "converges" (no iteration to assess).
  runner(community$birth_rate)
  community_demography_runner_cleanup(community, runner, converged = TRUE)
}

  
## Fixed-point iteration: the offspring produced at one set of birth rates are
## the next set. With one species and the defaults that is all it does.
##
## Two additions serve communities of several species, each off unless its
## control is set (demographic_step_control()).
##
## The exclusion test (equilibrium_exclusion_check). A species being excluded
## approaches zero at the rate it declines, a few percent an iteration, so the
## plain iteration needs hundreds of steps to say so. When a species has
## declined for equilibrium_exclusion_patience iterations in a row the solver
## sets it aside at zero, iterates the others to their equilibrium, and asks
## the community's fitness function for the species' invasion fitness there.
## If that is negative, the equilibrium without it is one it cannot invade:
## the solve returns that, the species at zero and named in
## attr(., "excluded"). Otherwise it is not excluded: the solver returns to
## the state it set aside and does not test that species again. The verdict
## is invasion fitness, the criterion every other part of the package uses,
## and not a step of the map with the species put back at a low density: on
## the plant SCM a resident at very low density is integrated on a node
## schedule that refinement does not reach, and its one-step growth there was
## measured at +15% where its invasion fitness is -0.039.
##
## The extrapolation (equilibrium_accelerate). Near a stable equilibrium the
## iteration closes on it geometrically, slowly when two species are close to
## neutral. After two successive plain steps that point the same way in log
## birth rate and shrink, the next point is their Irons-Tuck extrapolate
## (Anderson mixing of depth one). Convergence is only ever declared by the
## map evaluated at a point, so a poor extrapolate costs iterations and cannot
## give a false answer; steps that do not line up (a discretisation still
## changing between runs) are left alone.
demography_solve_equilibrium_iteration <- function(community) {
  
  check <- function(x_in, x_out, eps) {
    achange <- x_out - x_in
    rchange <- 1 - x_out / x_in
    ## eps > 0 && # <- this was a precondition - seems odd.
    converged <- all(abs(achange) < eps | abs(rchange) < eps)
    if (converged) {
      achange <- max(abs(achange))
      rchange <- max(abs(rchange))
      fmt <- "Reached target accuracy (delta %2.5e, %2.5e < %2.5e eps)"
      plant_log_eq(sprintf(fmt, achange, rchange, eps),
                   stage="converged", achange=achange, rchange=rchange)
    }
    converged
  }

  ctrl <- community$demography_control
  birth_rates <- community$birth_rate
  budget <- community$demography_budget
  n <- length(birth_rates)

  accelerate <- isTRUE(ctrl$equilibrium_accelerate)
  exclusion <- isTRUE(ctrl$equilibrium_exclusion_check) && n > 1L
  patience <- ctrl$equilibrium_exclusion_patience
  if (is.null(patience)) patience <- 10
  runner <- community_make_demography_runner(community)

  declining <- integer(n)   # iterations in a row each species has declined
  tested <- logical(n)      # shown to persist; not set aside again
  excluded <- logical(n)
  aside <- NULL             # an exclusion test in progress: which, state, phase
  boundary <- NULL          # the equilibrium an excluded species leaves behind
  chain <- 0L               # plain steps in a row, for the extrapolation
  step_last <- NULL
  converged <- FALSE

  for (i in seq_len(ctrl$equilibrium_nsteps)) {
    demography_budget_check(budget, birth_rates)
    offspring_production <- runner(birth_rates)
    x_in <- birth_rates
    x_out <- as.numeric(offspring_production)

    converged <- check(x_in, x_out, ctrl$equilibrium_eps)
    birth_rates <- offspring_production

    if (!is.null(aside)) {
      ## settling the others with the candidates at zero
      if (converged) {
        ## the others are at the equilibrium they have without the
        ## candidates: can the candidates invade it?
        cand <- aside$which
        demography_budget_check(budget, birth_rates)
        fitness <- demography_invasion_fitness(community, runner, cand)
        viable <- cand
        viable[cand] <- !(fitness < 0)
        if (!any(viable)) {
          excluded[cand] <- TRUE
          plant_log_eq(sprintf("Species %s cannot invade the others' equilibrium (fitness %s): excluded",
                               paste(which(cand), collapse = ", "),
                               paste(signif(fitness, 3), collapse = ", ")),
                       stage = "exclusion", excluded = which(cand), fitness = fitness)
          boundary <- replace(x_out, cand, 0)
          aside <- NULL
          break
        }
        plant_log_eq(sprintf("Species %s can invade the others' equilibrium: not excluded",
                             paste(which(viable), collapse = ", ")),
                     stage = "exclusion", viable = which(viable), fitness = fitness)
        converged <- FALSE
        tested[viable] <- TRUE
        birth_rates <- aside$state
        aside <- NULL
        declining[] <- 0L
        chain <- 0L
        next
      }
    } else {
      if (converged) {
        break
      }
      if (exclusion) {
        ## a decline worth testing is far above the tolerance: a species
        ## settling onto its equilibrium from above declines too, by less
        ## each time
        down <- x_in > 0 & x_out < x_in * (1 - 100 * ctrl$equilibrium_eps)
        declining <- ifelse(down, declining + 1L, 0L)
        cand <- declining >= patience & !tested
        if (any(cand)) {
          plant_log_eq(sprintf("Species %s declining for %d iterations: testing for exclusion",
                               paste(which(cand), collapse = ", "), patience),
                       stage = "exclusion", candidates = which(cand))
          aside <- list(which = cand, state = x_out, phase = "settle")
          birth_rates <- replace(x_out, cand, 0)
          declining[] <- 0L
          chain <- 0L
          next
        }
      }
    }

    if (accelerate) {
      live <- x_in > 0 & x_out > 0
      step <- log(x_out[live]) - log(x_in[live])
      chain <- chain + 1L
      extrapolate <- demography_extrapolation(step, step_last, chain, live)
      step_last <- structure(step, live = live)
      if (!is.null(extrapolate)) {
        birth_rates[live] <- x_out[live] * exp(extrapolate)
        plant_log_eq(sprintf("Extrapolating %.1f steps ahead", attr(extrapolate, "steps")),
                     stage = "extrapolate")
        chain <- 0L
        step_last <- NULL
      }
    }
  }

  res <- community_demography_runner_cleanup(community, runner, converged)
  if (any(excluded)) {
    ## the equilibrium the excluded species leave behind, each exactly at zero
    res$birth_rate <- boundary
    attr(res, "excluded") <- which(excluded)
  } else if (!is.null(aside)) {
    ## out of iterations part-way through a test: the species set aside are
    ## returned where they stood, not at the zero they were being tested at
    res$birth_rate[aside$which] <- aside$state[aside$which]
  }
  res
}

## The invasion fitness of the residents `cand` in the equilibrium the runner
## has just reached with them at zero: the community as the runner leaves it,
## its fitness function rebuilt, asked for their traits.
demography_invasion_fitness <- function(community, runner, cand) {
  at <- community_demography_runner_cleanup(community, runner, TRUE)
  at$birth_rate[cand] <- 0
  at <- community_update_fitness_function(at)
  as.numeric(community_fitness_function(at)(at$traits[cand, , drop = FALSE]))
}

## The Irons-Tuck extrapolate of two successive plain steps of the iteration
## in log birth rate, `step_last` then `step`: how much further to go along
## `step`, as a vector to add to the log of the newest iterate; or NULL when
## the two steps do not describe a geometric approach. For steps shrinking by
## a factor lambda the remaining distance is step * lambda / (1 - lambda).
## The steps must be small, point the same way (cosine above 0.9) and shrink;
## the extrapolation is capped at 20 steps and at 0.2 in log birth rate.
demography_extrapolation <- function(step, step_last, chain, live) {
  if (chain < 2L || is.null(step_last) || !identical(attr(step_last, "live"), live) ||
      length(step) == 0L) {
    return(NULL)
  }
  step_last <- as.numeric(step_last)
  size <- sqrt(sum(step^2))
  size_last <- sqrt(sum(step_last^2))
  if (!is.finite(size) || !is.finite(size_last) || size == 0 || size >= size_last ||
      max(abs(step_last)) > 0.5) {
    return(NULL)
  }
  if (sum(step * step_last) / (size * size_last) < 0.9) {
    return(NULL)
  }
  v <- step - step_last
  ahead <- -sum(step * v) / sum(v^2)
  if (!is.finite(ahead) || ahead <= 0) {
    return(NULL)
  }
  ahead <- min(ahead, 20, 0.2 / max(abs(step)))
  structure(ahead * step, steps = ahead)
}

demography_solve_equilibrium_solve <- function(community,
                                         solver="nleqslv") {
  ctrl <- community$demography_control
  
  try_keep <- ctrl$equilibrium_solver_try_keep
  logN <- ctrl$equilibrium_solver_logN
  min_offspring_arriving <- ctrl$equilibrium_min_offspring_arriving

  plant_log_eq(paste("Solving offspring arrival using", solver),
               stage="start", solver=solver)

  birth_rates <- community$birth_rate

  ## First, we exclude species that have offspring arrivals below some minimum
  ## level.
  to_drop <- birth_rates < min_offspring_arriving
  i_keep <- which(!to_drop)
  if (any(to_drop)) {
    msg <- sprintf("Species %s extinct: excluding from search",
                   paste(which(to_drop), collapse=" & "))
    plant_log_eq(msg, stage="drop species", drop=which(to_drop))
    birth_rates <- birth_rates[i_keep]
  }
  ## the runner over the species searched; the cleanup finds the full one as
  ## `runner_full` in its environment
  make_runner <- function(comm) {
    runner_full <- community_make_demography_runner(comm)
    if (!any(to_drop)) {
      return(runner_full)
    }
    function(x) {
      x_full <- rep(0, length(to_drop))
      x_full[i_keep] <- x
      runner_full(x_full)[i_keep]
    }
  }
  runner <- make_runner(community)
  ## a model that re-chooses its discretisation at every run is solved on a
  ## frozen one, in rounds (below), which needs a run to read it from
  ## (a community saved before the control existed takes its default)
  rounds <- if (!community_discretisation_adaptive(community)) 0L else
    ctrl$equilibrium_discretisation_rounds
  if (is.null(rounds)) {
    rounds <- demographic_step_control()$equilibrium_discretisation_rounds
  }

  ## Then see if any species should be retained:
  if (try_keep || rounds > 0L) {
    ans <- runner(birth_rates)
  }
  if (try_keep) {
    keep <- unname(ans >= birth_rates)

    msg <- sprintf("Keeping species %s",
                   paste(which(!to_drop)[keep], collapse=", "))
    plant_log_eq(msg, stage="keep species", keep=which(!to_drop)[keep])
  } else {
    keep <- rep(FALSE, length(birth_rates))
  }

  ## TODO: This is annoying, but turns out to be a problem for getting
  ## the solution working nicely.
  max_offspring_arriving <- pmax(birth_rates * 100, 10000)
  target_of <- function(runner) {
    demography_solve_equilibrium_solve_target(runner, keep, logN,
                                              min_offspring_arriving, max_offspring_arriving,
                                              budget = community$demography_budget)
  }
  x0 <- if (logN) log(birth_rates) else birth_rates

  tol <- ctrl$equilibrium_eps
  ## NOTE: Hard coded minimum of 100 steps here.
  maxit <- max(100, ctrl$equilibrium_nsteps)
  ## Newton starts from the Jacobian a previous converged solve of this
  ## community left behind (nearby residents have nearby Jacobians, and
  ## Broyden corrects the rest), which saves the finite-difference pass. The
  ## hint is only taken when the residual it describes is the one being solved:
  ## the same residents in the search (`i_keep`), the same `keep` flags (a kept
  ## species' residual is relative, a free one's absolute, so a flipped flag
  ## rescales that row by the birth rate) and the same density scale.
  key <- list(i_keep = which(!to_drop), keep = keep, logN = logN)
  state <- community$demography_state
  J0 <- if (!is.null(state) && identical(state$key, key)) state$jacobian else NULL
  ## in log density a Newton step is capped at a factor e^2 per iteration: from
  ## a cold start the uncapped step overflows, and the line search then crawls
  budget <- community$demography_budget
  solve <- function(target, x, J0, require_converged = solver != "newton") {
    out <- tryCatch(
      withCallingHandlers(
        util_nlsolve(x, target, tol = tol, maxit = maxit, solver = solver,
                     require_converged = require_converged, J0 = J0,
                     max_step = if (logN) 2 else Inf),
        ## a solver's complaint about a solve the budget stopped is noise
        warning = function(w) {
          if (!is.null(budget) && !is.null(budget$condition)) {
            invokeRestart("muffleWarning")
          }
        }),
      error = function(e) {
        demography_budget_resignal(budget)
        stop(e)
      })
    demography_budget_resignal(budget)
    out
  }

  if (rounds == 0L) {
    sol <- solve(target_of(runner), x0, J0)
    converged <- isTRUE(attr(sol, "converged"))
    res <- community_demography_runner_cleanup(community, runner, attr(sol, "converged"))
    jacobian <- attr(sol, "jacobian")
  } else {
    ## Each run of an adaptive model refines its discretisation from the
    ## previous run's, so a solve that refines at every evaluation searches a
    ## residual that jumps between evaluations: the finite-difference Jacobian
    ## sees the change of discretisation over its step, and every evaluation
    ## pays for the refinement. Instead each round solves on the discretisation
    ## the last refining run chose, and one refining run at the round's root
    ## checks it. The solve is accepted only on that check, so it means what a
    ## solve that refines at every run means. Only the model's own
    ## discretisation is frozen (plant's node schedule), not its integration
    ## steps: steps chosen at one birth rate and replayed at another can be
    ## wrong enough to send a round to a root the refined model does not have,
    ## and it is the refinement that costs.
    res <- community
    x <- x0
    fx <- demography_solve_equilibrium_residual(unname(ans), birth_rates, keep)
    sol <- NULL
    jacobian <- J0
    progress <- list()
    residual_last <- Inf
    ## the size of a residual as the solver judges it: dfsane converges on the
    ## root-mean-square residual, the others on every component
    norm <- if (solver == "dfsane") function(f) sqrt(mean(f^2)) else function(f) max(abs(f))
    for (round in seq_len(rounds + 1L)) {
      converged <- norm(fx) <= tol
      res <- community_demography_runner_cleanup(res, runner, converged)
      progress <- c(progress, list(attr(res, "progress")))
      plant_log_eq(sprintf("round %d: residual %.3g on a refined discretisation", round, norm(fx)),
                   stage = "round", round = round)
      ## a round that did not reduce the refined residual has reached the
      ## discretisation's own noise, or failed where the next would start
      if (converged || round > rounds || norm(fx) >= residual_last) {
        break
      }
      residual_last <- norm(fx)
      frozen <- community_freeze_discretisation(res, community_discretisation(res), replay_steps = FALSE)
      runner_frozen <- make_runner(frozen)
      target_frozen <- target_of(runner_frozen)
      ## At the round's start a run on the frozen discretisation is the refined
      ## run just made there. Every solver reaches the refined check: it, not
      ## the frozen round, decides whether the solve has converged.
      x_start <- x
      fx_start <- fx
      target <- function(z, ...) {
        if (length(z) == length(x_start) && all(z == x_start)) {
          return(fx_start)
        }
        target_frozen(z, ...)
      }
      sol <- solve(target, x, jacobian, require_converged = FALSE)
      if (!is.null(attr(sol, "jacobian"))) {
        jacobian <- attr(sol, "jacobian")
      }
      ## only the round's runs are kept: the refined check starts from the
      ## round's start, so a change of birth rates large enough to reset the
      ## discretisation (equilibrium_large_birth_rate_change) still resets it
      progress <- c(progress, list(attr(community_demography_runner_cleanup(res, runner_frozen), "progress")))
      x <- as.numeric(sol)
      runner <- make_runner(res)
      fx <- target_of(runner)(x)
    }
    ## every run of the solve, whichever form the harness records them in
    attr(res, "progress") <- if (is.matrix(progress[[1L]]) || is.data.frame(progress[[1L]])) {
      do.call(rbind, progress)
    } else {
      do.call(c, progress)
    }
    if (is.null(sol)) {
      sol <- x
      attributes(sol) <- list(y = fx, iter = 0L, converged = converged, solver = solver,
                              message = "converged")
    } else if (!converged) {
      ## a round that converged, whose refined check then missed
      if (isTRUE(attr(sol, "converged"))) {
        attr(sol, "message") <- sprintf("the residual %.3g on a refined discretisation is above tol %.3g after %d rounds",
                                        norm(fx), tol, round - 1L)
      }
      attr(sol, "converged") <- FALSE
    }
    ## as util_nlsolve(require_converged = TRUE) refuses on the old path
    if (solver != "newton" && !converged) {
      stop(sprintf("Solver has likely failed: code=%d, msg: %s",
                   if (is.null(attr(sol, "code"))) NA_integer_ else attr(sol, "code"),
                   attr(sol, "message")))
    }
  }
  if (solver == "newton" && !converged) {
    warning(sprintf("equilibrium_solve_newton did not converge (%s)", attr(sol, "message")))
  }

  ## a Jacobian from a failed solve is not a hint worth passing on; drop any
  ## stale one too, so the next solve starts cold rather than from it
  res$demography_state <- if (converged && !is.null(jacobian)) {
    list(jacobian = jacobian, key = key)
  } else {
    NULL
  }
  attr(res, "sol") <- sol
  res
}

## The idea is to use rounds of iteration to try and push the
## system into the basin of attraction of the stable equilibrium.  The
## final approach is slow so use a root-finding approach there.
## However, if we are *not* in the basin of attraction the root finder
## will happily select zero offspring arrivals for species that are not
## zeros.  So after running a round with the solver, check any species
## that were zeroed to make sure they're really dead.
demography_solve_equilibrium_hybrid <- function(community) {

  ctrl <- community$demography_control

  attempts <- ctrl$equilibrium_nattempts

  ## Then expand this out so that we can try alternating solvers
  solver <- rep(c("nleqslv", "dfsane"), length.out=attempts)

  current <- community

  for (i in seq_len(attempts)) {
    eq_solution_iteration <- demography_solve_equilibrium_iteration(current)

    converged_it <- isTRUE(attr(eq_solution_iteration, "converged"))
    msg <- sprintf("Iteration %d %s",
                   i, if (converged_it) "converged" else "did not converge")
    plant_log_eq(msg, step="equilibrium_iteration", converged = converged_it, iteration=i)

    ## Carry the iteration's progress forward so the next round starts from
    ## where this one left off rather than from the original birth rates.
    current <- eq_solution_iteration

    eq_solution <- try(
      demography_solve_equilibrium_solve(
        eq_solution_iteration,
        solver = solver[[i]]
        ),
      silent = TRUE
      )

    ## a solve stopped by its CPU budget is not a failed attempt to retry
    if (inherits(attr(eq_solution, "condition"), "regnans_budget_exceeded")) {
      stop(attr(eq_solution, "condition"))
    }
    converged_sol <- !failed(eq_solution) && isTRUE(attr(eq_solution, "converged"))

    msg <- sprintf("Solve %d %s",
                    i, if (converged_sol) "converged" else "did not converge")
    plant_log_eq(msg, step="solve", converged=converged_sol, iteration=i)

    if (converged_sol) {

      ## Check that species the solver sent to zero really are unviable.
      ##
      ## NOTE: `eq_solution` is a `community`, not a plant `Parameters` object:
      ## the equilibrium state lives in `community$birth_rate`, and the model is
      ## reached through the harness connectors, never through plant's run()
      ## directly. (Previously this block read `eq_solution$strategies` and
      ## called run_scm(), which made the whole solver plant-only and broken
      ## even there.)
      ## NOTE: equilibrium_extinct_birth_rate is an *absolute* birth rate, so
      ## what counts as extinct depends on the model's units -- tune it in
      ## demographic_step_control() when moving between models. It is used the
      ## same way here as in community_check_for_inviable_strategies(): both the
      ## threshold below which a species is treated as gone, and the level at
      ## which it is re-introduced to test that.
      eps <- ctrl$equilibrium_extinct_birth_rate
      extinct <- eq_solution$birth_rate < eps

      if (any(extinct)) {
        plant_log_eq(sprintf("Checking species %s driven to extinction",
                             paste(which(extinct), collapse = ", ")),
                     step = "check extinct", species = which(extinct))

        ## Re-introduce the extinct species at a very low birth rate and take a
        ## single demographic step: if any of them more than replaces itself,
        ## the solver has driven a viable species extinct.
        check <- eq_solution
        check$birth_rate[extinct] <- eps
        runner <- community_make_demography_runner(check)
        offspring_production <- runner(check$birth_rate)

        # `next` breaks the loop iterating over solutions and does not return `eq_solution`
        if (any(offspring_production[extinct] > eps)) {
          plant_log_eq("Solver drove viable species extinct: rejecting")
          next
        }
      }
      plant_log_eq("Accepting solution via solver")
      return(eq_solution)
    }
  }

  ## This one should be a warning?
  plant_log_eq("Repeated rounds failed to find optimum; returning solution from demography_solve_equilibrium_iteration")
  return(eq_solution_iteration)
}

## Another layer of runner for the solver code:
demography_solve_equilibrium_solve_target <- function(runner, keep, logN,
                                               min_offspring_arriving, max_offspring_arriving,
                                               budget = NULL) {
  force(runner)
  force(keep)
  force(logN)
  force(min_offspring_arriving)
  force(max_offspring_arriving)
  function(x, ...) {
    if (logN) {
      x <- exp(x)
    }
    ## TODO: most of the plant_log_eq things here should be DEBUG not INFO?
    ## Avoid negative offspring arrivals:
    x[x < min_offspring_arriving & keep] <- min_offspring_arriving
    x[x < min_offspring_arriving & !keep] <- 0.0
    if (!any(x > 0)) {
      plant_log_eq("All species extinct?")
    }
    too_high <- x > max_offspring_arriving
    if (any(too_high)) {
      plant_log_eq(sprintf("Truncating offspring arrival of species %s",
                           paste(which(too_high), collapse=", ")))
      if (length(max_offspring_arriving) == 1L) {
        max_offspring_arriving <- rep(max_offspring_arriving, length.out=length(x))
      }
      x[too_high] <- max_offspring_arriving[too_high]
    }
    demography_budget_check(budget, x)
    demography_solve_equilibrium_residual(unname(runner(x)), x, keep)
  }
}

## The residual of offspring production `xout` at birth rates `x`: relative
## for a kept species, absolute for the others.
demography_solve_equilibrium_residual <- function(xout, x, keep) {
  xout[keep] <- xout[keep] / x[keep] - 1.0
  i <- !keep & x > 0
  xout[i] <- xout[i] - x[i]

  ## !keep & x <= 0 will now  be zero
  if (any(xout[!keep & x <= 0] != 0.0)) {
    warning("This is not expected", immediate.=TRUE)
  }
  xout
}
