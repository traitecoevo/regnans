# A landscape: several kinds of site that share seed
# ==================================================
#
# One population occupies K kinds of site. Each kind is a model of its own (a
# harness with its own model support: a plant stand at one site productivity,
# say), and the kinds are linked only by seed. Of the seed a site produces, the
# share `local` falls on sites of its own kind and the rest joins a pool that
# is spread over the landscape evenly by area, kind j receiving its share of
# the landscape, share[j].
#
# Write b[s, j] for the seed rain of resident s on a site of kind j (per unit
# area) and R[s, j] for the seed such a site produces, which the site's own
# demography runner gives from b[, j]. The resident equilibrium is the fixed
# point of
#
#   b[s, j] = local * R[s, j] + (1 - local) * sum_k share[k] R[s, k]
#
# which has one unknown per resident and kind of site. A rare strategy that
# multiplies by w[j] on a site of kind j (its lifetime seed production per seed
# there, in the residents' environment) has the next-generation matrix
#
#   A = local * diag(w) + (1 - local) * share w'
#
# for its seed counted by the kind of site it falls on, and its invasion
# fitness is the log of A's dominant eigenvalue. With local = 0 that is
# log(sum_k share[k] w[k]); with local = 1 the kinds are separate and it is
# max(log w). A resident at the fixed point has dominant eigenvalue 1.
#
# The community stores one birth rate per resident, the landscape mean
# sum_k share[k] b[s, k]. What each site holds is in
# community$model_support$landscape: `sites`, the solved site communities;
# `birth_rate` and `offspring`, the matrices b and R; and `shape`, b over the
# landscape mean, which warm-starts the next solve.
#
# What this first version does not do: it does not test a declining resident
# for exclusion, and it offers no frozen discretisation, so a singularity
# solve in frozen rounds runs unfrozen on a landscape. The landscape is solved
# by its own fixed-point iteration (the "model" solver); the other solvers of
# demographic_step_control() iterate a map of one birth rate per resident,
# which a landscape does not have.

##' A harness for several kinds of site that share seed.
##'
##' Each element of \code{sites} is a model of one kind of site: a list with a
##' \code{harness} (default: the plant harness for the model of
##' \code{model_support$p}) and its \code{model_support}. The kinds differ in
##' whatever their model support says (site productivity, disturbance) and
##' are linked by seed alone: the share \code{local} of a site's seed falls
##' on sites of its own kind, and the rest is spread over the landscape by
##' area.
##'
##' \code{community$birth_rate} is the landscape mean of each resident's seed
##' rain; the seed rain on each kind of site, and the solved site communities,
##' are in \code{community$model_support$landscape}. Invasion fitness is the
##' log dominant eigenvalue of the next-generation matrix over kinds of site,
##' built from each site's own invasion fitness, which must therefore be a
##' log ratio of seed per seed (plant's is).
##'
##' The equilibrium is found by iterating the seed-rain map on every site
##' together until each site's seed rain has stopped changing
##' (\code{equilibrium_eps}, \code{equilibrium_nsteps}), and, where a site's
##' model chooses its discretisation as it runs, solved once more from the
##' answer on a fresh discretisation, so that the result does not depend on
##' the route to it. It is the harness's own solver, \code{"model"}.
##'
##' @title Landscape harness
##' @param sites A list of sites, each a list with \code{model_support} and
##'   optionally \code{harness}; or a bare harness.
##' @param share The share of the landscape each kind of site occupies;
##'   positive, summing to one. Default: equal shares.
##' @param local The share of a site's seed that falls on sites of its own
##'   kind, between 0 (every site receives the same seed rain) and 1 (the
##'   kinds are separate populations).
##' @return a \code{harness} object
##' @author Daniel Falster
##' @export
harness_landscape <- function(sites, share = NULL, local = 0) {
  if (!is.list(sites) || inherits(sites, "harness") || length(sites) < 1L) {
    stop("sites must be a list of sites, each a list(model_support = , harness = )")
  }
  K <- length(sites)
  if (is.null(share)) share <- rep(1 / K, K)
  if (!is.numeric(share) || length(share) != K || any(!is.finite(share)) ||
      any(share <= 0) || abs(sum(share) - 1) > 1e-8) {
    stop("share must give one positive share per site (", K, "), summing to one")
  }
  if (!is.numeric(local) || length(local) != 1L || !is.finite(local) ||
      local < 0 || local > 1) {
    stop("local must be a single number between 0 and 1")
  }
  sites <- lapply(sites, function(s) {
    if (inherits(s, "harness")) s <- list(harness = s)
    if (!is.list(s)) stop("each site must be a list(model_support = , harness = )")
    if (is.null(s$harness)) {
      model <- plant_parameters_model(s$model_support$p)
      if (is.null(model)) {
        stop("a site without a harness needs plant Parameters in model_support$p")
      }
      s$harness <- harness_plant(model)
    }
    if (inherits(s$harness, "harness_landscape")) {
      stop("a site of a landscape cannot itself be a landscape")
    }
    s
  })
  h <- list(
    sites = sites,
    share = as.numeric(share),
    local = as.numeric(local),
    provides = "equilibrium",
    equilibrium_solver_default = "model",
    fns = list(
      parameters                    = landscape_community_parameters,
      make_demography_runner        = landscape_community_no_runner,
      demography_runner_cleanup     = landscape_community_no_runner,
      viable_bounds                 = function(community) community,
      check_for_inviable_strategies = landscape_community_check_for_inviable_strategies,
      update_fitness_function       = landscape_community_update_fitness_function,
      equilibrium                   = landscape_community_equilibrium
    )
  )
  class(h) <- c("harness_landscape", "harness")
  h
}

## The community of one kind of site: the landscape's residents on that site's
## model, at the seed rain they receive there.
landscape_site_community <- function(community, j, birth_rate = NULL) {
  site <- community$harness$sites[[j]]
  ctrl <- community$demography_control
  ## a site is never solved on its own; its harness's default stands in
  ctrl$equilibrium_solver_name <- NULL
  s <- community_start(community$bounds,
                       birth_rate_initial = community$birth_rate_initial,
                       demography_control = ctrl,
                       fitness_control = community$fitness_control,
                       derivative_control = community$derivative_control,
                       model_support = site$model_support,
                       harness = site$harness,
                       trait_scale = community$trait_scale)
  if (nrow(community$traits) > 0L) {
    s <- community_add(s, community$traits, birth_rate = birth_rate)
  }
  s
}

landscape_community_parameters <- function(community) {
  lapply(seq_along(community$harness$sites), function(j) {
    b <- community$model_support$landscape$birth_rate
    community_parameters(landscape_site_community(
      community, j, if (is.matrix(b)) b[, j] else community$birth_rate))
  })
}

landscape_community_no_runner <- function(community, ...) {
  stop("A landscape has one seed rain per resident and kind of site, so it is solved ",
       "by its own iteration: leave equilibrium_solver_name open, or set it to \"model\"")
}

landscape_community_check_for_inviable_strategies <- function(community) {
  n <- as.numeric(community$birth_rate)
  eps <- community$demography_control$equilibrium_extinct_birth_rate
  if (is.null(eps)) eps <- 0
  attr(n, "drop") <- n < eps
  n
}

## Whether the stored site state is that of these residents at these birth
## rates.
landscape_state_current <- function(community) {
  st <- community$model_support$landscape
  S <- nrow(community$traits)
  K <- length(community$harness$sites)
  !is.null(st) && length(st$sites) == K && is.matrix(st$birth_rate) &&
    identical(dim(st$birth_rate), c(S, K)) &&
    isTRUE(all.equal(unname(st$traits), unname(community$traits), tolerance = 0)) &&
    isTRUE(all.equal(as.numeric(st$birth_rate %*% community$harness$share),
                     as.numeric(community$birth_rate), tolerance = 1e-12))
}

## The fixed point of the seed-rain map, by iterating every site together.
landscape_community_equilibrium <- function(community) {
  h <- community$harness
  K <- length(h$sites)
  q <- h$share
  m <- h$local
  S <- nrow(community$traits)
  ctrl <- community$demography_control
  eps <- ctrl$equilibrium_eps
  if (is.null(eps)) eps <- 1e-5
  nsteps <- ctrl$equilibrium_nsteps
  if (is.null(nsteps)) nsteps <- 100
  budget <- community$demography_budget

  n0 <- as.numeric(community$birth_rate)
  shape <- community$model_support$landscape$shape
  b <- if (is.matrix(shape) && identical(dim(shape), c(S, K)) && all(is.finite(shape) & shape > 0)) {
    n0 * shape
  } else {
    matrix(n0, S, K)
  }

  progress <- list()
  pass <- function(b, left) {
    sites <- lapply(seq_len(K), function(j) landscape_site_community(community, j, b[, j]))
    runners <- lapply(sites, community_make_demography_runner)
    converged <- FALSE
    R <- NULL
    b_in <- b
    runs <- 0L
    while (runs < left) {
      b_in <- b
      R <- matrix(NA_real_, S, K)
      for (j in seq_len(K)) {
        demography_budget_check(budget, b)
        R[, j] <- as.numeric(runners[[j]](b[, j]))
      }
      runs <- runs + 1L
      if (any(!is.finite(R))) {
        stop("A site of the landscape returned a seed production that is not finite")
      }
      pool <- as.numeric(R %*% q)
      b_new <- m * R + (1 - m) * matrix(pool, S, K)
      progress[[length(progress) + 1L]] <<- list(`in` = b, out = b_new)
      achange <- b_new - b
      rchange <- 1 - b_new / b
      plant_log_eq(sprintf("landscape> %d: {%s} -> {%s}", length(progress),
                           paste(signif(b, 7), collapse = ", "),
                           paste(signif(b_new, 7), collapse = ", ")),
                   stage = "landscape", iteration = length(progress))
      if (all(abs(achange) < eps | abs(rchange) < eps)) {
        converged <- TRUE
        break
      }
      b <- b_new
    }
    ## b is the seed rain of the last run, which the sites' recorded state
    ## describes; R is what it produced
    list(b = b_in, R = R, sites = sites, runners = runners, converged = converged, runs = runs)
  }

  res <- pass(b, nsteps)
  ## A site whose model refines its discretisation as it runs ends on one that
  ## depends on the seed rains visited. Solving again from the answer on fresh
  ## site communities makes the result a function of the landscape alone
  ## (compare demography_canonicalise_schedule()).
  adaptive <- any(vapply(h$sites, function(s) is.function(s$harness$fns$freeze_discretisation),
                         logical(1)))
  if (adaptive && res$converged && res$runs < nsteps) {
    res2 <- pass(res$b, nsteps - res$runs)
    res2$runs <- res$runs + res2$runs
    res <- res2
  }

  sites <- lapply(seq_len(K), function(j) {
    s <- community_demography_runner_cleanup(res$sites[[j]], res$runners[[j]], res$converged)
    ## the site's runner leaves what the site produced; the site's residents
    ## arrive at the seed rain the landscape sends it
    s$birth_rate <- res$b[, j]
    s
  })
  n <- as.numeric(res$b %*% q)
  state <- list(sites = sites, traits = community$traits, birth_rate = res$b,
                offspring = res$R, shape = res$b / n, runs = res$runs)
  structure(n, converged = res$converged, progress = progress,
            model_support = list(landscape = state))
}

## Log dominant eigenvalue of the next-generation matrix over kinds of site,
## for strategies whose log seed production per seed on each kind is a row of
## `logw`.
landscape_growth_rate <- function(logw, share, local) {
  if (!is.matrix(logw)) logw <- matrix(logw, nrow = 1L)
  K <- ncol(logw)
  vapply(seq_len(nrow(logw)), function(i) {
    lw <- logw[i, ]
    if (any(is.na(lw))) return(NA_real_)
    top <- max(lw)
    if (!is.finite(top)) return(top)
    w <- exp(lw - top)
    lambda <- if (local == 0 || K == 1L) {
      sum(share * w)
    } else if (local == 1) {
      max(w)
    } else {
      A <- local * diag(w, K) + (1 - local) * outer(share, w)
      max(Re(eigen(A, only.values = TRUE)$values))
    }
    top + log(lambda)
  }, numeric(1))
}

landscape_community_update_fitness_function <- function(community) {
  h <- community$harness
  K <- length(h$sites)
  q <- h$share
  m <- h$local
  S <- nrow(community$traits)
  trait_names <- community$trait_names

  if (S > 0L) {
    if (!landscape_state_current(community)) {
      stop("This landscape has not been solved for its residents: call community_demography()")
    }
    sites <- lapply(community$model_support$landscape$sites, community_update_fitness_function)
    own <- vapply(sites, function(s) as.numeric(s$resident_fitness), numeric(S))
    community$model_support$landscape$resident_fitness <- matrix(own, S, K)
    community$resident_fitness <- landscape_growth_rate(matrix(own, S, K), q, m)
  } else {
    sites <- lapply(seq_len(K), function(j) {
      community_update_fitness_function(landscape_site_community(community, j))
    })
    community$resident_fitness <- numeric()
  }

  site_fitness <- function(x) {
    X <- trait_matrix(x, trait_names)
    logw <- vapply(sites, function(s) as.numeric(s$fitness_function(X)), numeric(nrow(X)))
    matrix(logw, nrow(X), K)
  }
  community$fitness_function <- function(x) landscape_growth_rate(site_fitness(x), q, m)
  ## a strategy's fitness on each kind of site, one column per kind
  community$site_fitness_function <- site_fitness
  community$fitness_derivatives <- list()
  community
}
