##' Controls how invasion-fitness landscapes are sampled.
##'
##' Returns a list of options read by \code{\link{community_fitness_landscape}}
##' and its methods. Passing a list via \code{control} overrides the defaults;
##' unknown names are an error. This is the \code{fitness_control} slot of a
##' \code{community} (see \code{\link{community_start}}), and is the fitness
##' analogue of \code{\link{demographic_step_control}}.
##'
##' Options:
##' \itemize{
##'   \item \code{method} --- \code{"grid"} (the default: evenly spaced points on
##'     the community's trait scale, augmented with the residents) or
##'     \code{"bayesopt"} (Gaussian-process surrogate via \pkg{mlr3mbo}, fitted
##'     on the community's trait scale; it draws random numbers when fitting the
##'     surrogate, so set a seed beforehand for a reproducible landscape).
##'   \item \code{n_evals} --- number of fitness evaluations.
##'   \item \code{n_init} --- size of the initial design for \code{"bayesopt"}.
##'   \item \code{batch_size} --- how many mutants are integrated in one patch
##'     by \code{community$fitness_function()}: a whole number of at least 1,
##'     or \code{Inf} for all of them. See below; the default of 1 is a memory
##'     ceiling, not a performance setting.
##' }
##'
##' @section Why \code{batch_size} defaults to 1:
##'
##' \code{community$fitness_function()} evaluates mutants by handing them to
##' \code{plant::add_mutant()} and integrating them against the resident's
##' cached environment. \code{add_mutant()} gives \emph{every} mutant the
##' resident's own node-introduction schedule --- after schedule refinement
##' that can be several hundred nodes --- and a patch's memory footprint grows
##' \emph{super-linearly} in its total node count. So a batch of \code{k}
##' mutants costs much more than \code{k} times one mutant, while taking about
##' the same total time.
##'
##' Measured on FF16 at \code{max_patch_lifetime = 105}, with a resident whose
##' refined schedule carried 262 nodes: the five points a two-trait selection
##' gradient asks for cost \strong{2.4 GB} evaluated one at a time and
##' \strong{over 17 GB} (still climbing when the process was killed) evaluated
##' as one batch. At \code{max_patch_lifetime = 30} --- 167 nodes --- the same
##' batch of four reached 7.8 GB. The resident SCM is cached and reused, so it
##' also retains the largest mutant patch it has ever run: nothing is returned
##' between calls.
##'
##' Raise it only if profiling shows per-call overhead dominating, and only
##' with the resident's schedule length in view.
##'
##' @title Options controlling fitness-landscape construction
##' @param control A list of values to modify from the defaults.
##' @return A list with elements \code{method}, \code{n_evals}, \code{n_init},
##' \code{batch_size}.
##' @author Daniel Falster
##' @export
fitness_landscape_control <- function(control = NULL) {
  defaults <- list(
    method     = "grid",
    n_evals    = 51,
    n_init     = 20,
    batch_size = 1L
  )

  control <- as.list(control)
  extra <- setdiff(names(control), names(defaults))
  if (length(extra) > 0L) {
    stop("Unknown fitness control parameters ", paste(extra, collapse = ", "))
  }
  ret <- modifyList(defaults, control)
  b <- ret$batch_size
  if (!is.numeric(b) || length(b) != 1L || is.na(b) || b < 1 ||
      (is.finite(b) && b != round(b))) {
    stop("batch_size must be a single whole number of at least 1, or Inf")
  }
  ret
}

## Fitness-landscape options for a community, tolerating communities built
## before fitness_control had a default (or by hand, without going through
## community_start()).
community_fitness_control <- function(community) {
  fitness_landscape_control(community$fitness_control)
}

##' Construct a fitness landscape.
##'
##' @title Fitness Landscape
##' @param community A community object
##' @param method used to construct landscape; defaults to
##' \code{community$fitness_control$method} and falls back to \code{"grid"}
##' (see \code{\link{fitness_landscape_control}}).
##' @param ... additional arguments passed to the chosen landscape method
##' (e.g. \code{bounds}, \code{n_evals}).
##' @author Daniel Falster
##' @rdname community_fitness_landscape
##' @export
community_fitness_landscape <- function(community, method = NULL, ...) {

  ## fitness_control may be NULL on a hand-built community; normalise so
  ## method/n_evals/n_init always resolve.
  community$fitness_control <- community_fitness_control(community)
  if (is.null(method)) {
    method <- community$fitness_control$method
  }

  if (is.null(community$fitness_function)) {
    community <- community %>% community_demography()
  }
  plant_log_assembler(sprintf(
    "Calulcating fitness landscape for %d strategy communtiy using %s", nrow(community$traits), method))  
  
  if(method == "grid") {
    community_fitness_landscape_grid(community, ...)
  } else if(method == "bayesopt") {
    community_fitness_landscape_bayesopt(community, ...)
  } else {
    stop("Unknown fitness landscape method")
  }
}

community_fitness_landscape_grid <- function(community, bounds = community$bounds, n_evals = community$fitness_control$n_evals) {

  x <- landscape_design(community, bounds, n_evals)
  y <- community$fitness_function(x)

  community$fitness_points <-
    dplyr::tibble(x = x, fitness = y) %>%
    dplyr::mutate(resident = ifelse(x %in% community$traits, TRUE, FALSE))

  names(community$fitness_points)[1] <- community$trait_names

  community
}

# Construct a fitness landscape using Bayesian optimisation.
# Uses the mlr3mbo package. Internal helper (not exported, no Rd).

community_fitness_landscape_bayesopt <- function(community, bounds = community$bounds, n_evals = community$fitness_control$n_evals, n_init = community$fitness_control$n_init) {
  bayesopt_requires()

  ## The surrogate is fitted on the community's trait scale, so the search
  ## domain, the archive and the surrogate's inputs are all on that scale.
  tf <- community_trait_transform(community)
  x_init <- landscape_design(community, bounds, min(n_init, n_evals))
  res <- tf$fwd(community$traits[, 1])

  obfun <- bbotk::ObjectiveRFun$new(
    fun = function(xs) list(community$fitness_function(tf$inv(xs$x))),
    domain = paradox::ps(x = paradox::p_dbl(lower = tf$fwd(bounds[1, 1]),
                                            upper = tf$fwd(bounds[1, 2]))),
    codomain = paradox::ps(y = paradox::p_dbl(tags = "maximize"))
  )

  optimizer <- bbotk::opt("mbo",
    loop_function = mlr3mbo::bayesopt_ego,
    surrogate = fitness_surrogate_start(),
    acq_function = mlr3mbo::acqf("ei"),
    acq_optimizer = mlr3mbo::acqo(
      bbotk::opt("nloptr", algorithm = "NLOPT_GN_ORIG_DIRECT"),
      terminator = bbotk::trm("stagnation", iters = 100, threshold = 1e-5)
    )
  )

  instance <- bbotk::OptimInstanceBatchSingleCrit$new(
    objective = obfun,
    terminator = bbotk::trm("evals", n_evals = n_evals)
  )

  instance$eval_batch(data.table::data.table(x = tf$fwd(x_init)))
  optimizer$optimize(instance)

  community$fitness_surrogate_archive <- instance$archive

  ## Residents are flagged on the search scale, where the archive holds exactly
  ## the values evaluated; a log round trip can move the raw value by an ulp.
  archive <- instance$archive$data
  ord <- order(archive$x)
  community$fitness_points <-
    dplyr::tibble(x = tf$inv(archive$x[ord]), fitness = archive$y[ord],
                  batch_nr = archive$batch_nr[ord],
                  resident = archive$x[ord] %in% res)
  names(community$fitness_points)[1] <- community$trait_names

  community_fitness_surrogate_create(community)
}

## Trait values a 1-D landscape is first evaluated at: n points evenly spaced
## on the community's trait scale, plus each resident and a point either side
## of it so the local gradient is resolved.
landscape_design <- function(community, bounds, n) {
  tf <- community_trait_transform(community)
  lo <- tf$fwd(bounds[1, 1])
  hi <- tf$fwd(bounds[1, 2])
  if (!all(is.finite(c(lo, hi)))) {
    stop("A fitness landscape needs finite bounds on the trait scale; got [",
         bounds[1, 1], ", ", bounds[1, 2], "] on a ", tf$scale, " scale")
  }
  x <- tf$inv(seq(lo, hi, length.out = n))

  res <- community$traits[, 1]
  if (length(res) > 0L) {
    eps <- 0.005 * (hi - lo)
    x <- c(x, tf$inv(tf$fwd(res) - eps), res, tf$inv(tf$fwd(res) + eps))
  }
  sort(unique(x))
}

## The Gaussian-process landscape reaches two packages only through strings --
## the "regr.km" learner needs DiceKriging, the acquisition optimiser needs
## nloptr -- so they are Suggests, checked here rather than failing deep inside
## mlr3 with an unhelpful message.
bayesopt_requires <- function() {
  for (pkg in c("DiceKriging", "nloptr")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("The bayesopt fitness landscape needs the ", pkg, " package; install it or use method = \"grid\"")
    }
  }
  requireNamespace("mlr3learners", quietly = TRUE) # registers the "regr.km" learner
  invisible(TRUE)
}

fitness_surrogate_start <- function(archive = NULL) {
  bayesopt_requires()
  mlr3mbo::srlrn(mlr3::lrn("regr.km", covtype = "matern3_2", control = list(trace = FALSE)), archive = archive)
}

community_fitness_surrogate_create <- function(community, 
  archive = community$fitness_surrogate_archive) {

  requireNamespace("mlr3learners", quietly = TRUE) # registers the "regr.km" learner
  
  community$fitness_surrogate_object <- fitness_surrogate_start(archive)

  if(!is.null(archive))
    community$fitness_surrogate_object$update()
    
  tf <- community_trait_transform(community)
  community$fitness_surrogate_function <- function(x, se = FALSE) {
    xdt <- data.table::data.table(x = tf$fwd(x))

    surrogate_pred <-
      community$fitness_surrogate_object$predict(xdt) %>%
      dplyr::as_tibble() %>%
      dplyr::rename(y = mean)

    if (!se) {
      surrogate_pred <- surrogate_pred[["y"]]
    }

    surrogate_pred
  }
  
  community
}
