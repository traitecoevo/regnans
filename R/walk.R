# A walk by pairwise invasion: where selection leads when there is no
# selection gradient to follow.
#
#   community_walk()   replace each resident by its best invading neighbour,
#                      as long as one invades and is not invaded back
#
# community_solve_singularity() finds a root of the selection gradient, which
# needs invasion fitness to be differentiable at the resident's own strategy.
# Where it is not -- a model in which an invader ahead of its resident sibling
# by any margin wins a race, so that fitness steps at the resident -- there is
# no gradient and a root-find has nothing to find. The walk asks the question
# evolution asks instead: which nearby strategy invades, and is the resident
# then gone? It works through the harness connectors only, so it runs on the
# toy harnesses as on plant.

##' Walk a community's residents by pairwise invasion.
##'
##' Each resident in turn has its neighbours scored as rare invaders of the
##' stand of all the residents: every combination of one step down, none, or
##' one step up in each trait, \eqn{3^k - 1} of them for \eqn{k} traits, less
##' any outside the community's bounds (a neighbour on a bound is inside
##' them). A neighbour \emph{invades} if its
##' fitness exceeds \code{max(threshold * floor, fitness_min)}, where
##' \code{floor} is the largest magnitude of the residents' own fitness in
##' that stand: at a demographic equilibrium that is zero, so what it measures
##' is the stand's numerical zero. The best invader is tried first, then the
##' next, up to \code{tries} of them. One takes the resident's place if, at the
##' demographic equilibrium of the new set, every resident persists and
##' the strategy it replaced cannot invade. An invader that the replaced
##' strategy can invade back beside is not taken, and is counted as
##' \emph{coexisting}; one whose arrival loses a resident, or whose
##' equilibrium cannot be solved or is not reached, is not taken and is
##' counted as \emph{not viable}.
##'
##' The residents of a set \emph{persist} if none is recorded as excluded, no
##' two have merged, each has a finite birth rate above
##' \code{equilibrium_extinct_birth_rate} (see
##' \code{\link{demographic_step_control}}), and the set is at an equilibrium:
##' its solve converged, or the residents' own fitness there is within 100
##' \code{equilibrium_eps} of zero. The second lets through a solve that ran
##' out of iterations while a rare resident was still settling; a set further
##' from equilibrium than that, such as one in which a resident is slowly
##' being excluded, is not one the walk can stand on. The starting residents
##' must persist by the same test.
##'
##' A sweep visits every resident once. The step doubles, up to
##' \code{step_max}, after three sweeps in a row in which a resident was
##' replaced, and halves after a sweep in which none was or which returned to
##' an earlier set of residents. The walk ends when the step would fall below
##' \code{step_min}, and \code{attr(., "ended_by")} says how:
##' \describe{
##'   \item{\code{"nothing invades"}}{no neighbour of any resident invades at
##'     the smallest step. The only ending that counts as converged, and only
##'     where the last equilibrium solve converged: otherwise the stand's
##'     numerical zero is too coarse to say so, and a warning gives it.}
##'   \item{\code{"invaders coexist"}}{neighbours invade and none of those
##'     tried replaces its resident, at least one because the resident can
##'     invade back beside it: for one resident, the mark of a branching
##'     point.}
##'   \item{\code{"invaders not viable"}}{neighbours invade, and with every
##'     one of those tried in place a resident is lost or the equilibrium
##'     cannot be solved or is not reached.}
##'   \item{\code{"going round"}}{a sweep at the smallest step ended at a set
##'     of residents an earlier sweep had ended at.}
##'   \item{\code{"move budget"}, \code{"cpu budget"}}{a limit of the call
##'     (\code{max_moves}, \code{max_cpu}), and no statement about the model.}
##' }
##' Only the first \code{tries} invaders of a resident are tried, so a
##' resident is left where it is if they all fail, even when a later one
##' would have replaced it.
##'
##' A walk's end is a statement at \code{step_min}, in \eqn{3^k - 1}
##' directions, about one start. It is local: a distant strategy may still
##' invade, which only a contest against it shows. Two walks from different
##' sides that end together say the end attracts; one says where it went.
##' Where invasion fitness is smooth the end is a singular strategy to within
##' the smallest step, and \code{\link{community_solve_singularity}} started
##' there will refine it.
##'
##' With two or more residents on a model that discretises each resident
##' separately (plant), the residents' own fitness in their stand is not zero
##' unless they share a discretisation, and the floor is then that defect
##' rather than the solver's tolerance. \code{common_schedule} turns on
##' \code{demographic_step_control(equilibrium_common_schedule = TRUE)} for
##' the walk's solves.
##'
##' @title Walk residents by pairwise invasion
##' @param community A \code{community}.
##' @param x0 Starting traits, one row per resident (a bare vector is one
##' resident with one value per trait). Defaults to the community's
##' residents.
##' @param scale The size of a unit step in each trait, on the community's
##' trait scale: one number per trait, or a function of one resident's traits
##' (a named vector) returning them. With \code{NULL} it is 1, so on a
##' \code{"log"} trait scale a step is a relative change, and on a linear one
##' it is in the trait's own units and should usually be given.
##' @param step,step_min,step_max The first step, and the smallest and
##' largest, as multiples of \code{scale}.
##' @param threshold,fitness_min A neighbour invades above
##' \code{max(threshold * floor, fitness_min)}.
##' @param tries How many of a resident's invading neighbours to try in its
##' place, best first, before leaving it where it is.
##' @param max_moves The most replacements to make, a whole number.
##' @param max_cpu A budget in CPU seconds for the walk, checked between
##' equilibrium solves and passed to each as its own budget
##' (\code{demographic_step_control(equilibrium_max_cpu = )}), so the walk
##' overruns it by no more than one run of the model. The first solve, of the
##' starting residents, is not caught: if it alone exceeds the budget the
##' walk stops with that solve's condition, having nowhere to stand.
##' @param birth_rate Birth rates to start the first equilibrium solve from,
##' one per resident; thereafter each solve starts from the last.
##' @param common_schedule With two or more residents, solve every
##' equilibrium on a discretisation common to the residents (see Details).
##' @param progress A function called with each row of the record as it is
##' made, for logging a long walk.
##' @param hold Names of traits the walk does not step. Each resident keeps
##' its own starting value of a held trait, and its neighbours are the
##' \eqn{3^f - 1} combinations of steps in the \eqn{f} traits left free. For
##' residents that differ in a trait which is not evolving, such as two
##' species with different leaf traits whose allocation rules are walked.
##' \code{scale} is not read for a held trait.
##' @return The \code{community} at the walk's end, solved to demographic
##' equilibrium. Attributes record the walk: \code{ended_by};
##' \code{converged} (true for \code{"nothing invades"}); \code{moves};
##' \code{evaluations} (the equilibrium solves it cost); and \code{walk}, a
##' data frame with one row for each resident examined: the move count, CPU
##' seconds, step, which resident, the floor, whether the stand's equilibrium
##' solve converged, how many neighbours there were and how many invade, the best and worst neighbour's fitness, the fitness
##' of the one taken and what the replaced strategy then scores against it,
##' how many of those tried coexist or are not viable, the decision, and
##' every resident's traits and birth rate at the time.
##' @seealso \code{\link{community_solve_singularity}}, which is faster and
##' exact where invasion fitness has a gradient.
##' @examples
##' # DD99 with competition wider than the resource: a CSS at 0
##' comm <- community_start(bounds(x = c(-2, 2)), trait_scale = "linear",
##'                         harness = harness_dd99(sigma_C = 1.5))
##' end <- community_walk(comm, x0 = 0.5)
##' end$traits
##' attr(end, "ended_by")
##' @author Daniel Falster
##' @export
community_walk <- function(community, x0 = NULL, scale = NULL, step = 0.02,
                           step_min = 0.00125, step_max = 0.04, threshold = 10,
                           fitness_min = 1e-6, tries = 4L, max_moves = 400L,
                           max_cpu = Inf, birth_rate = NULL, common_schedule = TRUE,
                           progress = NULL, hold = NULL) {
  trait_names <- community$trait_names
  k <- length(trait_names)
  if (!is.null(hold) && (!is.character(hold) || anyNA(hold) || !all(hold %in% trait_names))) {
    stop("hold must name traits of the community")
  }
  free <- !(trait_names %in% hold)
  if (!any(free)) stop("hold leaves no trait to step")
  tf <- community_trait_transform(community)
  bounds <- singularity_bounds(community$bounds, trait_names)
  z_lo <- tf$fwd(bounds[, 1])
  z_hi <- tf$fwd(bounds[, 2])
  if (any(!is.finite(z_lo) | !is.finite(z_hi))) {
    stop("community_walk needs finite bounds on the trait scale")
  }
  if (is.null(x0)) {
    if (nrow(community$traits) < 1L) {
      stop("community_walk needs residents to start from: give x0, or a community with residents")
    }
    x0 <- community$traits
  }
  if (!is.matrix(x0)) {
    if (length(x0) != k) {
      stop("x0 as a vector is one resident, with one value per trait (", k, "); ",
           "give several residents as a matrix with one row per resident")
    }
    x0 <- matrix(x0, nrow = 1L)
  }
  if (ncol(x0) != k || nrow(x0) < 1L) {
    stop("x0 must have one column per trait (", k, ") and a row per resident")
  }
  m <- nrow(x0)
  positive <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v) && v > 0
  if (!positive(step) || !positive(step_min) || !positive(step_max) || step_min > step ||
      step > step_max) {
    stop("step, step_min and step_max must be positive, with step_min <= step <= step_max")
  }
  if (!positive(threshold) || !is.numeric(fitness_min) || length(fitness_min) != 1L ||
      !is.finite(fitness_min) || fitness_min < 0) {
    stop("threshold must be positive and fitness_min zero or more")
  }
  whole <- function(v) positive(v) && v == round(v)
  if (!whole(tries) || !whole(max_moves)) {
    stop("tries and max_moves must be positive whole numbers")
  }
  if (!is.numeric(max_cpu) || length(max_cpu) != 1L || is.na(max_cpu) || max_cpu <= 0) {
    stop("max_cpu must be a positive number of CPU seconds, or Inf")
  }
  ## a held trait has no step, so what `scale` gives for it is not read
  scale_of <- if (is.null(scale)) {
    function(x) as.numeric(free)
  } else if (is.function(scale)) {
    function(x) {
      s <- as.numeric(scale(stats::setNames(x, trait_names)))
      if (length(s) != k || any(!is.finite(s[free])) || any(s[free] <= 0)) {
        stop("scale must return one positive number per trait (", k, ")")
      }
      s[!free] <- 0
      s
    }
  } else {
    if (!is.numeric(scale) || length(scale) != k || any(!is.finite(scale[free])) ||
        any(scale[free] <= 0)) {
      stop("scale must be one positive number per trait (", k, "), or a function returning them")
    }
    fixed_scale <- as.numeric(scale)
    fixed_scale[!free] <- 0
    function(x) fixed_scale
  }

  base <- community_clear_residents(community)
  if (m > 1L && isTRUE(common_schedule)) {
    base$demography_control$equilibrium_common_schedule <- TRUE
  }
  ctrl <- community_derivative_control(community)
  cpu0 <- demography_cpu_time()
  cpu <- function() demography_cpu_time() - cpu0
  own_budget <- base$demography_control$equilibrium_max_cpu
  if (is.null(own_budget)) own_budget <- Inf
  evaluations <- 0L
  resident <- function(X, birth_rate, state) {
    comm <- base
    if (is.finite(max_cpu)) {
      ## a solve allowed to start gets at least a millisecond, which is one
      ## run of the model: its budget is checked before each run
      comm$demography_control$equilibrium_max_cpu <- min(own_budget, max(max_cpu - cpu(), 1e-3))
    }
    comm <- community_add(comm, trait_matrix(X, trait_names), birth_rate = birth_rate)
    comm$demography_state <- state
    evaluations <<- evaluations + 1L
    community_demography(comm)
  }
  fitness <- function(comm, M) {
    as.numeric(comm$fitness_function(trait_matrix(M, trait_names)))
  }
  extinct <- base$demography_control$equilibrium_extinct_birth_rate
  if (is.null(extinct)) extinct <- 0
  eps <- base$demography_control$equilibrium_eps
  if (is.null(eps)) eps <- 1e-5
  settled <- function(comm) isTRUE(attr(comm, "converged"))
  ## Every resident present, and the set at an equilibrium: its solve
  ## converged, or the residents' own fitness `own` there is within 100
  ## equilibrium_eps of zero (a solve out of iterations with a rare resident
  ## still settling). A set further from equilibrium than that -- a resident
  ## slowly excluded, a root-finder stopped on a declining species' absolute
  ## residual -- is not one to stand on.
  alive <- function(comm) {
    br <- as.numeric(comm$birth_rate)
    length(attr(comm, "excluded")) == 0L && length(br) == m && all(is.finite(br) & br > extinct)
  }
  persists <- function(comm, own) {
    alive(comm) && all(is.finite(own)) && (settled(comm) || max(abs(own)) <= 100 * eps)
  }
  ## the neighbours differ from a resident in its free traits only
  dirs_free <- as.matrix(expand.grid(rep(list(c(-1, 0, 1)), sum(free))))
  dirs_free <- dirs_free[rowSums(abs(dirs_free)) > 0, , drop = FALSE]
  dirs <- matrix(0, nrow(dirs_free), k)
  dirs[, free] <- dirs_free
  labels <- resident_labels(trait_names, m)

  ## the residents on the search scale, clamped into the bounds as a
  ## singularity solve's start is
  Z <- matrix(pmin(pmax(as.numeric(tf$fwd(x0)), rep(z_lo, each = m)), rep(z_hi, each = m)), m, k)
  X <- matrix(tf$inv(as.numeric(Z)), m, k)
  if (nrow(residents_merged(as.numeric(X), m, k, ctrl)) > 0L) {
    stop("x0 has residents at the same traits; a walk needs distinct residents")
  }
  cm <- resident(X, singularity_seed_birth_rate(community, m, birth_rate), NULL)
  own <- fitness(cm, X)
  if (!persists(cm, own)) {
    stop("The starting residents do not all persist at an equilibrium (birth rates ",
         paste(signif(as.numeric(cm$birth_rate), 4), collapse = ", "), "; own fitness ",
         paste(signif(own, 3), collapse = ", "), "; equilibrium solve ",
         if (settled(cm)) "converged" else "did not converge", ")")
  }

  h <- step
  rows <- list()
  visited <- list()
  failures <- character(0)
  move <- 0L
  run <- 0L
  ended <- NULL
  ## bounds are closed: a neighbour on one is inside them, to rounding
  slack <- 1e-12 * (z_hi - z_lo)
  repeat {
    moved <- FALSE
    decisions <- character(0)
    Z_sweep <- Z
    for (i in seq_len(m)) {
      if (move >= max_moves) { ended <- "move budget"; break }
      if (cpu() >= max_cpu) { ended <- "cpu budget"; break }
      sc <- scale_of(X[i, ])
      cand <- t(Z[i, ] + t(dirs) * (h * sc))
      cand <- cand[apply(cand, 1, function(z) all(z >= z_lo - slack & z <= z_hi + slack)), , drop = FALSE]
      cand <- t(pmin(pmax(t(cand), z_lo), z_hi))
      cand_x <- matrix(tf$inv(as.numeric(cand)), nrow(cand), k)
      own <- max(abs(fitness(cm, X)))
      w <- if (nrow(cand) > 0L) fitness(cm, cand_x) else numeric(0)
      bar <- max(threshold * own, fitness_min)
      order_w <- order(-w)
      order_w <- order_w[is.finite(w[order_w]) & w[order_w] > bar]
      taken <- NULL
      coexist <- 0L
      unviable <- 0L
      back <- NA_real_
      for (j in utils::head(order_w, tries)) {
        if (cpu() >= max_cpu) { ended <- "cpu budget"; break }
        X2 <- X
        X2[i, ] <- cand_x[j, ]
        if (nrow(residents_merged(as.numeric(X2), m, k, ctrl)) > 0L) {
          unviable <- unviable + 1L
          next
        }
        trial <- tryCatch(resident(X2, as.numeric(cm$birth_rate), cm$demography_state),
                          regnans_budget_exceeded = function(e) e,
                          error = function(e) {
                            failures <<- c(failures, conditionMessage(e))
                            NULL
                          })
        if (inherits(trial, "regnans_budget_exceeded")) { ended <- "cpu budget"; break }
        own_trial <- if (is.null(trial) || !alive(trial)) NA_real_ else fitness(trial, X2)
        if (is.null(trial) || !persists(trial, own_trial)) {
          unviable <- unviable + 1L
          next
        }
        returns <- fitness(trial, X[i, , drop = FALSE])
        if (is.finite(returns) && returns > max(threshold * max(abs(own_trial)), fitness_min)) {
          coexist <- coexist + 1L
          next
        }
        taken <- j
        back <- returns
        break
      }
      ## a budget that stopped the trials leaves the resident undecided
      decision <- if (!is.null(ended)) ended else if (!is.null(taken)) "replaced" else
        if (length(order_w) == 0L) "nothing invades" else
          if (coexist > 0L) "invaders coexist" else "invaders not viable"
      w_finite <- w[is.finite(w)]
      row <- data.frame(move = move, cpu = cpu(), step = h, resident = i, floor = own,
                        equilibrium_converged = settled(cm),
                        n_neighbours = nrow(cand), n_invade = length(order_w),
                        w_best = if (length(w_finite) > 0L) max(w_finite) else NA_real_,
                        w_worst = if (length(w_finite) > 0L) min(w_finite) else NA_real_,
                        w_taken = if (is.null(taken)) NA_real_ else w[[taken]], back = back,
                        coexist = coexist, not_viable = unviable, decision = decision,
                        stringsAsFactors = FALSE)
      row[labels] <- as.list(as.numeric(X))
      row[paste0("birth_rate", if (m > 1L) paste0("[", seq_len(m), "]"))] <- as.list(as.numeric(cm$birth_rate))
      rows[[length(rows) + 1L]] <- row
      if (is.function(progress)) progress(row)
      if (!is.null(ended)) break
      decisions <- c(decisions, decision)
      if (!is.null(taken)) {
        Z[i, ] <- cand[taken, ]
        X[i, ] <- cand_x[taken, ]
        cm <- trial
        move <- move + 1L
        moved <- TRUE
      }
    }
    if (!is.null(ended)) break
    ## back, at the end of a sweep that moved, at a set of residents an earlier
    ## sweep ended at (not the one this sweep started from)
    back_again <- FALSE
    if (moved) {
      scales <- matrix(vapply(seq_len(m), function(r) scale_of(X[r, ]), numeric(k)),
                       m, k, byrow = TRUE)
      back_again <- any(vapply(visited, function(V) {
        all((abs(V - Z) < 0.5 * h * scales)[, free, drop = FALSE])
      }, logical(1)))
      visited[[length(visited) + 1L]] <- Z_sweep
    }
    if (!moved || back_again) {
      run <- 0L
      if (h / 2 < step_min) {
        ended <- if (back_again) {
          "going round"
        } else if (all(decisions == "nothing invades")) {
          "nothing invades"
        } else if (any(decisions == "invaders coexist")) {
          "invaders coexist"
        } else {
          "invaders not viable"
        }
        break
      }
      h <- h / 2
    } else {
      run <- run + 1L
      if (run >= 3L && h < step_max) {
        h <- min(2 * h, step_max)
        run <- 0L
      }
    }
  }
  if (length(failures) > 0L) {
    warning(sprintf("community_walk: %d candidate equilibri%s could not be solved and %s not taken; the first: %s",
                    length(failures), if (length(failures) == 1L) "um" else "a",
                    if (length(failures) == 1L) "was" else "were", failures[[1L]]))
  }
  ## "nothing invades" is a statement to the stand's numerical zero, which an
  ## equilibrium solve that did not converge leaves coarse
  at_equilibrium <- settled(cm)
  if (identical(ended, "nothing invades") && !at_equilibrium) {
    warning(sprintf(paste0("community_walk: nothing invades at the smallest step, but the last equilibrium ",
                           "solve did not converge (residents' own fitness up to %.3g), so this is not ",
                           "counted as converged"), max(abs(fitness(cm, X)))))
  }
  attr(cm, "ended_by") <- ended
  attr(cm, "converged") <- identical(ended, "nothing invades") && at_equilibrium
  attr(cm, "moves") <- move
  attr(cm, "evaluations") <- evaluations
  attr(cm, "walk") <- if (length(rows) > 0L) do.call(rbind, rows) else data.frame()
  cm
}
