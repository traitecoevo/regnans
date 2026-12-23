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
##' any outside the community's bounds. A neighbour \emph{invades} if its
##' fitness exceeds \code{max(threshold * floor, fitness_min)}, where
##' \code{floor} is the largest magnitude of the residents' own fitness in
##' that stand: at a demographic equilibrium that is zero, so what it measures
##' is the stand's numerical zero. The best invader is tried first, then the
##' next, up to \code{tries} of them. One takes the resident's place if, at the
##' demographic equilibrium of the new set, every resident persists (a
##' positive, finite birth rate, none recorded as excluded, no two merged) and
##' the strategy it replaced cannot invade. An invader that the replaced
##' strategy can invade back beside is not taken, and is counted as
##' \emph{coexisting}; one whose arrival loses a resident, or whose
##' equilibrium cannot be solved, is not taken and is counted as \emph{not
##' viable}.
##'
##' A sweep visits every resident once. The step doubles, up to
##' \code{step_max}, after three sweeps in a row in which a resident was
##' replaced, and halves after a sweep in which none was or which returned to
##' an earlier set of residents. The walk ends when the step would fall below
##' \code{step_min}, and \code{attr(., "ended_by")} says how:
##' \describe{
##'   \item{\code{"nothing invades"}}{no neighbour of any resident invades at
##'     the smallest step. The only ending that counts as converged.}
##'   \item{\code{"invaders coexist"}}{neighbours invade, and each one tried
##'     can be invaded back by the resident it would replace: for one
##'     resident, the mark of a branching point.}
##'   \item{\code{"invaders not viable"}}{neighbours invade, but with any of
##'     those tried in place a resident is lost or the equilibrium cannot be
##'     solved.}
##'   \item{\code{"going round"}}{the walk returned to an earlier set of
##'     residents at the smallest step.}
##'   \item{\code{"move budget"}, \code{"cpu budget"}}{a limit of the call
##'     (\code{max_moves}, \code{max_cpu}), and no statement about the model.}
##' }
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
##' @param max_moves The most replacements to make.
##' @param max_cpu A budget in CPU seconds for the walk, checked between
##' equilibrium solves and passed to each as its own budget
##' (\code{demographic_step_control(equilibrium_max_cpu = )}).
##' @param birth_rate Birth rates to start the first equilibrium solve from,
##' one per resident; thereafter each solve starts from the last.
##' @param common_schedule With two or more residents, solve every
##' equilibrium on a discretisation common to the residents (see Details).
##' @param progress A function called with each row of the record as it is
##' made, for logging a long walk.
##' @return The \code{community} at the walk's end, solved to demographic
##' equilibrium. Attributes record the walk: \code{ended_by};
##' \code{converged} (true for \code{"nothing invades"}); \code{moves};
##' \code{evaluations} (the equilibrium solves it cost); and \code{walk}, a
##' data frame with one row for each resident examined: the move count, CPU
##' seconds, step, which resident, the floor, how many neighbours there were
##' and how many invade, the best and worst neighbour's fitness, the fitness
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
                           progress = NULL) {
  trait_names <- community$trait_names
  k <- length(trait_names)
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
      is.na(fitness_min) || fitness_min < 0) {
    stop("threshold must be positive and fitness_min zero or more")
  }
  if (!positive(tries) || !positive(max_moves)) {
    stop("tries and max_moves must be positive")
  }
  scale_of <- if (is.null(scale)) {
    function(x) rep(1, k)
  } else if (is.function(scale)) {
    function(x) {
      s <- as.numeric(scale(stats::setNames(x, trait_names)))
      if (length(s) != k || any(!is.finite(s)) || any(s <= 0)) {
        stop("scale must return one positive number per trait (", k, ")")
      }
      s
    }
  } else {
    if (!is.numeric(scale) || length(scale) != k || any(!is.finite(scale)) || any(scale <= 0)) {
      stop("scale must be one positive number per trait (", k, "), or a function returning them")
    }
    function(x) as.numeric(scale)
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
      comm$demography_control$equilibrium_max_cpu <- min(own_budget, max(max_cpu - cpu(), 1))
    }
    comm <- community_add(comm, trait_matrix(X, trait_names), birth_rate = birth_rate)
    comm$demography_state <- state
    evaluations <<- evaluations + 1L
    community_demography(comm)
  }
  persists <- function(comm) {
    br <- as.numeric(comm$birth_rate)
    length(attr(comm, "excluded")) == 0L && length(br) == m && all(is.finite(br) & br > 0)
  }
  fitness <- function(comm, M) {
    as.numeric(comm$fitness_function(trait_matrix(M, trait_names)))
  }
  dirs <- as.matrix(expand.grid(rep(list(c(-1, 0, 1)), k)))
  dirs <- dirs[rowSums(abs(dirs)) > 0, , drop = FALSE]
  labels <- resident_labels(trait_names, m)

  ## the residents on the search scale, clamped into the bounds as a
  ## singularity solve's start is
  Z <- matrix(pmin(pmax(as.numeric(tf$fwd(x0)), rep(z_lo, each = m)), rep(z_hi, each = m)), m, k)
  X <- matrix(tf$inv(as.numeric(Z)), m, k)
  if (nrow(residents_merged(as.numeric(X), m, k, ctrl)) > 0L) {
    stop("x0 has residents at the same traits; a walk needs distinct residents")
  }
  cm <- resident(X, singularity_seed_birth_rate(community, m, birth_rate), NULL)
  if (!persists(cm)) {
    stop("The starting residents do not all persist (birth rates ",
         paste(signif(as.numeric(cm$birth_rate), 4), collapse = ", "), ")")
  }

  h <- step
  rows <- list()
  visited <- list()
  failures <- character(0)
  move <- 0L
  run <- 0L
  ended <- NULL
  repeat {
    moved <- FALSE
    back_again <- FALSE
    decisions <- character(0)
    for (i in seq_len(m)) {
      if (move >= max_moves) { ended <- "move budget"; break }
      if (cpu() > max_cpu) { ended <- "cpu budget"; break }
      sc <- scale_of(X[i, ])
      cand <- t(Z[i, ] + t(dirs) * (h * sc))
      cand <- cand[apply(cand, 1, function(z) all(z > z_lo & z < z_hi)), , drop = FALSE]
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
        if (cpu() > max_cpu) { ended <- "cpu budget"; break }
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
        if (is.null(trial) || !persists(trial)) {
          unviable <- unviable + 1L
          next
        }
        returns <- fitness(trial, X[i, , drop = FALSE])
        if (is.finite(returns) && returns > max(threshold * max(abs(fitness(trial, X2))), fitness_min)) {
          coexist <- coexist + 1L
          next
        }
        taken <- j
        back <- returns
        break
      }
      decision <- if (!is.null(taken)) "replaced" else if (length(order_w) == 0L) "nothing invades" else
        if (unviable == 0L) "invaders coexist" else "invaders not viable"
      row <- data.frame(move = move, cpu = cpu(), step = h, resident = i, floor = own,
                        n_neighbours = nrow(cand), n_invade = length(order_w),
                        w_best = if (length(w) > 0L) max(w) else NA_real_,
                        w_worst = if (length(w) > 0L) min(w) else NA_real_,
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
        visited[[length(visited) + 1L]] <- Z
        Z[i, ] <- cand[taken, ]
        X[i, ] <- cand_x[taken, ]
        cm <- trial
        move <- move + 1L
        moved <- TRUE
        ## back at a set of residents seen before the one just left
        scales <- matrix(vapply(seq_len(m), function(r) scale_of(X[r, ]), numeric(k)),
                         m, k, byrow = TRUE)
        earlier <- utils::head(visited, -1L)
        if (any(vapply(earlier, function(V) all(abs(V - Z) < 0.5 * h * scales), logical(1)))) {
          back_again <- TRUE
        }
      }
    }
    if (!is.null(ended)) break
    if (!moved || back_again) {
      run <- 0L
      if (h / 2 < step_min) {
        ended <- if (back_again) {
          "going round"
        } else if (all(decisions == "nothing invades")) {
          "nothing invades"
        } else if (any(decisions == "invaders not viable")) {
          "invaders not viable"
        } else {
          "invaders coexist"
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
  attr(cm, "ended_by") <- ended
  attr(cm, "converged") <- identical(ended, "nothing invades")
  attr(cm, "moves") <- move
  attr(cm, "evaluations") <- evaluations
  attr(cm, "walk") <- do.call(rbind, rows)
  cm
}
