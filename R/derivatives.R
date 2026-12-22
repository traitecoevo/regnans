# Derivatives of invasion fitness and of the selection gradient.
#
# Every method that needs a derivative -- the selection gradient, the mutant
# Hessian behind the ESS test, the resident Jacobian behind convergence
# stability -- obtains it here and never from a stencil of its own. This is the
# one place that decides where a derivative comes from, so that a model able to
# supply exact derivatives (automatic differentiation in plant, closed forms in
# the reference models) can do so without any consumer changing.
#
# A harness that can differentiate its fitness sets closures in
# community$fitness_derivatives when it builds community$fitness_function;
# harness_fd() fills whatever is missing with the finite-difference machinery
# in util_gradient.R and records the source of each. Consumers call
# community_fitness_gradient() and friends and never branch on the source.
#
# Conventions: derivatives are with respect to raw trait values, and consumers
# apply any trait-scale chain rule themselves. `y` is a set of mutant traits
# (one row per point) evaluated against the community's current residents; the
# resident Jacobian differentiates with respect to the resident trait, which
# means re-solving the demographic equilibrium at each stencil point.

##' Control how derivatives are computed.
##'
##' Returns the list of settings read by the derivative functions
##' (\code{\link{community_fitness_gradient}},
##' \code{\link{community_fitness_hessian}},
##' \code{\link{community_selection_gradient_jacobian}}). Pass a list of values
##' to override the defaults; the result lives at
##' \code{community$derivative_control} (see \code{\link{community_start}}).
##'
##' Finite-difference steps are relative (\code{d_*}) with an absolute
##' fallback (\code{eps_*}) for trait values that are numerically zero, as the
##' singular strategies of the reference models are. First derivatives of
##' fitness use the \code{*_gradient} settings; the Hessian and the resident
##' Jacobian use \code{*_second}; the derivative of the selection gradient with
##' respect to model parameters
##' (\code{\link{community_selection_gradient_parameter_jacobian}}) uses
##' \code{*_parameter}. The \code{r_*} settings are the number of
##' successively halved steps combined by Richardson extrapolation; each level of
##' a resident or parameter Jacobian costs two demographic equilibrium solves per
##' column, so they stay at one by default.
##'
##' Every point of a resident Jacobian is solved from the densities and
##' solver state at the centre of the stencil, and every point of a parameter
##' Jacobian from the residents' densities, so the solves are independent: a
##' \code{future::plan()} with several workers solves them in parallel, with
##' the same answer as without one. An error in a solve enters a finite
##' difference divided by the step, and a central difference is itself only
##' good to about the square of its step, so each point is solved to the cube
##' of the stencil's relative step (\code{d_*}, or \code{eps_*} at a trait or
##' parameter of zero, halved at each further Richardson level), or to the
##' community's \code{equilibrium_eps} (\code{\link{demographic_step_control}})
##' where that is tighter: the derivative's error is then set by its step,
##' not by the equilibrium tolerance. With Richardson levels that is the
##' error of a single difference at the finest step; a tighter
##' \code{equilibrium_eps} lets the extrapolation go further. A larger step
##' relaxes the tolerance; a model whose demography cannot be solved that
##' finely warns that the derivative carries the shortfall.
##'
##' \code{resident_jacobian} chooses how the resident Jacobian differentiates
##' through the demographic equilibrium. \code{"stencil"} differences the
##' selection gradient across equilibrium solves, as above.
##' \code{"implicit"} differentiates the equilibrium condition instead: every
##' resident's fitness is zero there, \eqn{s(x, n^*) = 0}, so
##' \eqn{dn^*/dx = -S_n^{-1} S_x} and \eqn{dg/dx = G_x + G_n\, dn^*/dx}, with
##' \eqn{S} the residents' fitness and \eqn{G} their selection gradients, both
##' differentiated at a fixed resident environment, at the
##' \code{*_second} steps. Each point is then one run of the model at given
##' traits and densities, with no equilibrium solve, and its accuracy does not
##' depend on solving anything to the cube of the step.
##'
##' \code{respect_bounds} keeps every stencil over trait values inside the
##' community's bounds. A trait within a step of a bound (a resident sitting
##' on the edge of the box, say) is differenced by a second-order one-sided
##' stencil that faces into the box, in place of the central one that would
##' ask the model for a trait outside it; the step is not shrunk, and bounds
##' too narrow to hold the stencil are an error. A trait whose central stencil
##' fits is differenced exactly as it would be without bounds, and so is a
##' point that is itself outside them. This covers the mutant gradient and
##' Hessian, the resident Jacobian in both forms and the resident block of
##' the coexistence-boundary Jacobian; parameter stencils have no bounds. The
##' bounds are the community's when the derivative is asked for. Because a
##' stencil facing in from a bound reaches two steps from a resident where a
##' central one reaches one, residents within three steps of each other, and
##' not two, are too close for a Jacobian across them when one is that near
##' a bound. Further Richardson levels (\code{r_gradient} and the like above
##' 2) cancel the odd powers of the step a one-sided difference has.
##' \code{FALSE} uses central stencils everywhere.
##'
##' @title Derivative settings
##' @param control A list of values to modify from the defaults.
##' @return A list with elements \code{d_gradient}, \code{eps_gradient},
##' \code{r_gradient}, \code{d_second}, \code{eps_second}, \code{r_hessian},
##' \code{r_jacobian}, \code{d_parameter}, \code{eps_parameter},
##' \code{r_parameter}, \code{resident_jacobian}, \code{respect_bounds}.
##' @author Daniel Falster
##' @export
derivative_control <- function(control = NULL) {
  defaults <- list(
    d_gradient   = 1e-4,
    eps_gradient = 1e-4,
    r_gradient   = 1L,
    d_second     = 1e-3,
    eps_second   = 1e-3,
    r_hessian    = 2L,
    r_jacobian   = 1L,
    d_parameter   = 1e-3,
    eps_parameter = 1e-3,
    r_parameter   = 1L,
    resident_jacobian = "stencil",
    respect_bounds = TRUE
  )

  control <- as.list(control)
  extra <- setdiff(names(control), names(defaults))
  if (length(extra) > 0L) {
    stop("Unknown control parameters ", paste(extra, collapse = ", "))
  }
  ret <- modifyList(defaults, control)

  for (nm in c("d_gradient", "eps_gradient", "d_second", "eps_second",
               "d_parameter", "eps_parameter")) {
    v <- ret[[nm]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v <= 0) {
      stop(nm, " must be a single positive number")
    }
  }
  for (nm in c("r_gradient", "r_hessian", "r_jacobian", "r_parameter")) {
    v <- ret[[nm]]
    if (!is.numeric(v) || length(v) != 1L || v < 1 || v != round(v)) {
      stop(nm, " must be a positive whole number")
    }
    ret[[nm]] <- as.integer(v)
  }
  ret$resident_jacobian <- match.arg(ret$resident_jacobian, c("stencil", "implicit"))
  if (!is.logical(ret$respect_bounds) || length(ret$respect_bounds) != 1L ||
      is.na(ret$respect_bounds)) {
    stop("respect_bounds must be TRUE or FALSE")
  }
  ret
}

## The derivative quantities a harness can provide in the mutant direction.
## Each names a closure `function(y, control)` in community$fitness_derivatives.
fitness_derivative_names <- c("fitness_gradient", "fitness_hessian")

## Communities built before derivative_control existed, or by hand in tests,
## carry no settings; they get the defaults.
community_derivative_control <- function(community) {
  ctrl <- community$derivative_control
  if (is.null(ctrl)) derivative_control() else ctrl
}

## The bounds a stencil over trait coordinates must stay inside: the
## community's, on the raw trait scale, repeated for each of `m` residents in
## the order of as.numeric(community$traits) (every resident's first trait,
## then every resident's second, ...). NULL -- no bounds, every stencil
## central -- when the community has none or
## derivative_control(respect_bounds = FALSE) asks for the plain stencils.
stencil_bounds <- function(bounds, ctrl, m = 1L) {
  ## bounds handed over with the control are the community's at the time of
  ## the call, and stand over any a closure captured when it was built
  if (!is.null(ctrl$bounds)) {
    bounds <- ctrl$bounds
  }
  if (is.null(bounds) || isFALSE(ctrl$respect_bounds)) {
    return(NULL)
  }
  ## named by trait, and by resident where there are several, so that an
  ## error about a stencil can say which coordinate it is
  nm <- rownames(bounds)
  if (!is.null(nm) && m > 1L) {
    nm <- paste0(rep(nm, each = m), "[", rep(seq_len(m), length(nm)), "]")
  }
  list(lower = stats::setNames(rep(as.numeric(bounds[, 1L]), each = m), nm),
       upper = stats::setNames(rep(as.numeric(bounds[, 2L]), each = m), nm))
}

## Mutant points as a matrix with one row per point, following the convention
## of fitness_function(): a bare vector is one point per element for a
## single-trait community and a single point otherwise.
derivative_points <- function(y, trait_names) {
  k <- length(trait_names)
  if (!is.matrix(y)) {
    y <- if (k == 1L) matrix(y, ncol = 1L) else matrix(y, nrow = 1L)
  }
  if (ncol(y) != k) {
    stop("Expected points with ", k, " trait column(s), got ", ncol(y))
  }
  if (nrow(y) == 0L) {
    stop("No trait points to differentiate at")
  }
  colnames(y) <- trait_names
  y
}

community_fitness_function <- function(community) {
  f <- community$fitness_function
  if (!is.function(f)) {
    stop("The community has no fitness function; run community_demography() first")
  }
  f
}

community_fitness_derivative <- function(community, what) {
  fn <- community$fitness_derivatives[[sub("^fitness_", "", what)]]
  if (!is.function(fn)) {
    community_fitness_function(community)
    stop("The community has no ", what, "; its harness was not passed through ",
         "harness_fd() -- see community_start()")
  }
  fn
}

## Fill in finite-difference closures for any derivative the harness did not
## supply, and record where each one comes from. Called by harness_fd() right
## after the harness has built the fitness function.
fd_fill_fitness_derivatives <- function(community) {
  f <- community$fitness_function
  if (!is.function(f)) {
    return(community)
  }
  der <- community$fitness_derivatives
  if (is.null(der)) der <- list()
  source <- character(0)
  bounds <- community$bounds
  if (!is.function(der$gradient)) {
    der$gradient <- function(y, control) fd_fitness_gradient(f, y, control, bounds = bounds)
    source["fitness_gradient"] <- "finite difference"
  } else {
    source["fitness_gradient"] <- "model"
  }
  if (!is.function(der$hessian)) {
    der$hessian <- function(y, control) fd_fitness_hessian(f, y, control, bounds = bounds)
    source["fitness_hessian"] <- "finite difference"
  } else {
    source["fitness_hessian"] <- "model"
  }
  der$source <- source
  community$fitness_derivatives <- der
  community
}

##' Gradient of invasion fitness in the mutant direction.
##'
##' The derivative of invasion fitness \eqn{s(y)} with respect to the mutant
##' trait \eqn{y}, with the residents and their environment held fixed.
##' Evaluated at the residents' own traits this is the selection gradient
##' (\code{\link{community_selection_gradient}}); evaluated elsewhere it is the
##' slope of the fitness landscape. All stencil points are evaluated in a
##' single call to the community's vectorised fitness function.
##'
##' @title Fitness gradient in the mutant direction
##' @param community A \code{community} solved to demographic equilibrium.
##' @param y Trait points to differentiate at, one per row (a bare vector is
##' one point per element for a single trait, or a single point otherwise).
##' Defaults to the residents' traits.
##' @return A \code{nrow(y)} by \code{k} matrix of gradients with the fitness
##' at each point in \code{attr(., "value")}.
##' @author Daniel Falster
##' @export
community_fitness_gradient <- function(community, y = community$traits) {
  trait_names <- community$trait_names
  k <- length(trait_names)
  y <- derivative_points(y, trait_names)
  ctrl <- community_derivative_control(community)
  ## the bounds as they are now: the closure was built with the fitness
  ## function and holds the bounds of that moment (stencil_bounds())
  ctrl$bounds <- community$bounds

  g <- community_fitness_derivative(community, "fitness_gradient")(y, ctrl)
  value <- attr(g, "value")
  if (!is.matrix(g)) {
    g <- matrix(as.numeric(g), ncol = k)
  }
  if (!is.numeric(g) || !identical(dim(g), c(nrow(y), k))) {
    stop("fitness_gradient must return a ", nrow(y), " by ", k, " matrix")
  }
  if (is.null(value)) {
    value <- as.numeric(community_fitness_function(community)(y))
  }
  g <- matrix(as.numeric(g), nrow(y), k)
  dimnames(g) <- list(NULL, trait_names)
  attr(g, "value") <- value
  g
}

## The finite-difference gradient of f at each row of y, in the columns cols
## (all of them by default), the other columns held at the row's values. All
## rows' stencils go to f in one call.
fd_fitness_gradient <- function(f, y, ctrl, cols = seq_len(ncol(y)), bounds = NULL) {
  n <- nrow(y)
  k <- length(cols)
  b <- stencil_bounds(bounds, ctrl)
  stencils <- lapply(seq_len(n), function(i) {
    gradient_points(y[i, cols], eps = ctrl$eps_gradient, d = ctrl$d_gradient,
                    r = ctrl$r_gradient, lower = b$lower[cols], upper = b$upper[cols])
  })
  embedded <- lapply(seq_len(n), function(i) {
    full <- matrix(y[i, ], nrow(stencils[[i]]), ncol(y), byrow = TRUE)
    full[, cols] <- stencils[[i]]
    full
  })
  pts <- rbind(y, do.call(rbind, embedded))
  ff <- as.numeric(f(pts))
  if (length(ff) != nrow(pts)) {
    stop("fitness_function must return one value per row of its argument")
  }
  if (!all(is.finite(ff))) {
    stop("Non-finite fitness at a finite-difference point")
  }

  g <- matrix(NA_real_, n, k)
  pos <- n
  for (i in seq_len(n)) {
    m <- nrow(stencils[[i]])
    yi <- ff[pos + seq_len(m)]
    dim(yi) <- attr(stencils[[i]], "dim_y")
    g[i, ] <- gradient_extrapolate(yi, stencils[[i]], y0 = ff[[i]])
    pos <- pos + m
  }
  attr(g, "value") <- ff[seq_len(n)]
  g
}

##' Hessian of invasion fitness in the mutant direction.
##'
##' The curvature of invasion fitness \eqn{s(y)} with respect to the mutant
##' trait, residents held fixed. At a singular strategy a negative-definite
##' Hessian is the condition for evolutionary stability
##' (\code{\link{community_classify_singularity}}). All stencil points are
##' evaluated in one call to the fitness function.
##'
##' @title Fitness Hessian in the mutant direction
##' @param community A \code{community} solved to demographic equilibrium.
##' @param y A single trait point; defaults to the sole resident's traits.
##' @return A symmetric \code{k} by \code{k} matrix.
##' @author Daniel Falster
##' @export
community_fitness_hessian <- function(community, y = community$traits) {
  y <- derivative_points(y, community$trait_names)
  if (nrow(y) != 1L) {
    stop("community_fitness_hessian takes a single trait point; got ", nrow(y))
  }
  k <- length(community$trait_names)
  ctrl <- community_derivative_control(community)
  ctrl$bounds <- community$bounds

  H <- community_fitness_derivative(community, "fitness_hessian")(y, ctrl)
  if (!is.numeric(H) || length(H) != k * k) {
    stop("fitness_hessian must return a ", k, " by ", k, " matrix")
  }
  H <- matrix(as.numeric(H), k, k)
  dimnames(H) <- list(community$trait_names, community$trait_names)
  H
}

fd_fitness_hessian <- function(f, y, ctrl, bounds = NULL) {
  b <- stencil_bounds(bounds, ctrl)
  util_hessian(f, y[1, ], d = ctrl$d_second, eps = ctrl$eps_second,
               r = ctrl$r_hessian, lower = b$lower, upper = b$upper)
}

##' Jacobian of the selection gradient with respect to the resident traits.
##'
##' How the selection gradients of the residents change as the residents move,
##' each re-solved to demographic equilibrium: for one resident the \code{k}
##' by \code{k} matrix \eqn{J_{ij} = d g_i / d x_j}; for \code{m} residents the
##' \code{mk} by \code{mk} matrix of every resident's gradient with respect to
##' every resident's traits, its gradients and traits stacked as the trait
##' matrix is stored (trait by trait, residents within each). The
##' off-diagonal blocks are how a resident's selection responds to the others
##' through the environment they make. Eigenvalues with negative real parts
##' mean selection carries nearby residents towards the point ---
##' convergence stability. By default each stencil point solves the perturbed
##' community to demographic equilibrium, so this is the expensive derivative:
##' \code{2mk} equilibrium solves per Richardson level. Each is
##' solved from the densities and solver state at the residents, so under a
##' \code{future::plan()} with several workers they run in parallel, with the
##' same answer, and each to the cube of the relative step (see
##' \code{\link{derivative_control}}). With \code{resident_jacobian =
##' "implicit"} in \code{\link{derivative_control}} it differentiates the
##' equilibrium condition instead: \code{2m(k + 1)} runs of the model at given
##' traits and densities per Richardson level, and no equilibrium solve beyond
##' the one at the residents.
##'
##' @title Resident Jacobian of the selection gradient
##' @param community A \code{community} with one or more residents, no two of
##' them within the finite-difference step of each other (an error: the
##' stencil cannot tell them apart).
##' @param birth_rate Birth rates to start each equilibrium solve from, one per
##' resident; defaults to the residents' own. Every stencil point starts from
##' the solve at the residents.
##' @return An \code{mk} by \code{mk} matrix, rows and columns named by trait
##' (and \code{[i]} for resident \code{i} when there are several), with the
##' stacked selection gradient at the residents in
##' \code{attr(., "selection_gradient")}, the \code{m} by \code{mk} Jacobian
##' of the residents' equilibrium birth rates (densities, for the reference
##' models) from the same solves in \code{attr(., "birth_rate_jacobian")},
##' the equilibrium solves it cost in \code{attr(., "evaluations")} and the
##' runs at given traits and densities in \code{attr(., "environments")}.
##' @author Daniel Falster
##' @export
community_selection_gradient_jacobian <- function(community, birth_rate = NULL) {
  trait_names <- community$trait_names
  m <- nrow(community$traits)
  if (m < 1L) {
    stop("community_selection_gradient_jacobian needs at least one resident")
  }
  x <- as.numeric(community$traits)
  gradient <- singularity_gradient_fn(community, m, birth_rate = birth_rate)
  ## a community already at equilibrium is the centre of the stencil and its
  ## warm start, saving a solve; asked to start from other birth rates, solve
  if (is.null(birth_rate) && community_at_equilibrium(community)) {
    attr(gradient, "prime")(community)
  }
  g0 <- gradient(x)
  ctrl <- community_derivative_control(community)
  J <- resident_jacobian(gradient, x, ctrl)
  ## a stencil point that merged two residents was refused, leaving the
  ## Jacobian across them undefined (the solvers back off from such a point;
  ## a caller asking for the Jacobian there has residents too close to tell
  ## apart)
  if (attr(gradient, "refused")() > 0L) {
    near <- residents_merged(x, m, length(trait_names), ctrl, reach = 2, bounds = community$bounds)
    stop("community_selection_gradient_jacobian: ",
         if (nrow(near) > 0L)
           paste(sprintf("residents %d and %d", near[, 1], near[, 2]), collapse = "; ")
         else "two residents",
         " are within the finite-difference step of each other, so the Jacobian across them is undefined")
  }
  labels <- resident_labels(trait_names, m)
  dimnames(J) <- list(labels, labels)
  dimnames(attr(J, "birth_rate_jacobian")) <- list(resident_labels("birth_rate", m), labels)
  names(g0) <- labels
  attr(J, "selection_gradient") <- g0
  attr(J, "evaluations") <- attr(gradient, "evaluations")()
  attr(J, "environments") <- attr(gradient, "environments")()
  J
}

## The resident Jacobian of a stacked gradient closure (singularity_gradient_fn)
## at x, raw trait units, with the Jacobian of the residents' equilibrium
## birth rates from the same solves in attr(., "birth_rate_jacobian").
## Solvers that already hold the closure call this directly, so the stencil
## shares its warm starts and its count of solves. The closure evaluates the
## stencil's points, apart under a plan.
resident_jacobian <- function(gradient, x, ctrl) {
  if (identical(ctrl$resident_jacobian, "implicit")) {
    return(implicit_resident_jacobian(gradient, x, ctrl))
  }
  evaluate <- function(points, step) {
    lapply(attr(gradient, "points")(points, step), function(g) c(g, attr(g, "birth_rate")))
  }
  b <- gradient_stencil_bounds(gradient, ctrl)
  J <- util_jacobian(gradient, x, d = ctrl$d_second, eps = ctrl$eps_second,
                     r = ctrl$r_jacobian, evaluate = evaluate,
                     lower = b$lower, upper = b$upper)
  n <- length(x)
  structure(J[seq_len(n), , drop = FALSE],
            birth_rate_jacobian = J[-seq_len(n), , drop = FALSE])
}

## The same Jacobian by implicit differentiation of the equilibrium at x
## (derivative_control(resident_jacobian = "implicit")). With u = (x, n) the
## residents' traits and densities, fixed_environment_jacobian() gives the
## derivatives of (G, S) -- every resident's selection gradient and fitness --
## with the environment those residents make at u held, not re-solved. The
## equilibrium S(x, n*) = 0 then gives dn*/dx = -S_n^-1 S_x, which is
## (I - f_n)^-1 f_x for the one-generation map f = n exp(S). A resident at
## zero density is not held at S = 0, so the equilibrium condition does not
## determine its response. A point at which residents have merged is refused
## by the closure, leaving the Jacobian undefined, as the stencil leaves it;
## residents close enough for a stencil point to merge them, one of them
## driven out, are refused as merged too, the cause rather than the symptom.
implicit_resident_jacobian <- function(gradient, x, ctrl) {
  nx <- length(x)
  undefined <- function(m) {
    structure(matrix(NA_real_, nx, nx), birth_rate_jacobian = matrix(NA_real_, m, nx))
  }
  g0 <- gradient(x)
  n <- as.numeric(attr(gradient, "last")()$birth_rate)
  m <- length(n)
  if (anyNA(g0)) {
    return(undefined(m))
  }
  present <- is.finite(n) & n > 0
  if (!all(present) && nrow(residents_merged(x, m, nx / m, ctrl, reach = 2,
                                             bounds = attr(gradient, "bounds"))) > 0L) {
    attr(gradient, "refuse")()
    return(undefined(m))
  }
  if (!all(present)) {
    stop("The implicit resident Jacobian needs every resident at a positive density, but ",
         "resident(s) ", paste(which(!present), collapse = ", "),
         " are at zero at equilibrium; drop them, or use resident_jacobian = \"stencil\" ",
         "in derivative_control()")
  }
  D <- fixed_environment_jacobian(gradient, c(x, n), ctrl)
  if (anyNA(D)) {
    return(undefined(m))
  }
  ix <- seq_len(nx)
  i_n <- nx + seq_len(m)
  dn <- tryCatch(-solve(D[i_n, i_n, drop = FALSE], D[i_n, ix, drop = FALSE]),
                 error = function(e) {
                   stop("The residents' fitness does not determine their equilibrium densities ",
                        "(its Jacobian in the densities is singular: ", conditionMessage(e), "), ",
                        "so the implicit resident Jacobian is undefined here", call. = FALSE)
                 })
  structure(D[ix, ix, drop = FALSE] + D[ix, i_n, drop = FALSE] %*% dn,
            birth_rate_jacobian = dn)
}

## The Jacobian of the stacked selection gradients and fitness of the
## residents, (G, S), with respect to u = (x, n), the environment at u held.
## By central differences across runs of the model at given traits and
## densities, which the gradient closure evaluates (apart under a plan). This
## is where a harness that can differentiate its demography and the mixed
## second derivatives of its fitness would supply these blocks instead.
fixed_environment_jacobian <- function(gradient, u, ctrl) {
  ## the traits stay inside their bounds; the densities have none here (a
  ## relative step never takes a positive density to zero)
  b <- gradient_stencil_bounds(gradient, ctrl)
  if (!is.null(b)) {
    extra <- length(u) - length(b$lower)
    b <- list(lower = c(b$lower, rep(-Inf, extra)), upper = c(b$upper, rep(Inf, extra)))
  }
  util_jacobian(NULL, u, d = ctrl$d_second, eps = ctrl$eps_second, r = ctrl$r_jacobian,
                evaluate = attr(gradient, "environment_points"),
                lower = b$lower, upper = b$upper)
}

## The bounds on the stacked resident traits a gradient closure
## (singularity_gradient_fn()) differentiates over; NULL for a closure that
## carries none (one built by hand in a test) or when the control asks for
## plain stencils.
gradient_stencil_bounds <- function(gradient, ctrl) {
  m <- attr(gradient, "m")
  stencil_bounds(attr(gradient, "bounds"), ctrl, m = if (is.null(m)) 1L else m)
}

## The community a stencil point is solved in. A solve's error enters a
## finite difference divided by the step, and a central difference's own
## truncation error is about the square of the step, so each point is solved
## to the cube of the stencil's relative step (or to the community's tolerance
## where that is tighter): the solves then add no more than the stencil
## itself, and the derivative's error is set by its step. Given the
## discretisation of the stencil's centre (community_discretisation()), every
## point is solved on it, for a model that discretises adaptively: otherwise
## each point re-chooses its own steps and the change enters the difference
## over the step (plant#653).
stencil_community <- function(community, step, discretisation = NULL) {
  community$demography_control$equilibrium_eps <-
    min(community$demography_control$equilibrium_eps, step^3)
  community_freeze_discretisation(community, discretisation, step)
}

## A stencil point whose solve stopped short of its tolerance puts its error,
## over the step, back into the derivative.
stencil_check_converged <- function(values, stencil) {
  n <- sum(!vapply(values, function(v) isTRUE(attr(v, "converged")), logical(1)))
  if (n > 0L) {
    warning(sprintf(paste0(
      "%d of %d finite-difference points did not reach their equilibrium tolerance ",
      "(%g, the cube of the step), so the derivative carries their error over the step; ",
      "a larger step in derivative_control() relaxes the tolerance, and more equilibrium_nsteps ",
      "helps a solve that was still converging"),
      n, length(values), stencil$demography_control$equilibrium_eps), call. = FALSE)
  }
}

##' Jacobian of the selection gradient with respect to model parameters.
##'
##' How the selection gradients of the residents change as model parameters
##' move, the residents held at their traits and re-solved to demographic
##' equilibrium under the changed model: the \code{mk} by \code{np} matrix
##' \eqn{\partial g / \partial p}, its rows stacked as in
##' \code{\link{community_selection_gradient_jacobian}}. With that Jacobian it
##' gives the sensitivity of a singular strategy or coalition
##' (\code{\link{community_parameter_sensitivity}}).
##'
##' A parameter enters through \code{parameter}, a function from a parameter
##' vector to a community: \code{\link{community_parameter_map}} builds one for
##' a model with an explicit harness, and any function that rebuilds the
##' community from \code{p} will do for another model or for an input that is
##' not a harness parameter. Each column is a central difference, two
##' equilibrium solves per Richardson level, warm-started from the residents'
##' densities and solved to the cube of the relative step, with steps from
##' \code{\link{derivative_control}} (\code{d_parameter},
##' \code{eps_parameter}, \code{r_parameter}) of the community. Under a
##' \code{future::plan()} with several workers the solves
##' run in parallel, with the same answer, and \code{parameter} runs on the
##' workers: under a plan whose workers are separate processes (anything but
##' \code{multicore}) it must not hold a solved plant community, whose fitness
##' function holds the SCM; that is an error.
##'
##' @title Parameter Jacobian of the selection gradient
##' @param community A \code{community} with one or more residents, built by
##' \code{parameter(p)}.
##' @param parameter A function taking a numeric vector like \code{p} and
##' returning a \code{community} with the same traits (its residents are
##' replaced by those of \code{community}).
##' @param p The parameter values at which \code{community} was built. Needed
##' for a function written by the caller; for a map from
##' \code{\link{community_parameter_map}} they are read from the community
##' (\code{\link{community_parameter_values}}), and a \code{p} given must
##' agree with them.
##' @param birth_rate Birth rates to start each equilibrium solve from, one per
##' resident; defaults to the residents' own.
##' @return An \code{mk} by \code{np} matrix, rows named as in
##' \code{\link{community_selection_gradient_jacobian}} and columns by
##' \code{names(p)}, with the equilibrium solves it cost in
##' \code{attr(., "evaluations")}.
##' @examples
##' comm <- community_start(bounds(x = c(-2, 2)), trait_scale = "linear",
##'                         harness = harness_dd99(x0 = 0.3)) |>
##'   community_add(trait_matrix(0, "x"), birth_rate = 100) |>
##'   community_demography()
##' # away from the singular strategy, moving its optimum x0 tilts selection
##' community_selection_gradient_parameter_jacobian(
##'   comm, community_parameter_map(comm, c("x0", "sigma_K")))
##' @author Daniel Falster
##' @export
community_selection_gradient_parameter_jacobian <- function(community, parameter,
                                                            p = NULL,
                                                            birth_rate = NULL) {
  m <- nrow(community$traits)
  if (m < 1L) {
    stop("community_selection_gradient_parameter_jacobian needs at least one resident")
  }
  p <- check_parameter_values(parameter, p, community)
  x <- as.numeric(community$traits)
  n <- if (is.null(birth_rate)) as.numeric(community$birth_rate) else as.numeric(birth_rate)
  ctrl <- community_derivative_control(community)
  ## every point starts from the same densities, so they are independent and
  ## go through the parallel map
  evaluations <- 0L
  evaluate <- function(points, step) {
    g <- parameter_gradient_points(points, parameter, names(p), community$trait_names, x, m, n, step,
                                   community)
    evaluations <<- evaluations + attr(g, "evaluations")
    g
  }
  G <- util_jacobian(NULL, p, d = ctrl$d_parameter, eps = ctrl$eps_parameter,
                     r = ctrl$r_parameter, evaluate = evaluate)
  dimnames(G) <- list(resident_labels(community$trait_names, m), names(p))
  attr(G, "evaluations") <- evaluations
  G
}

## The points of a parameter stencil (full parameter vectors), through the
## parallel map, every one solved from birth_rate: a list of values with the
## solves they took in attr(., "evaluations"). A point whose solve failed is
## raised after the others are counted, and one that stopped short of the
## stencil's tolerance warns (stencil_check_converged()). With `probe` each
## point's values carry the probe's after the gradient.
parameter_gradient_points <- function(points, parameter, names, trait_names, x, m, birth_rate, step,
                                      community, probe = NULL) {
  g <- regnans_map(points, parameter_gradient_point, parameter = parameter, names = names,
                   trait_names = trait_names, x = x, m = m, birth_rate = birth_rate, step = step,
                   probe = probe, discretisation = community_discretisation(community))
  failed <- vapply(g, inherits, logical(1), "error")
  evaluations <- sum(vapply(g[!failed], attr, integer(1), "evaluations"))
  if (any(failed)) stop(g[[which(failed)[1L]]])
  stencil_check_converged(g, stencil_community(community, step))
  structure(g, evaluations = evaluations)
}

## One point of the parameter Jacobian's stencil: the selection gradient at
## the residents x of the community parameter(q) builds, solved from
## birth_rate to the stencil's tolerance (stencil_community()), with the
## solves it took and whether the last converged; with `probe`, its values
## after the gradient (boundary_probe()). Residents merged at x give NA, as
## singularity_gradient_fn() does. Each is solved on the centre's
## discretisation where the model has one (stencil_community()). Runs on a
## worker under a plan; returns the error rather than raising it, so the other
## points' solves are counted.
parameter_gradient_point <- function(q, parameter, names, trait_names, x, m, birth_rate, step,
                                     probe = NULL, discretisation = NULL) {
  tryCatch({
    comm <- parameter_community(parameter, stats::setNames(q, names), trait_names)
    gradient <- singularity_gradient_fn(stencil_community(comm, step, discretisation), m,
                                        birth_rate = birth_rate)
    g <- gradient(x)
    last <- attr(gradient, "last")()
    if (!is.null(probe)) {
      g <- c(g, if (is.null(last)) rep(NA_real_, probe$n) else boundary_probe(last, probe))
    }
    structure(g, evaluations = attr(gradient, "evaluations")(), converged = isTRUE(attr(last, "converged")))
  }, error = function(e) e)
}

## The parameter values `community` was built at, as a named numeric vector.
## For a map from community_parameter_map() they are read from the community
## (a p given must agree with them: a sensitivity taken at one p of a
## community built at another is wrong without looking it); otherwise p must
## be given, named p, or p[1], p[2], ... unless it has names.
check_parameter_values <- function(parameter, p, community) {
  if (!is.function(parameter)) {
    stop("parameter must be a function p -> community; ",
         "community_parameter_map() builds one for an explicit harness")
  }
  if (!is.null(attr(parameter, "pars"))) {
    own <- community_parameter_values(community, parameter)
    if (!is.null(p) && !isTRUE(all.equal(as.numeric(p), as.numeric(own)))) {
      stop("The community was built at ", paste(names(own), signif(own, 6), sep = " = ", collapse = ", "),
           ", not at the p given; leave p out to use its own values")
    }
    return(own)
  }
  if (is.null(p)) {
    stop("Give p, the parameter values the community was built at ",
         "(only a map from community_parameter_map() can read them from the community)")
  }
  if (!is.numeric(p) || length(p) < 1L || !all(is.finite(p))) {
    stop("p must be a vector of finite numbers")
  }
  if (is.null(names(p))) {
    names(p) <- if (length(p) == 1L) "p" else sprintf("p[%d]", seq_along(p))
  }
  p
}

## The community parameter(p) builds, checked to be a model of the given
## traits.
parameter_community <- function(parameter, p, trait_names) {
  comm <- parameter(p)
  if (!inherits(comm, "community") || !identical(comm$trait_names, trait_names)) {
    stop("parameter(p) must return a community with the traits ",
         paste(trait_names, collapse = ", "))
  }
  comm
}

##' Check a harness's derivatives against finite differences.
##'
##' Every derivative a model supplies must agree with a finite difference of
##' its own fitness function; this is the contract a harness author signs by
##' advertising a derivative (\code{harness$provides}). The check evaluates each
##' advertised quantity at \code{n_points} well-spread points inside the
##' community's bounds (on its trait scale) and compares every entry with a
##' three-level Richardson finite difference. A harness that advertises nothing
##' has nothing to check and returns an empty table.
##'
##' Call it from a package's own tests with a tolerance suited to the model:
##' the reference models agree to machine precision; a model whose fitness
##' comes from an adaptive ODE integration needs something like
##' \code{tol_rel = 1e-2}. The absolute tolerance exists for entries that are
##' close to zero, where the finite-difference reference itself is only good to
##' its roundoff floor --- about \code{1e-7} for a second difference of an
##' order-one fitness with the default steps.
##'
##' @title Verify model-supplied derivatives
##' @param community A \code{community}; solved to demographic equilibrium if it
##' has residents (an empty community is solved here).
##' @param n_points Number of trait points to test at.
##' @param tol_rel,tol_abs An entry passes when
##' \code{abs(model - fd) <= tol_abs + tol_rel * abs(fd)}.
##' @return Invisibly, a data frame with one row per entry checked:
##' \code{quantity}, \code{point}, \code{entry}, \code{model}, \code{fd},
##' \code{abs_err}, \code{rel_err}, \code{pass}. Any failure is an error of
##' class \code{derivative_check_error} carrying the table as \code{$results}.
##' @author Daniel Falster
##' @export
harness_check_derivatives <- function(community, n_points = 5, tol_rel = 1e-4,
                                      tol_abs = 1e-6) {
  provides <- intersect(community$harness$provides, fitness_derivative_names)
  trait_names <- community$trait_names
  k <- length(trait_names)
  empty <- data.frame(quantity = character(0), point = integer(0),
                      entry = character(0), model = numeric(0), fd = numeric(0),
                      abs_err = numeric(0), rel_err = numeric(0),
                      pass = logical(0), stringsAsFactors = FALSE)
  if (length(provides) == 0L) {
    return(invisible(empty))
  }
  if (!is.function(community$fitness_function)) {
    community <- community_demography(community)
  }
  f <- community_fitness_function(community)
  der <- community$fitness_derivatives
  if (!identical(unname(der$source[provides]), rep("model", length(provides)))) {
    stop("The harness advertises ", paste(provides, collapse = ", "),
         " but the community carries no model-supplied closure for it")
  }
  ctrl <- community_derivative_control(community)
  reference <- modifyList(ctrl, list(r_gradient = 3L, r_hessian = 3L))
  y <- derivative_check_points(community, n_points)

  rows <- list()
  add <- function(quantity, point, entry, model, fd) {
    rows[[length(rows) + 1L]] <<- data.frame(
      quantity = quantity, point = point, entry = entry,
      model = model, fd = fd, stringsAsFactors = FALSE)
  }
  if ("fitness_gradient" %in% provides) {
    g_model <- community_fitness_gradient(community, y)
    g_fd <- fd_fitness_gradient(f, y, reference, bounds = community$bounds)
    for (i in seq_len(nrow(y))) {
      for (d in seq_len(k)) {
        add("fitness_gradient", i, trait_names[d], g_model[i, d], g_fd[i, d])
      }
    }
  }
  if ("fitness_hessian" %in% provides) {
    for (i in seq_len(nrow(y))) {
      H_model <- community_fitness_hessian(community, y[i, , drop = FALSE])
      H_fd <- fd_fitness_hessian(f, y[i, , drop = FALSE], reference, bounds = community$bounds)
      for (d in seq_len(k)) {
        for (e in seq_len(k)) {
          add("fitness_hessian", i, paste(trait_names[d], trait_names[e], sep = ":"),
              H_model[d, e], H_fd[d, e])
        }
      }
    }
  }
  results <- do.call(rbind, rows)
  results$abs_err <- abs(results$model - results$fd)
  results$rel_err <- results$abs_err / pmax(abs(results$fd), .Machine$double.eps)
  results$pass <- results$abs_err <= tol_abs + tol_rel * abs(results$fd)

  if (!all(results$pass)) {
    worst <- results[which.max(results$abs_err / (tol_abs + tol_rel * abs(results$fd))), ]
    stop(structure(class = c("derivative_check_error", "error", "condition"), list(
      message = sprintf(
        "%d of %d derivative entries disagree with finite differences; worst is %s[%s] at point %d: model %g, finite difference %g",
        sum(!results$pass), nrow(results), worst$quantity, worst$entry,
        worst$point, worst$model, worst$fd),
      call = NULL, results = results)))
  }
  invisible(results)
}

## Well-spread, deterministic points inside the bounds on the trait scale (a
## Kronecker sequence with the generalised golden ratio), kept off the edges.
derivative_check_points <- function(community, n) {
  trait_names <- community$trait_names
  k <- length(trait_names)
  tf <- community_trait_transform(community)
  lo <- tf$fwd(community$bounds[, 1])
  hi <- tf$fwd(community$bounds[, 2])
  if (any(!is.finite(lo) | !is.finite(hi))) {
    stop("harness_check_derivatives needs finite bounds on the trait scale")
  }
  frac <- util_kronecker_points(n, k)
  z <- sweep(sweep(0.05 + 0.9 * frac, 2, hi - lo, "*"), 2, lo, "+")
  y <- tf$inv(z)
  dim(y) <- c(n, k)
  colnames(y) <- trait_names
  y
}

## The marginal quantities of a coexistence boundary at a solved community
## (community_solve_boundary()): for an invasion boundary the fitness gradient
## and the fitness at the marginal mutant y, for a branching boundary the
## determinant of resident `which`'s Hessian, which crosses zero with any of
## its eigenvalues and is smooth where they cross.
boundary_probe <- function(community, probe) {
  if (identical(probe$type, "invasion")) {
    G <- community_fitness_gradient(community, matrix(probe$y, nrow = 1L))
    c(as.numeric(G), attr(G, "value"))
  } else {
    det(community_fitness_hessian(community, community$traits[probe$which, , drop = FALSE]))
  }
}

## The Jacobian of a coexistence boundary's residual (boundary_residual_fn())
## at the unknowns u: the residents' columns by the resident stencil of
## singularity_gradient_fn(), each point solved to the cube of the step from
## the centre's densities and solver state, through the parallel map; the
## marginal mutant's exactly, from the mutant-direction derivatives at the
## centre (no solves; the selection gradients do not depend on it); the free
## parameter's by the parameter stencil (parameter_gradient_point()), one
## column per free parameter (one for a point, two for the rectangular
## Jacobian a continuation takes its tangent from). Both stencils carry the
## probe's values after the gradients. Residents within a stencil step of
## each other are an error, as for the resident Jacobian. The equilibrium
## solves it cost are in attr(., "evaluations").
community_boundary_jacobian <- function(residual, u) {
  info <- attr(residual, "info")
  if (!all(is.finite(residual(u)))) {
    stop("community_boundary_jacobian: the residual is not finite at u (residents merged)")
  }
  centre <- attr(residual, "last")()
  v <- boundary_unknowns(u, info)
  probe <- boundary_probe_spec(info, v$y)
  ctrl <- community_derivative_control(centre)
  m <- info$m
  seed <- as.numeric(centre$birth_rate)

  gradient <- singularity_gradient_fn(centre, m, probe = probe)
  attr(gradient, "prime")(centre)
  bx <- gradient_stencil_bounds(gradient, ctrl)
  Jx <- util_jacobian(NULL, v$x, d = ctrl$d_second, eps = ctrl$eps_second, r = ctrl$r_jacobian,
                      evaluate = attr(gradient, "points"), lower = bx$lower, upper = bx$upper)
  if (attr(gradient, "refused")() > 0L) {
    stop("community_boundary_jacobian: two residents are within the finite-difference step of each other, ",
         "so the Jacobian across them is undefined")
  }
  evaluations <- attr(gradient, "evaluations")()
  Jp <- util_jacobian(NULL, v$p[info$free], d = ctrl$d_parameter, eps = ctrl$eps_parameter,
                      r = ctrl$r_parameter,
    evaluate = function(points, step) {
      full <- lapply(points, function(q) replace(v$p, info$free, q))
      g <- parameter_gradient_points(full, info$parameter, names(v$p), info$trait_names, v$x, m, seed,
                                     step, centre, probe)
      evaluations <<- evaluations + attr(g, "evaluations")
      g
    })
  J <- if (identical(info$type, "invasion")) {
    k <- info$k
    y <- matrix(v$y, nrow = 1L)
    G <- community_fitness_gradient(centre, y)
    Jy <- rbind(matrix(0, m * k, k), community_fitness_hessian(centre, y), matrix(as.numeric(G), 1L, k))
    cbind(Jx, Jy, Jp)
  } else {
    cbind(Jx, Jp)
  }
  dimnames(J) <- list(info$residual_names, info$unknown_names)
  attr(J, "evaluations") <- evaluations
  J
}
