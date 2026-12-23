# harness_dd99() on a model that discretises adaptively, for the solvers that
# compare selection across residents.
#
# A solve that refines chooses its "discretisation" d from the first
# resident's trait: +1 or -1 by the parity of the cell of width 1e-5 the
# trait's magnitude falls in, with the trait's sign. It adds
# eps * d * (y - x_1) to invasion fitness, so the residents' own fitness is
# unchanged and every selection gradient is shifted by eps * d, which jumps
# by 2 * eps from one cell to the next as plant's does when refinement adds a
# node. With eps = 1.05e-3 the refined gradient of the monomorphic model,
# -x + eps * d(x), has no root: it is within 5e-6 of zero nowhere. Frozen at
# d the gradient is smooth and its root is eps * d.
harness_dd99_adaptive <- function(eps = 1.05e-3, ...) {
  h <- harness_dd99(...)
  counts <- new.env()
  counts$refined <- 0L
  counts$replayed <- 0L
  h$counts <- counts
  h$eps <- eps
  update <- h$fns$update_fitness_function
  h$fns$update_fitness_function <- function(community) {
    community <- update(community)
    if (nrow(community$traits) == 0L) {
      return(community)
    }
    counts <- community$harness$counts
    eps <- community$harness$eps
    x1 <- community$traits[1, 1]
    if (is.null(community$frozen)) {
      counts$refined <- counts$refined + 1L
      parity <- floor(abs(x1) * 1e5 + 0.5) %% 2
      d <- (if (x1 < 0) -1 else 1) * (if (parity == 0) 1 else -1)
    } else {
      counts$replayed <- counts$replayed + 1L
      d <- community$frozen$d
    }
    community$disc <- list(d = d)
    f <- community$fitness_function
    community$fitness_function <- function(x) f(x) + eps * d * (as.numeric(x) - x1)
    g <- community$fitness_derivatives$gradient
    if (is.function(g)) {
      community$fitness_derivatives$gradient <- function(y, control) g(y, control) + eps * d
    }
    community
  }
  h$fns$discretisation <- function(community) community$disc
  h$fns$freeze_discretisation <- function(community, discretisation, step, ...) {
    community$frozen <- discretisation
    community
  }
  h$fns$discretisation_frozen <- function(community) !is.null(community$frozen)
  class(h) <- c("harness_dd99_adaptive", class(h))
  h
}
