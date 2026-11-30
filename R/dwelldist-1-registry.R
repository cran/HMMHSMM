# Registry for HSMM dwell-time distributions, mirrors the obsdist registry
# in distributions-1-registry.R. Kept separate because dwell distributions
# initialize from a vector of already-extracted dwell durations (not raw
# cluster data), and "shift" is handled outside of params since it's
# integer-valued and estimated via discrete search rather than continuous
# optimisation.

.dwelldist_registry <- new.env(parent = emptyenv())

register_dwelldist <- function(name, params, dfun, rfun, init_fun,
                               reest_fun = NULL, survivor_fun = NULL) {
  
  if (!is.character(name) || length(name) != 1L || nchar(name) == 0) {
    stop("'name' must be a single non-empty character string.")
  }
  if (!is.list(params) || is.null(names(params)) || any(names(params) == "")) {
    stop("'params' must be a named list.")
  }
  if ("shift" %in% names(params)) {
    stop("'params' should not include 'shift' -- it is handled ",
         "separately by init_fun/reest_fun.")
  }
  if (!all(unlist(params) %in% c("identity", "log", "logit"))) {
    stop("each entry in 'params' must be one of 'identity', 'log', 'logit'.")
  }
  if (!is.function(dfun) || !is.function(rfun) || !is.function(init_fun)) {
    stop("'dfun', 'rfun', and 'init_fun' must all be functions.")
  }
  if (!is.null(reest_fun) && !is.function(reest_fun)) {
    stop("'reest_fun', if supplied, must be a function.")
  }
  if (!is.null(survivor_fun) && !is.function(survivor_fun)) {
    stop("'survivor_fun', if supplied, must be a function.")
  }
  
  if (exists(name, envir = .dwelldist_registry, inherits = FALSE)) {
    warning(sprintf("overwriting existing dwell distribution '%s'", name))
  }
  
  assign(name, list(params = params, dfun = dfun, rfun = rfun,
                    init_fun = init_fun, reest_fun = reest_fun,
                    survivor_fun = survivor_fun),
         envir = .dwelldist_registry)
  
  invisible(NULL)
}

get_dwelldist <- function(name) {
  if (!exists(name, envir = .dwelldist_registry, inherits = FALSE)) {
    stop(sprintf(
      "dwell distribution '%s' is not registered. ",
      name
    ), "Use register_dwelldist() to add it, or check for a typo in 'dwelldist'.")
  }
  get(name, envir = .dwelldist_registry, inherits = FALSE)
}

list_dwelldists <- function() {
  sort(ls(envir = .dwelldist_registry))
}