.obsdist_registry <- new.env(parent = emptyenv())

register_obsdist <- function(name, params, dfun, rfun, init_fun, restart_sampler = NULL,
                             reest_fun = NULL, pfun = NULL) {
  
  if (!is.character(name) || length(name) != 1L || nchar(name) == 0) {
    stop("'name' must be a single non-empty character string.")
  }
  if (!is.list(params) || is.null(names(params)) || any(names(params) == "")) {
    stop("'params' must be a named list.")
  }
  if (!all(unlist(params) %in% c("identity", "log", "logit"))) {
    stop("each entry in 'params' must be one of 'identity', 'log', 'logit'.")
  }
  if (!is.function(dfun) || !is.function(rfun) || !is.function(init_fun)) {
    stop("'dfun', 'rfun', and 'init_fun' must all be functions.")
  }
  if (!is.null(restart_sampler) && !is.function(restart_sampler)) {
    stop("'restart_sampler', if supplied, must be a function.")
  }
  if (!is.null(reest_fun) && !is.function(reest_fun)) {
    stop("'reest_fun', if supplied, must be a function.")
  }
  if (!is.null(pfun) && !is.function(pfun)) {
    stop("'pfun', if supplied, must be a function.")
  }
  
  if (exists(name, envir = .obsdist_registry, inherits = FALSE)) {
    warning(sprintf("overwriting existing observation distribution '%s'", name))
  }
  
  assign(name, list(params = params, dfun = dfun, rfun = rfun, init_fun = init_fun,
                    restart_sampler = restart_sampler, reest_fun = reest_fun, pfun = pfun),
         envir = .obsdist_registry)
  
  invisible(NULL)
}

get_obsdist <- function(name) {
  if (!exists(name, envir = .obsdist_registry, inherits = FALSE)) {
    stop(sprintf(
      "observation distribution '%s' is not registered. ",
      name
    ), "Use register_obsdist() to add it, or check for a typo in 'obsdist'.")
  }
  get(name, envir = .obsdist_registry, inherits = FALSE)
}

list_obsdists <- function() {
  sort(ls(envir = .obsdist_registry))
}