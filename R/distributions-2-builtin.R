.pois_reest <- function(x, wt, J) {
  lambda <- numeric(J)
  for (j in seq_len(J)) {
    valid <- !is.na(x) & !is.na(wt[, j])
    lambda[j] <- sum(x[valid] * wt[valid, j]) / sum(wt[valid, j])
  }
  list(lambda = lambda)
}
# Weighted ZIP maximum likelihood by an inner EM: a zero can come from the
# structural component or from the Poisson, so it is only partly structural
.zip_reest <- function(x, wt, J) {
  lambda <- pi_ <- numeric(J)
  for (j in seq_len(J)) {
    valid <- !is.na(x) & !is.na(wt[, j]) & wt[, j] > 0
    xv <- x[valid]
    w <- wt[valid, j]
    is_zero <- xv == 0
    lam <- max(sum(w * xv) / sum(w), 1e-3)
    p <- 0.2
    for (it in seq_len(500)) {
      z <- ifelse(is_zero, p / (p + (1 - p) * exp(-lam)), 0)
      p_new <- sum(w * z) / sum(w)
      lam_new <- sum(w * (1 - z) * xv) / max(sum(w * (1 - z)), 1e-12)
      done <- abs(p_new - p) < 1e-10 && abs(lam_new - lam) < 1e-10
      p <- p_new
      lam <- lam_new
      if (done) break
    }
    pi_[j] <- min(max(p, 1e-6), 1 - 1e-6)
    lambda[j] <- max(lam, 1e-6)
  }
  list(lambda = lambda, pi = pi_)
}

.norm_reest <- function(x, wt, J) {
  mean_ <- sd_ <- numeric(J)
  for (j in seq_len(J)) {
    valid <- !is.na(x) & wt[, j] > 0
    stats <- cov.wt(data.frame(x[valid]), wt[valid, j])
    mean_[j] <- stats$center
    sd_[j] <- sqrt(stats$cov)
  }
  list(mean = mean_, sd = sd_)
}
.exp_reest <- function(x, wt, J) {
  rate <- numeric(J)
  for (j in seq_len(J)) {
    valid <- !is.na(x) & !is.na(wt[, j])
    rate[j] <- sum(wt[valid, j]) / sum(x[valid] * wt[valid, j])
  }
  list(rate = rate)
}
.lnorm_reest <- function(x, wt, J) {
  meanlog <- sdlog <- numeric(J)
  for (j in seq_len(J)) {
    valid <- !is.na(x) & x > 0 & wt[, j] > 0
    stats <- cov.wt(data.frame(log(x[valid])), wt[valid, j])
    meanlog[j] <- stats$center
    sdlog[j] <- sqrt(stats$cov)
  }
  list(meanlog = meanlog, sdlog = sdlog)
}

# GEV M-step: ported directly from the original bespoke multi-start
# optimisation (evd::fgev first, custom log-likelihood + multi-start
# fallback). GEV's likelihood surface is difficult enough that this
# deserves its own routine rather than the generic fallback.
.gev_reest <- function(x, wt, J) {
  loc <- scale <- shape <- numeric(J)
  
  for (i in seq_len(J)) {
    valid_idx <- !is.na(x)
    data_subset <- x[valid_idx]
    weights_subset <- wt[valid_idx, i]
    
    if (length(data_subset) == 0 || sum(weights_subset) < 1e-10) {
      loc[i] <- mean(x, na.rm = TRUE)
      scale[i] <- sd(x, na.rm = TRUE)
      shape[i] <- 0
      next
    }
    
    fit_ok <- FALSE
    if (requireNamespace("evd", quietly = TRUE)) {
      tryCatch({
        fit <- evd::fgev(data_subset, weights = weights_subset)
        loc[i] <- fit$estimate[1]
        scale[i] <- fit$estimate[2]
        shape[i] <- fit$estimate[3]
        fit_ok <- TRUE
      }, error = function(e) {})
    }
    if (fit_ok) next
    
    log_likelihood <- function(params) {
      mu <- params[1]
      sigma <- exp(params[2])
      xi <- params[3]
      z <- (data_subset - mu) / sigma
      
      if (abs(xi) < 1e-6) {
        z_safe <- pmin(pmax(z, -50), 50)
        ll_values <- -log(sigma) - z_safe - exp(-z_safe)
      } else {
        term <- 1 + xi * z
        ll_values <- rep(-1e10, length(z))
        valid_idx2 <- term > 0
        if (sum(valid_idx2) < length(z) * 0.1) return(1e10)
        ll_values[valid_idx2] <- -log(sigma) -
          (1 + 1 / xi) * log(term[valid_idx2]) - term[valid_idx2]^(-1 / xi)
      }
      ll_values[is.nan(ll_values) | is.infinite(ll_values)] <- -1e10
      ll <- sum(weights_subset * ll_values, na.rm = TRUE)
      if (is.nan(ll) || is.infinite(ll)) return(1e10)
      -ll
    }
    
    init_mu <- weighted.mean(data_subset, weights_subset)
    init_sigma <- mad(data_subset, center = init_mu)
    if (is.na(init_sigma) || init_sigma < 1e-3) {
      init_sigma <- sqrt(weighted.mean((data_subset - init_mu)^2, weights_subset))
    }
    init_sigma <- max(init_sigma, 1e-3)
    
    best_result <- NULL
    best_value <- Inf
    
    for (xi_start in c(0, -0.1, 0.1, -0.2, 0.2, -0.3, 0.3)) {
      for (method in c("BFGS", "Nelder-Mead")) {
        tryCatch({
          control_params <- if (method == "BFGS") {
            list(maxit = 300, reltol = 1e-6)
          } else {
            list(maxit = 500, reltol = 1e-6)
          }
          result <- optim(par = c(init_mu, log(init_sigma), xi_start),
                          fn = log_likelihood, method = method, control = control_params)
          if (!is.na(result$value) && result$value < best_value) {
            best_result <- result
            best_value <- result$value
          }
        }, error = function(e) {})
      }
      if (!is.null(best_result) && best_value < 1e5) break
    }
    
    if (is.null(best_result) || best_value > 1e5) {
      tryCatch({
        result <- optim(par = c(init_mu, log(init_sigma), 0), fn = log_likelihood,
                        method = "L-BFGS-B", lower = c(-Inf, log(1e-5), -Inf),
                        upper = c(Inf, Inf, Inf), control = list(maxit = 300, factr = 1e7))
        if (!is.na(result$value) && (is.null(best_result) || result$value < best_value)) {
          best_result <- result
          best_value <- result$value
        }
      }, error = function(e) {})
    }
    
    if (is.null(best_result)) {
      loc[i] <- init_mu
      scale[i] <- init_sigma
      shape[i] <- 0
    } else {
      loc[i] <- best_result$par[1]
      scale[i] <- exp(best_result$par[2])
      shape[i] <- best_result$par[3]
    }
  }
  
  list(loc = loc, scale = scale, shape = shape)
}

register_obsdist(
  "norm",
  params   = list(mean = "identity", sd = "log"),
  dfun     = function(x, par, log = TRUE) dnorm(x, par$mean, par$sd, log = log),
  rfun     = function(n, par) rnorm(n, par$mean, par$sd),
  init_fun = function(cluster_x) list(mean = mean(cluster_x), sd = sd(cluster_x)),
  reest_fun = .norm_reest,
  pfun = function(x, par) pnorm(x, par$mean, par$sd)
)

register_obsdist(
  "pois",
  params   = list(lambda = "log"),
  dfun     = function(x, par, log = TRUE) dpois(x, par$lambda, log = log),
  rfun     = function(n, par) rpois(n, par$lambda),
  init_fun = function(cluster_x) list(lambda = mean(cluster_x)),
  reest_fun = .pois_reest,
  pfun = function(x, par) ppois(x, par$lambda)
)

register_obsdist(
  "weibull",
  params   = list(scale = "log", shape = "log"),
  dfun     = function(x, par, log = TRUE) dweibull(x, par$shape, par$scale, log = log),
  rfun     = function(n, par) rweibull(n, par$shape, par$scale),
  init_fun = function(cluster_x) {
    m <- mean(cluster_x); v <- var(cluster_x)
    cv <- sqrt(v) / m
    shape <- (0.9874 / cv)^1.0362
    scale <- m / gamma(1 + 1 / shape)
    list(shape = shape, scale = scale)
  },
  pfun = function(x, par) pweibull(x, par$shape, par$scale)
  # no reest_fun: falls back to generic_weighted_mle(), verified to match
  # the original hand-written optim() block to 6 significant figures
)

register_obsdist(
  "zip",
  params   = list(lambda = "log", pi = "logit"),
  dfun     = function(x, par, log = TRUE) {
    p <- ifelse(x == 0,
                par$pi + (1 - par$pi) * dpois(0, par$lambda),
                (1 - par$pi) * dpois(x, par$lambda))
    if (log) log(p) else p
  },
  rfun     = function(n, par) ifelse(runif(n) < par$pi, 0, rpois(n, par$lambda)),
  init_fun = function(cluster_x) {
    nz <- cluster_x[cluster_x != 0]
    list(pi = 0.5, lambda = if (length(nz)) mean(nz) else mean(cluster_x) + 1e-3)
  },
  reest_fun = .zip_reest,
  # CDF must accumulate the point mass at 0 for every x >= 0, not just
  # switch it in at x == 0 the way the density does
  pfun = function(x, par) par$pi * (x >= 0) + (1 - par$pi) * ppois(x, par$lambda)
)

register_obsdist(
  "nbinom",
  params   = list(size = "log", mu = "log"),
  dfun     = function(x, par, log = TRUE) dnbinom(x, size = par$size, mu = par$mu, log = log),
  rfun     = function(n, par) rnbinom(n, size = par$size, mu = par$mu),
  init_fun = function(cluster_x) {
    m <- mean(cluster_x); v <- var(cluster_x)
    size <- if (v > m) m^2 / (v - m) else m^2 / (m * 0.1)  # guard against v <= m
    list(size = max(size, 0.1), mu = m)
  },
  pfun = function(x, par) pnbinom(x, size = par$size, mu = par$mu)
  # no reest_fun: falls back to generic_weighted_mle()
)

register_obsdist(
  "zinb",
  params   = list(size = "log", pi = "logit", mu = "log"),
  dfun     = function(x, par, log = TRUE) {
    p <- ifelse(x == 0,
                par$pi + (1 - par$pi) * dnbinom(0, size = par$size, mu = par$mu),
                (1 - par$pi) * dnbinom(x, size = par$size, mu = par$mu))
    if (log) log(p) else p
  },
  rfun     = function(n, par) ifelse(runif(n) < par$pi, 0, rnbinom(n, size = par$size, mu = par$mu)),
  init_fun = function(cluster_x) {
    nz <- cluster_x[cluster_x != 0]
    m <- if (length(nz)) mean(nz) else mean(cluster_x) + 1e-3
    v <- if (length(nz) > 1) var(nz) else m * 2
    size <- if (v > m) m^2 / (v - m) else m^2 / (m * 0.1)
    list(pi = 0.5, size = max(size, 0.1), mu = m)
  },
  pfun = function(x, par) par$pi * (x >= 0) + (1 - par$pi) * pnbinom(x, size = par$size, mu = par$mu)
)

register_obsdist(
  "exp",
  params   = list(rate = "log"),
  dfun     = function(x, par, log = TRUE) dexp(x, par$rate, log = log),
  rfun     = function(n, par) rexp(n, par$rate),
  init_fun = function(cluster_x) list(rate = 1 / mean(cluster_x)),
  reest_fun = .exp_reest,
  pfun = function(x, par) pexp(x, par$rate)
)

register_obsdist(
  "gamma",
  params   = list(shape = "log", rate = "log"),
  dfun     = function(x, par, log = TRUE) dgamma(x, shape = par$shape, rate = par$rate, log = log),
  rfun     = function(n, par) rgamma(n, shape = par$shape, rate = par$rate),
  init_fun = function(cluster_x) {
    m <- mean(cluster_x); v <- var(cluster_x)
    list(shape = m^2 / v, rate = m / v)
  },
  pfun = function(x, par) pgamma(x, shape = par$shape, rate = par$rate)
  # no reest_fun: falls back to generic_weighted_mle(), verified to match
  # the original hand-written optim() block to 6 significant figures
)

register_obsdist(
  "lnorm",
  params   = list(meanlog = "identity", sdlog = "log"),
  dfun     = function(x, par, log = TRUE) dlnorm(x, par$meanlog, par$sdlog, log = log),
  rfun     = function(n, par) rlnorm(n, par$meanlog, par$sdlog),
  init_fun = function(cluster_x) {
    lx <- log(cluster_x)
    list(meanlog = mean(lx), sdlog = sd(lx))
  },
  reest_fun = .lnorm_reest,
  pfun = function(x, par) plnorm(x, par$meanlog, par$sdlog)
)

register_obsdist(
  "gev",
  params   = list(loc = "identity", scale = "log", shape = "identity"),
  dfun     = function(x, par, log = TRUE) devd(x, loc = par$loc, scale = par$scale,
                                               shape = par$shape, log = log, type = "GEV"),
  rfun     = function(n, par) revd(n, loc = par$loc, scale = par$scale,
                                   shape = par$shape, type = "GEV"),
  
  # used by clusterHMM() for the ordinary (non-nostarting) findmleHMM() path
  init_fun = function(cluster_x) list(loc = mean(cluster_x), scale = sd(cluster_x), shape = 0),
  
  # used by findmleHMMnostarting()/findmleHSMMnostarting() instead of
  # clustering + jitter: builds a pool of GEV fits from random subsequences
  # of the whole series, then returns a closure for cheap repeated resampling
  restart_sampler = function(x, J, n_pool = 1000, max_attempts = 20000) {
    n <- length(x)
    locls <- scalels <- shapels <- numeric(0)
    attempts <- 0
    
    while (length(locls) < n_pool && attempts < max_attempts) {
      attempts <- attempts + 1
      tryCatch({
        startpoint <- runif(1, 1, n)
        len <- runif(1, 10, 100)
        idx <- if (startpoint + len > n) startpoint:n else startpoint:(startpoint + len)
        est <- evd::fgev(x[idx])$estimate
        if (!any(is.na(est)) && !any(is.infinite(est))) {
          locls   <- c(locls, est[1])
          scalels <- c(scalels, est[2])
          shapels <- c(shapels, est[3])
        }
      }, error = function(e) {}, warning = function(w) {})
    }
    
    if (length(locls) < n_pool) {
      warning(sprintf("Could only obtain %d valid GEV estimates out of %d attempts",
                      length(locls), attempts))
    }
    
    function(J) {
      list(loc   = sample(locls, J, replace = TRUE),
           scale = sample(scalels, J, replace = TRUE),
           shape = sample(shapels, J, replace = TRUE))
    }
  },
  reest_fun = .gev_reest,
  pfun = function(x, par) pevd(x, loc = par$loc, scale = par$scale, shape = par$shape, type = "GEV")
)

register_obsdist(
  "ZInormal",
  params   = list(mean = "identity", pi = "logit", sd = "log"),
  dfun     = function(x, par, log = TRUE) {
    # exact zeros carry probability mass pi; the continuous part has none there
    p <- ifelse(x == 0, par$pi, (1 - par$pi) * dnorm(x, par$mean, par$sd))
    if (log) log(p) else p
  },
  rfun     = function(n, par) ifelse(runif(n) < par$pi, 0, rnorm(n, par$mean, par$sd)),
  init_fun = function(cluster_x) {
    nz <- cluster_x[cluster_x != 0]
    if (!length(nz)) nz <- cluster_x
    list(pi = 0.5, mean = mean(nz), sd = sqrt(pmax(var(nz), 0.01)))
  },
  reest_fun = function(x, wt, J) zero_inflated_reest(x, wt, J, .norm_reest),
  pfun = function(x, par) par$pi * (x >= 0) + (1 - par$pi) * pnorm(x, par$mean, par$sd)
)

register_obsdist(
  "ZIgamma",
  params   = list(shape = "log", pi = "logit", rate = "log"),
  dfun     = function(x, par, log = TRUE) {
    p <- ifelse(x == 0, par$pi, (1 - par$pi) * dgamma(x, shape = par$shape, rate = par$rate))
    if (log) log(p) else p
  },
  rfun     = function(n, par) ifelse(runif(n) < par$pi, 0, rgamma(n, shape = par$shape, rate = par$rate)),
  init_fun = function(cluster_x) {
    nz <- cluster_x[cluster_x != 0]
    if (!length(nz)) nz <- cluster_x
    m <- mean(nz); v <- pmax(var(nz), m * 0.1)
    list(pi = 0.5, shape = pmax(m^2 / v, 0.1), rate = pmax(m / v, 0.1))
  },
  reest_fun = function(x, wt, J) {
    zero_inflated_reest(x, wt, J, function(xx, ww, JJ) generic_weighted_mle(get_obsdist("gamma"), xx, ww, JJ))
  },
  pfun = function(x, par) par$pi * (x >= 0) + (1 - par$pi) * pgamma(x, shape = par$shape, rate = par$rate)
)


# Student-t with location, scale and degrees of freedom
register_obsdist(
  "t",
  params   = list(mu = "identity", sigma = "log", df = "log"),
  dfun     = function(x, par, log = TRUE) {
    out <- dt((x - par$mu) / par$sigma, par$df, log = TRUE) - log(par$sigma)
    if (log) out else exp(out)
  },
  rfun     = function(n, par) par$mu + par$sigma * rt(n, par$df),
  init_fun = function(cluster_x) {
    s <- sd(cluster_x)
    if (!is.finite(s) || s <= 0) s <- 1
    list(mu = mean(cluster_x), sigma = 0.8 * s, df = 5)
  },
  pfun     = function(x, par) pt((x - par$mu) / par$sigma, par$df)
)

# Logistic with location and scale
register_obsdist(
  "logis",
  params   = list(location = "identity", scale = "log"),
  dfun     = function(x, par, log = TRUE) dlogis(x, par$location, par$scale, log = log),
  rfun     = function(n, par) rlogis(n, par$location, par$scale),
  init_fun = function(cluster_x) {
    s <- sd(cluster_x)
    if (!is.finite(s) || s <= 0) s <- 1
    list(location = mean(cluster_x), scale = s * sqrt(3) / pi)
  },
  pfun     = function(x, par) plogis(x, par$location, par$scale)
)

# Closed-form weighted M-step for the Bernoulli probability
.bern_reest <- function(x, wt, J) {
  prob <- numeric(J)
  for (j in seq_len(J)) {
    valid <- !is.na(x) & !is.na(wt[, j])
    prob[j] <- sum(x[valid] * wt[valid, j]) / sum(wt[valid, j])
  }
  # keep the probability away from 0 and 1 so the logit transform stays finite
  list(prob = pmin(pmax(prob, 1e-6), 1 - 1e-6))
}

# Bernoulli, for binary observations
register_obsdist(
  "bern",
  params   = list(prob = "logit"),
  dfun     = function(x, par, log = TRUE) dbinom(x, 1, par$prob, log = log),
  rfun     = function(n, par) rbinom(n, 1, par$prob),
  init_fun = function(cluster_x) list(prob = min(max(mean(cluster_x), 0.01), 0.99)),
  reest_fun = .bern_reest,
  pfun     = function(x, par) pbinom(x, 1, par$prob)
)