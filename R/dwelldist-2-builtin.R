# dwelldist-2-builtin.R
#
# Registers the dwell-time distributions: pois, nbinom, geom.
# reest_fun implements the EM M-step (including the discrete shift-search
# from the original reestimate.R), ported directly rather than rewritten.
# Contract: reest_fun(eta_matrix, J, shift) -> dwellpar list (params + shift).
# reestimate() computes dwellprobs/surv afterward via dwellprobs().

register_dwelldist(
  "pois",
  params   = list(lambda = "log"),
  dfun     = function(u, par, log = TRUE) dpois(u - par$shift, par$lambda, log = log),
  rfun     = function(n, par) rpois(n, par$lambda) + par$shift,
  init_fun = function(durations, shift) {
    clean <- remove_outliers(durations)
    if (!shift) {
      s <- 1
      lambda <- mean(clean - s)
    } else {
      init_lam <- mean(clean)
      min_quantile <- qpois(1e-08, init_lam)
      s <- max(1, abs(min(clean) - min_quantile))
      lambda <- mean(clean - s)
    }
    list(lambda = max(lambda, 1e-6), shift = s)
  },
  reest_fun = function(eta_matrix, J, shift) {
    dwellprobs <- apply(eta_matrix, 2, normalize_probs)
    lambda <- numeric(J)
    
    if (!isTRUE(shift)) {
      shift_vec <- rep(1, J)
    } else {
      shift_vec <- numeric(J)
      for (i in seq_len(J)) {
        probs <- dwellprobs[, i]
        counts <- eta_matrix[, i]
        # ignore small counts at short durations from censored first/last dwells
        start_idx <- if (any(counts > 1)) which.max(counts > 1) else which.max(probs > 1e-20)
        end_idx <- max(which(probs > 1e-20))
        shift_calc <- function(s) {
          idx_range <- start_idx:end_idx
          shifted_vals <- idx_range - s
          lambda_temp <- sum(shifted_vals * probs[idx_range])
          sum(log(dpois(idx_range - s, lambda_temp)) * probs[idx_range])
        }
        shift_vec[i] <- which.max(sapply(seq_len(start_idx), shift_calc))
      }
    }
    
    for (i in seq_len(J)) {
      probs <- dwellprobs[, i]
      end_idx <- max(which(probs > 1e-20))
      range_vals <- shift_vec[i]:end_idx
      lambda[i] <- sum((range_vals - shift_vec[i]) * probs[range_vals])
    }
    
    list(lambda = lambda, shift = shift_vec)
  }
)

register_dwelldist(
  "nbinom",
  params   = list(size = "log", mu = "log"),
  dfun     = function(u, par, log = TRUE) dnbinom(u - par$shift, size = par$size, mu = par$mu, log = log),
  rfun     = function(n, par) rnbinom(n, size = par$size, mu = par$mu) + par$shift,
  init_fun = function(durations, shift) {
    clean <- remove_outliers(durations)
    s <- if (!shift) 1 else max(1, min(clean) - 1)
    adj <- clean - s
    mu <- mean(adj)
    v  <- var(adj)
    size <- if (v > mu) mu^2 / (v - mu) else mu^2 / (mu * 0.1)
    list(size = max(size, 0.1), mu = max(mu, 1e-6), shift = s)
  },
  reest_fun = function(eta_matrix, J, shift) {
    dwellprobs <- apply(eta_matrix, 2, normalize_probs)
    size <- mu <- numeric(J)
    
    if (!isTRUE(shift)) {
      shift_vec <- rep(1, J)
    } else {
      shift_vec <- numeric(J)
      for (i in seq_len(J)) {
        probs <- dwellprobs[, i]
        counts <- eta_matrix[, i]
        # ignore small counts at short durations from censored first/last dwells
        start_idx <- if (any(counts > 1)) which.max(counts > 1) else which.max(probs > 1e-20)
        end_idx <- max(which(probs > 1e-20))
        shift_calc <- function(s) {
          idx_range <- start_idx:end_idx
          shifted_vals <- idx_range - s
          mean_val <- sum(shifted_vals * probs[idx_range])
          var_val <- sum((shifted_vals - mean_val)^2 * probs[idx_range])
          size_temp <- max(0.1, mean_val^2 / (var_val - mean_val))
          sum(log(dnbinom(idx_range - s, size = size_temp, mu = mean_val)) * probs[idx_range])
        }
        shift_vec[i] <- which.max(sapply(seq_len(start_idx), shift_calc))
      }
    }
    
    for (i in seq_len(J)) {
      probs <- dwellprobs[, i]
      end_idx <- max(which(probs > 1e-20))
      range_vals <- shift_vec[i]:end_idx
      shifted_vals <- range_vals - shift_vec[i]
      
      nll <- function(params) {
        size_temp <- exp(params[1]); mu_temp <- exp(params[2])
        -sum(probs[range_vals] * dnbinom(shifted_vals, size = size_temp, mu = mu_temp, log = TRUE))
      }
      mean_val <- sum(shifted_vals * probs[range_vals])
      var_val <- sum((shifted_vals - mean_val)^2 * probs[range_vals])
      init_size <- mean_val^2 / (var_val - mean_val)
      result <- optim(par = c(log(max(0.1, init_size)), log(mean_val)), fn = nll,
                      method = "BFGS", control = list(maxit = 1000))
      size[i] <- exp(result$par[1])
      mu[i] <- exp(result$par[2])
    }
    
    list(size = size, mu = mu, shift = shift_vec)
  }
)

register_dwelldist(
  "geom",
  params   = list(prob = "logit"),
  dfun     = function(u, par, log = TRUE) dgeom(u - par$shift, par$prob, log = log),
  rfun     = function(n, par) rgeom(n, par$prob) + par$shift,
  init_fun = function(durations, shift) {
    clean <- remove_outliers(durations)
    s <- if (!shift) 1 else max(1, min(clean) - 1)
    list(prob = 1 / mean(clean - s + 1), shift = s)
  },
  reest_fun = function(eta_matrix, J, shift) {
    dwellprobs <- apply(eta_matrix, 2, normalize_probs)
    prob <- numeric(J)
    M <- nrow(eta_matrix)
    for (i in seq_len(J)) {
      probs <- dwellprobs[, i]
      mean_val <- sum(seq_len(M) * probs)
      prob[i] <- 1 / mean_val
    }
    list(prob = prob, shift = rep(1, J))
  }
)


# Logarithmic series density on v = 1, 2, ...
.dlogser <- function(v, p, log = FALSE) {
  p <- rep_len(p, length(v))
  out <- rep(-Inf, length(v))
  ok <- v >= 1 & v == floor(v)
  out[ok] <- v[ok] * base::log(p[ok]) - base::log(v[ok]) - base::log(-base::log(1 - p[ok]))
  if (log) out else exp(out)
}

# Mean of the logarithmic series distribution
.meanlogser <- function(p) -p / ((1 - p) * base::log(1 - p))

# Discrete gamma: gamma mass assigned to each integer interval (v - 1, v]
.ddgamma <- function(v, shape, rate, log = FALSE) {
  out <- pgamma(v, shape, rate) - pgamma(v - 1, shape, rate)
  out[v < 1 | v != floor(v)] <- 0
  out <- pmax(out, 1e-300)
  if (log) base::log(out) else out
}

# Discrete gamma dwell-time distribution
register_dwelldist(
  "gamma",
  params   = list(shape = "log", rate = "log"),
  dfun     = function(u, par, log = TRUE) .ddgamma(u - par$shift + 1, par$shape, par$rate, log = log),
  rfun     = function(n, par) pmax(1, ceiling(rgamma(n, shape = par$shape, rate = par$rate))) + par$shift - 1,
  init_fun = function(durations, shift) {
    clean <- remove_outliers(durations)
    s <- if (!shift) 1 else max(1, min(clean))
    v <- clean - s + 1
    m <- max(mean(v) - 0.5, 0.1)
    vr <- max(var(v), 0.1) + 1 / 12
    list(shape = max(m^2 / vr, 0.1), rate = max(m / vr, 1e-3), shift = s)
  },
  reest_fun = function(eta_matrix, J, shift) {
    dwellprobs <- apply(eta_matrix, 2, normalize_probs)
    shape <- rate <- shift_vec <- numeric(J)
    # weighted ML fit of shape and rate for a given shift
    fit_gamma <- function(w, v) {
      m <- max(sum(w * v) - 0.5, 0.1)
      vr <- max(sum(w * (v - sum(w * v))^2), 0.1) + 1 / 12
      start <- c(log(max(m^2 / vr, 0.1)), log(max(m / vr, 1e-3)))
      nll <- function(par) -sum(w * .ddgamma(v, exp(par[1]), exp(par[2]), log = TRUE))
      res <- optim(start, nll, method = "BFGS", control = list(maxit = 500))
      list(shape = exp(res$par[1]), rate = exp(res$par[2]), ll = -res$value)
    }
    for (i in seq_len(J)) {
      probs <- dwellprobs[, i]
      counts <- eta_matrix[, i]
      end_idx <- max(which(probs > 1e-20))
      # ignore small counts at short durations from censored first/last dwells
      start_idx <- if (any(counts > 1)) which.max(counts > 1) else which.max(probs > 1e-20)
      # when shift is estimated, refit at each candidate and keep the best
      candidates <- if (isTRUE(shift)) seq_len(start_idx) else 1
      fits <- lapply(candidates, function(s) {
        idx <- s:end_idx
        f <- fit_gamma(probs[idx], idx - s + 1)
        f$shift <- s
        f
      })
      best <- fits[[which.max(vapply(fits, function(f) f$ll, numeric(1)))]]
      shape[i] <- best$shape
      rate[i] <- best$rate
      shift_vec[i] <- best$shift
    }
    list(shape = shape, rate = rate, shift = shift_vec)
  }
)

# Logarithmic dwell-time distribution
register_dwelldist(
  "logarithmic",
  params   = list(prob = "logit"),
  dfun     = function(u, par, log = TRUE) .dlogser(u - par$shift + 1, par$prob, log = log),
  rfun     = function(n, par) {
    p <- rep_len(par$prob, n)
    out <- numeric(n)
    for (pj in unique(p)) {
      idx <- which(p == pj)
      cdf <- cumsum(.dlogser(1:5000, pj))
      out[idx] <- pmin(findInterval(runif(length(idx)), cdf) + 1, 5000)
    }
    out + par$shift - 1
  },
  init_fun = function(durations, shift) {
    clean <- remove_outliers(durations)
    s <- if (!shift) 1 else max(1, min(clean))
    m <- mean(clean - s + 1)
    p <- if (m <= 1.001) 0.01 else uniroot(function(p) .meanlogser(p) - m, c(1e-6, 1 - 1e-6))$root
    list(prob = p, shift = s)
  },
  reest_fun = function(eta_matrix, J, shift) {
    dwellprobs <- apply(eta_matrix, 2, normalize_probs)
    prob <- shift_vec <- numeric(J)
    # weighted ML fit: match the mean of the logarithmic distribution
    fit_prob <- function(w, v) {
      m <- sum(w * v) / sum(w)
      p <- if (m <= 1.0001) 1e-4 else uniroot(function(p) .meanlogser(p) - m, c(1e-8, 1 - 1e-8))$root
      list(prob = p, ll = sum(w * .dlogser(v, p, log = TRUE)))
    }
    for (i in seq_len(J)) {
      probs <- dwellprobs[, i]
      counts <- eta_matrix[, i]
      end_idx <- max(which(probs > 1e-20))
      # ignore small counts at short durations from censored first/last dwells
      start_idx <- if (any(counts > 1)) which.max(counts > 1) else which.max(probs > 1e-20)
      candidates <- if (isTRUE(shift)) seq_len(start_idx) else 1
      fits <- lapply(candidates, function(s) {
        idx <- s:end_idx
        f <- fit_prob(probs[idx], idx - s + 1)
        f$shift <- s
        f
      })
      best <- fits[[which.max(vapply(fits, function(f) f$ll, numeric(1)))]]
      prob[i] <- best$prob
      shift_vec[i] <- best$shift
    }
    list(prob = prob, shift = shift_vec)
  }
)