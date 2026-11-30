negloglikHMM <- function(J, x, wparams, obsdist) {
  
  # Convert working parameters back to natural scale
  nparams <- params.w2n(J, wparams, obsdist)
  n <- length(x)
  
  # Calculate state-dependent observation probabilities
  stateprobs <- obsprobs(x, J, obsdist, nparams)
  
  # Forward algorithm implementation
  # Initialize forward probabilities at t=1
  alpha <- nparams$delta * stateprobs[1, ]
  sumalpha <- sum(alpha)
  loglik <- log(sumalpha)
  alpha <- alpha / sumalpha  # Scale to prevent numerical underflow
  
  # Forward recursion for t=2 to n
  for (i in 2:n) {
    # Forward step: alpha_t(j) = sum_i(alpha_{t-1}(i) * P_ij) * b_j(x_t)
    alpha <- alpha %*% nparams$Pi * stateprobs[i, ]
    sumalpha <- sum(alpha)
    loglik <- loglik + log(sumalpha)  # Accumulate log-likelihood
    alpha <- alpha / sumalpha  # Scale to prevent numerical underflow
  }
  
  # Return negative log-likelihood for minimization
  negloglik <- -loglik
  return(negloglik)
}