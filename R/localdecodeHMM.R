localdecodeHMM <- function(x, HMM, obsdist){
  entry <- get_obsdist(obsdist)
  
  # Check the model supplied is of HMM class
  check_HMM_object(HMM)
  check_data(x)
  
  # Extract model parameters
  J <- length(HMM$estimate$delta)
  Pi <- HMM$estimate$Pi
  obspar <- HMM$estimate[names(entry$params)]
  # Use stationary distribution if delta not available
  delta <- solve(t(diag(J)-Pi+1), rep(1, J))
  n <- length(x)
  fwd <- bwd <- matrix(0, J, n)
  obsprobs_mat <- obsprobs(x, J, obsdist, obspar)
  # Forward pass with log-sum-exp for numerical stability
  alpha <- delta * obsprobs_mat[1,]
  ll <- log(sum(alpha))  # Cumulative log-likelihood
  alpha <- alpha/sum(alpha)  # Normalize
  fwd[,1] <- log(alpha) + ll
  for(i in 2:n){
    alpha <- alpha %*% Pi * obsprobs_mat[i,]
    ll <- ll + log(sum(alpha))
    alpha <- alpha/sum(alpha)
    fwd[,i] <- log(alpha) + ll
  }
  # Backward pass
  bwd[,n] <- rep(0, J)  # Log(1) = 0 for final states
  alpha <- rep(1/J, J)
  ll <- log(J)
  for(i in (n-1):1){
    alpha <- Pi %*% (obsprobs_mat[i+1,] * alpha)
    bwd[,i] <- log(alpha) + ll
    sumalpha <- sum(alpha)
    alpha <- alpha / sumalpha  # Normalize
    ll <- ll + log(sumalpha)
  }
  # Compute total log-likelihood using log-sum-exp trick
  max_fwd <- max(fwd[,n])
  loglik <- max_fwd + log(sum(exp(fwd[,n]-max_fwd)))
  # Compute posterior state probabilities
  stateprobs <- matrix(0, J, n)
  for (i in 1:n){
    stateprobs[,i] <- exp(fwd[,i] + bwd[,i] - loglik)
  }
  # Local decoding: most likely state at each time point
  ld <- numeric(n)
  for(i in 1:n){
    ld[i] <- which.max(stateprobs[,i])
  }
  return(ld)
}