IC <- function(data, model, type, obsdist = NULL, dwelldist = NULL, shift = NULL){
  
  # Get sample size
  n <- length(data)
  # Determine model type and calculate parameters based on structure
  if(is.null(model$dwellparameters)){
    # Check the model supplied is of HMM class
    check_HMM_object(model)
    
    # Standard HMM model
    J <- length(model$estimate$delta)  # Number of states
    # Parameter count: transition probabilities + observation parameters
    if (!is.null(obsdist)) {
      n_obs_params <- length(get_obsdist(obsdist)$params)
    } else {
      n_obs_params <- length(model$estimate[1:(length(model$estimate) - 2)])
    }
    params <- (J * (J - 1)) + (J * n_obs_params)
    loglik <- model$loglik
  } else {
    # Check the model supplied is of HSMM class
    check_HSMM_object(model)
    # HSMM model with dwell time parameters
    J <- length(model$delta)  # Number of states
    # Calculate parameter count based on dwell parameter structure
    if (!is.null(dwelldist)) {
      n_dwell_params <- length(get_dwelldist(dwelldist)$params) + as.integer(isTRUE(shift))
      n_obs_params <- if (!is.null(obsdist)) length(get_obsdist(obsdist)$params) else length(model$observationparameters)
      params <- (J*(J-2)) + (n_dwell_params*J) + (n_obs_params*J)
    } else if(all(model$dwellparameters$shift==1)){
      # Reduced parameters when all shifts equal 1
      params <- (J*(J-2)) + ((length(model$dwellparameters) - 1)*J) + (length(model$observationparameters)*J)
    } else {
      # Full parameter count
      params <- (J*(J-2)) + (length(model$dwellparameters)*J) + (length(model$observationparameters)*J)
    }
    # Use final log-likelihood value
    loglik <- model$loglikelihoods[length(model$loglikelihoods)]
  }
  # Calculate specified information criterion
  if(type=="AIC3"){
    # Modified AIC with penalty factor of 3
    IC <- -2*loglik + 3*params
  } else if(type=="AICu"){
    # Unbiased AIC (AICu) - corrected AIC with additional finite sample adjustment
    AIC <- -2*loglik + 2*params
    AICc <- AIC + ((2*params^2 + 2*params)/(n - params - 1))  # Finite sample correction
    IC <- AICc + n*log(n/(n - params - 1))  # Additional unbiased correction
  } else if(type=="HQC"){
    # Hannan-Quinn Criterion
    IC <- -2*loglik + 2*params*log(log(n))
  } else if(type=="BICadj"){
    # Adjusted Bayesian Information Criterion
    IC <- -2*loglik + params*log(n) - params*log(2*pi)
  } else {
    # Error for unsupported criterion types
    stop("Information criterion currently supported is : AIC3, AICu, HQC and BICadj. Please find AIC and BIC provided in model output.")
  }
  return(IC)
}