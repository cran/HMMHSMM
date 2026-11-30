clusterHMM <- function(J, x, obsdist, seed=NULL){
  # set seed if provided for reproducibility
  if(!is.null(seed)){
    set.seed(seed)
  }
  
  # Input validation: ensure sufficient distinct data points for clustering
  if(length(unique(x)) < J){
    stop("Number of distinct data points must be greater than or equal to the number of clusters")
  }
  
  # Look up the registered distribution (dfun/rfun/init_fun/params)
  entry <- get_obsdist(obsdist)
  
  # Single k-means clustering pass, shared among distributions
  clustering <- kmeans(x, centers = J)
  
  # Get moment-based initial parameters for each cluster via the registry
  init_list <- lapply(seq_len(J), function(j) entry$init_fun(x[clustering$cluster == j]))
  
  # Order clusters for identifiability, using the first registered parameter as the sort key
  sort_param <- names(entry$params)[1]
  order_key <- vapply(init_list, function(p) p[[sort_param]], numeric(1))
  init_list <- init_list[order(order_key)]
  
  # Reshape from J per-cluster lists into one named vector per parameter
  par <- lapply(names(entry$params), function(pname){
    vapply(init_list, function(p) p[[pname]], numeric(1))
  })
  names(par) <- names(entry$params)
  
  # Initialise transition matrix with high persistence
  Pi <- matrix(0.1/(J - 1), nrow = J, ncol = J)
  diag(Pi) <- 0.9
  
  return(list(Pi = Pi, obspar = par))
}




