generate_linear_data <- function(n, p, beta, sigma, X) {
  X <- cbind(1, X)  # Add intercept term
  y <- X %*% beta + rnorm(n, mean = 0, sd = sigma)
  data <- data.frame(y = y, X = X[, -1])  # Exclude intercept from data frame
  colnames(data)[-1] <- paste0("X", 1:(p - 1))  # Rename X columns
  return(data)
}

generate_hist_curr_data <- function(n, n0, p, beta, beta0, sigma, sigma0) {
  K <- ncol(beta0)
  hist_list <- lapply(1:K, function(k) {
    X <- matrix(rnorm(n0[k] * (p - 1)), nrow = n0[k], ncol = p - 1)
    hist_data <- generate_linear_data(n0[k], p, matrix(beta0[,k], nrow = p), 
                                      sigma0[k], X)
    hist_data$data_id <- paste0("hist", k)
    return(hist_data)
  })
  X <- matrix(rnorm(n * (p - 1)), nrow = n, ncol = p - 1)
  current_data <- generate_linear_data(n, p, beta, sigma, X)
  current_data$data_id <- "current"
  combined_data <- rbind(current_data, do.call(rbind, hist_list))
  return(combined_data)
}

generate_rep_sce <- function(n, n0, p, beta, sigma, n_rep, delta, varying_beta = TRUE) {
  K <- length(n0)
  if (varying_beta) {
    beta0 <- matrix(rep(beta, K), nrow = p) %*% diag(delta)
    sigma0 <- rep(sigma, K)
  } else {
    beta0 <- matrix(rep(beta, K), nrow = p)
    sigma0 <- sigma * delta
  }
  data0 <- generate_hist_curr_data(n, n0, p, beta, beta0, sigma, sigma0)
  X <- as.matrix(data0[data0$data_id == "current",] %>% dplyr::select(starts_with("X")))
  data_list <- lapply(1:n_rep, function(i) {
    current_data <- generate_linear_data(n, p, beta, sigma, X)
    current_data$data_id <- "current"
    hist_data_list <- lapply(1:K, function(k) {
      X0k <- as.matrix(data0[data0$data_id == paste0("hist", k),] %>% dplyr::select(starts_with("X")))
      hist_data <- generate_linear_data(n0[k], p, matrix(beta0[,k], nrow = p), 
                                       sigma0[k], X0k)
      hist_data$data_id <- paste0("hist", k)
      return(hist_data)
    })
    hist_data <- do.call(rbind, hist_data_list)
    combined_data <- rbind(current_data, hist_data)
    combined_data$replicate <- i
    return(combined_data)
  })
  data <- do.call(rbind, data_list)
  return(data)
}
