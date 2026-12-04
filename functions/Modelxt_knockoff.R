# Shared functions for the simulation tables and empirical analysis.
library(MASS)
library(glmnet)
library(Rcpp)
library(Matrix)


data_generate_arx <- function(n, p, beta, sigma, A) {
  burn_in = 50
  total_n = burn_in + n
  X <- matrix(0, nrow = total_n, ncol = p)
  y <- matrix(0, nrow = total_n, ncol = 1)
  mu <- rep(0, p)
  
  alpha <- 0.3
  
  X[1, ] <- mvrnorm(1, mu, sigma)
  y[1, ] <- X[1, ] %*% beta + rnorm(1, 0, 1)
  sigma_t <- sigma - A %*% sigma %*% t(A)
  ex <- mvrnorm(total_n, mu, sigma_t)
  ey <- rnorm(total_n, 0, 1)
  for (i in 1:(total_n-1)) {
    mu_t <- A %*% X[i, ]
    X[i+1, ] <- mu_t + ex[i, ]
    y[i+1, ] <- alpha * y[i, ] + X[i+1, ] %*% beta + ey[i]
  }
  design <- c()
  design <- cbind(design, X[(burn_in+1):total_n,])
  design <- cbind(design, y[burn_in:(total_n-1)])
  return(list(X = design, y = y[(burn_in+1):total_n]))
}

data_generate_setarx <- function(n, p, beta, sigma, A){
  burn_in <- 50
  total_n = burn_in + n
  r <- 0.7
  
  X <- matrix(0, nrow = total_n, ncol = p)
  y <- matrix(0, nrow = total_n, ncol = 1)
  
  mu <- rep(0, p)
  
  total_n <- burn_in + n
  
  X[1, ] <- mvrnorm(1, mu, sigma)
  y[1] <- 0
  y[2] <- 0
  
  sigma_t <- sigma - A %*% sigma %*% t(A)
  ex <- mvrnorm(total_n, mu, sigma_t)
  
  for (i in 1:(total_n-1)){
    mu_t <- A %*% X[i, ]
    X[i+1, ] <- mu_t + ex[i, ]
  }
  
  
  ey <- rnorm(total_n, 0, 1)
  for (i in 2:(total_n-1)) {
    if (y[i] > r){
      y[i+1] <- 0.3 * y[i] + X[i+1, ] %*% beta  + ey[i]
    }else{
      y[i+1] <- -0.3 * y[i] + X[i+1, ] %*% beta  + ey[i]
    }
  }
  
  response <- y[(burn_in+1):total_n]
  design <- c()
  design <- cbind(design, X[(burn_in+1):(total_n), ])
  design <- cbind(design, y[burn_in:(total_n-1)])

  return(list(X=design, y=response))
}


ensure_positive_definite <- function(matrix, min_eig = 1e-6) {
  eig_result <- eigen(matrix, symmetric = TRUE)
  eigvals <- eig_result$values
  eigvecs <- eig_result$vectors
  
  adjusted_eigvals <- pmax(eigvals, min_eig)
  
  return(eigvecs %*% diag(adjusted_eigvals) %*% t(eigvecs))
}

cov_to_corr <- function(Sigma) {
  std_dev <- sqrt(diag(Sigma))
  std_dev[std_dev == 0] <- 1.0
  G <- Sigma / tcrossprod(std_dev)
  return(G)
}

is_posdef <- function(x) {
  return(all(eigen(x, symmetric = TRUE, only.values = TRUE)$values > 0))
}

positive_definite <- function(sigma) {
  G <- cov_to_corr(sigma)
  lambda_min <- min(eigen(G, symmetric = TRUE, only.values = TRUE)$values)
  return(ifelse(lambda_min < 0, 1, 0))
}

solve_equi <- function(Sigma) {
  # Check that covariance matrix is symmetric
  stopifnot(isSymmetric(Sigma))
  p = nrow(Sigma)
  tol = 1e-10
  # Convert the covariance matrix to a correlation matrix
  G = cov2cor(Sigma)
  
  # Check that the input matrix is positive-definite
  if (!is_posdef(G)) {
    stop('The covariance matrix is not positive-definite: cannot solve SDP',immediate.=T)
  }
  
  if (p>2) {
    converged=FALSE
    maxitr=10000
    while (!converged) {
      lambda_min = RSpectra::eigs(G, 1, which="SR", opts=list(retvec = FALSE, maxitr=100000, tol=1e-8))$values
      if (length(lambda_min)==1) {
        converged = TRUE
      } else {
        if (maxitr>1e8) {
          warning('In creation of equi-correlated knockoffs, while computing the smallest eigenvalue of the 
                covariance matrix. RSpectra::eigs did not converge. Giving up and computing full SVD with built-in R function.',immediate.=T)
          lambda_min = eigen(G, symmetric=T, only.values = T)$values[p]
          converged=TRUE
        } else {
          warning('In creation of equi-correlated knockoffs, while computing the smallest eigenvalue of the 
                covariance matrix. RSpectra::eigs did not converge. Trying again with increased number of iterations.',immediate.=T)
          maxitr = maxitr*10
        }
      }
    }
  } else {
    lambda_min = eigen(G, symmetric=T, only.values = T)$values[p]
  }
  
  if (lambda_min<0) {
    stop('In creation of equi-correlated knockoffs, while computing the smallest eigenvalue of the 
                covariance matrix. The covariance matrix is not positive-definite.')
  }
  
  s = rep(1, nrow(Sigma)) * min(2*lambda_min, 1)
  
  # Compensate for numerical errors (feasibility)
  psd = 0;
  s_eps = 1e-8;
  while (psd==0) {
    psd = is_posdef(2*G-diag(s*(1-s_eps),length(s)))
    if (!psd) {
      s_eps = s_eps*10
    }
  }
  s = s*(1-s_eps)
  
  # Scale back the results for a covariance matrix
  return(s*diag(Sigma))
}

# ---Half-data ModelXt Gaussian---
ModelXt_knockoff_generate_gaussian <- function(X, aug_Omega) {
  n <- nrow(X)
  p <- ncol(X)
  
  omega <- aug_Omega[(p+1):(2*p), (p+1):(2*p)]
  o1 <- aug_Omega[(p+1):(2*p), 1:p]
  o2 <- aug_Omega[(p+1):(2*p), (2*p+1):(3*p)]
  inv_omega <- inv(omega)
  omegainv <- (t(inv_omega) + inv_omega) / 2
  mu_t1 <- -omegainv %*% o1
  mu_t2 <- -omegainv %*% o2
  
  # s <- solve_equi(omegainv)
  # D <- diag(p) * s
  r <- eigen(omega)
  max.eig <- r$values[1]
  D <- (2/max.eig)*diag(p)
  
  X_k <- matrix(0, nrow = n, ncol = p)
  W <- diag(p) - D %*% omega
  sigma_cond <- 2 * D - D %*% omega %*% D
  for (i in 1:n) {
    if (i == 1) {
      mu_t <- mu_t2 %*% X[i+1, ]
      mu_cond <- mu_t + W %*% (X[i, ] - mu_t)
      X_k[i, ] <- mvrnorm(1, mu_cond, sigma_cond)
    } else if (i == n) {
      mu_t <- mu_t1 %*% X[i-1, ]
      mu_cond <- mu_t + W %*% (X[i, ] - mu_t)
      X_k[i, ] <- mvrnorm(1, mu_cond, sigma_cond)
    } else {
      mu_t <- mu_t1 %*% X[i-1, ] + mu_t2 %*% X[i+1, ]
      mu_cond <- mu_t + W %*% (X[i, ] - mu_t)
      X_k[i, ] <- mvrnorm(1, mu_cond, sigma_cond)
    }
  }
  return(X_k)
}


knockoff_stats <- function(X, X_k, y) {
  p <- ncol(X)
  n <- nrow(X)
  
  swap <- rbinom(p, 1, 0.5)
  swap_M <- matrix(rep(swap, each = n), nrow = n, ncol = p)
  
  X_swap <- X * (1 - swap_M) + X_k * swap_M
  Xk_swap <- X * swap_M + X_k * (1 - swap_M)
  
  X_combined <- cbind(X_swap, Xk_swap)
  
  # LCD Calculator
  lambda_seq <- 10^seq(2, -2, by = -.2)
  
  cv_output <- cv.glmnet(X_combined, y,
                         alpha = 1, lambda = lambda_seq)
  best_lam <- cv_output$lambda.min
  
  lasso_best <- glmnet(X_combined, y, alpha = 1, lambda = best_lam, intercept = TRUE)
  coefs <- lasso_best$beta
  
  Z <- coefs[1:(2*p)]
  orig <- 1:p
  W <- abs(Z[orig]) - abs(Z[orig + p])
  W <- W * (1 - 2 * swap)
  
  return(W)
}


knockoff_threshold <- function(W, fdr = 0.20, offset = 1) {
  # offset = 1 for knockoff+ filter
  
  if (!(offset %in% c(0, 1))) {
    stop("Input offset must be either 0 or 1")
  }
  
  W <- as.numeric(W)
  W_choose <- W[W != 0]
  
  if (length(W_choose) == 0) {
    return(Inf)
  }
  
  ts <- sort(abs(W_choose))
  ratio <- sapply(ts, function(t) {
    (offset + sum(W <= -t)) / max(1, sum(W >= t))
  })
  
  ok <- ts[ratio <= fdr]
  if (length(ok) > 0) {
    return(min(ok))
  } else {
    return(Inf)
  }
}


fdr_compute <- function(selection, p, nonzero) {
  false_positives <- length(setdiff(selection, nonzero))
  return(false_positives / max(1, length(selection)))
}

power_compute <- function(selection, nonzero) {
  true_positives <- length(intersect(selection, nonzero))
  return(true_positives / length(nonzero))
}


e_value <- function(X, y, tau1, n, p, method = 'LCD') {
  X_org <- X[[1]]
  X_k <- X[[2]]
  
  e_value_final_vector <- rep(0, p)
  odd <- seq(2, n, by = 2)
  even <- seq(1, n, by = 2)
  
  subsamples <- list(
    list(X_org[even, ], X_k[even, ], as.vector(y[even])),
    list(X_org[odd, ], X_k[odd, ], as.vector(y[odd]))
  )
  
  for (S in subsamples) {
    X_temp <- S[[1]]
    X_k_temp <- S[[2]]
    y_temp <- S[[3]]
    
    if (method == 'LCD') {
      w_vector <- knockoff_stats(X_temp, X_k_temp, y_temp)
    } else {
      stop("Wrong method")
    }
    
    T <- knockoff_threshold(w_vector, tau1)
    e_value_vector <- rep(0, p)
    denominator <- 1 + sum(w_vector <= -T)
    indices_above_T <- w_vector >= T
    e_value_vector[indices_above_T] <- p / denominator
    e_value_final_vector <- e_value_final_vector + e_value_vector
  }
  
  return(e_value_final_vector / 2)
}


e_BH <- function(evalues, fdr) {
  len_ <- length(evalues)
  sorted.evalues <- sort(evalues, decreasing = TRUE)
  e.threshold <- 0
  for (k in 1:len_) {
    if (sorted.evalues[k] >= (len_ / (fdr * k))) {e.threshold <- k}
  }
  return(sorted.evalues[e.threshold])
}

# ModelXt e-value
e_select <- function(X, X_k, y, fdr) {
  n <- nrow(X)
  p <- ncol(X)
  e_values <- e_value(list(X, X_k), y, fdr/2, n, p)
  e_th <- e_BH(e_values, fdr)
  selection <- which(e_values >= e_th)
  return(selection)
}



DIM <- function(x) {
  if( is.null( dim(x) ) )
    return( length(x) )
  dim(x)
}