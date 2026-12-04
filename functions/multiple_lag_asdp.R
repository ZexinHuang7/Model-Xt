#!/usr/bin/env Rscript
# Tables E.2 through E.6. Single-setting engine used by simulate_multiple_lag.R.
# Inputs: --family, --model, --innovation, --n, --eta, --iota, --reps,
# --seed, --cores, --fdr, --t-asdp-mode, --methods, and --out-root.

# Model-Xt multiple-lag simulations (Appendix E.1--E.3).
# TSKI and Model-X benchmarks follow modelxt_paper_master_allmethods.R.
# MXt-A: conditional ISEE Gaussian estimate, ASDP diag(s), odd/even e-values.
# The stationary linear ARX design also has a Gaussian or true-t5 oracle.
# Run the manuscript settings with simulate_multiple_lag.R.

suppressPackageStartupMessages({
  library(MASS)
  library(glmnet)
  library(knockoff)
})

parse_args <- function(args) {
  ans <- list()
  i <- 1L
  while (i <= length(args)) {
    if (!startsWith(args[i], "--")) stop("Unexpected argument: ", args[i])
    name <- substring(args[i], 3L)
    if (i == length(args) || startsWith(args[i + 1L], "--")) {
      ans[[name]] <- "true"
      i <- i + 1L
    } else {
      ans[[name]] <- args[i + 1L]
      i <- i + 2L
    }
  }
  ans
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
arg <- function(name, default) if (is.null(args[[name]])) default else args[[name]]
as_int <- function(name, default) as.integer(arg(name, default))
as_num <- function(name, default) as.numeric(arg(name, default))
as_flag <- function(name, default = FALSE) {
  tolower(as.character(arg(name, default))) %in% c("true", "yes", "1", "t")
}

N <- as_int("n", 200L)
ETA <- as_num("eta", 0.2)
FAMILY <- arg("family", "stationary")
MODEL <- toupper(arg("model", "ARX"))
IOTA <- as_int("iota", 0L)
INNOV <- arg("innovation", "gaussian")
REPS <- as_int("reps", 100L)
CORES <- as_int("cores", 1L)
SEED <- as_int("seed", 2026L)
FDR <- as_num("fdr", 0.20)
OUT_ROOT <- arg("out-root", "modelxt_asdp_results")
S_METHOD <- "asdp"                # All Gaussian kernels use ASDP
T_ASDP_MODE <- tolower(arg("t-asdp-mode", "template"))
# Exact t5 posterior scales vary by row. 'template' uses an ASDP solution
# at unit scales, rescaled for each exact conditional covariance.
# 'exact' re-solves the 250-dimensional ASDP at every row (very expensive).
RESUME <- as_flag("resume", TRUE)
RHO_START <- as_num("rho-start", 0.2)
RHO_END <- as_num("rho-end", 0.8)
# Default methods depend on the data-generating model; see checks below.
method_arg <- arg("methods", "auto")
if (identical(method_arg, "auto")) {
  METHODS <- c("approx_isee")
  if (MODEL == "ARX") {
    if (INNOV == "gaussian") {
      METHODS <- c(METHODS, "approx_gaussian_oracle")
    } else if (FAMILY == "stationary") {
      METHODS <- c(METHODS, "approx_gaussian_approx", "approx_t_oracle")
    }
  }
  METHODS <- c(METHODS, "modelx", "modelx_plus", "tski_q0", "tski_q1", "tski_q2")
} else {
  METHODS <- trimws(strsplit(method_arg, ",", fixed = TRUE)[[1L]])
}

LY <- 20L
LZ <- 5L
PZ <- 50L
P <- LY + LZ * PZ
BURNIN <- 200L
BASE <- 0.7
ALPHA_X <- 0.6
THRESHOLD <- 0.7
RHO2 <- 0.2
L <- 1L + max(2L * LY, LY + LZ - 1L)
TRUE_INDEX <- c(1:2, 21:35)

if (!FAMILY %in% c("stationary", "locally_stationary")) stop("Invalid family")
if (!MODEL %in% c("ARX", "SETARX")) stop("Invalid model")
if (!INNOV %in% c("gaussian", "student_t5")) stop("Invalid innovation")
if (MODEL == "ARX") IOTA <- 0L
if (MODEL == "SETARX" && !IOTA %in% c(0L, 5L)) stop("iota must be 0 or 5")
if (N <= L + 10L) stop("n is too small for the multiple-lag design")
if (REPS < 1L || CORES < 1L) stop("reps and cores must be positive")

allowed <- c("approx_isee", "approx_gaussian_oracle", "approx_gaussian_approx", "approx_t_oracle",
             "modelx", "modelx_plus", "tski_q0", "tski_q1", "tski_q2")
if (any(!METHODS %in% allowed)) {
  stop("Unknown method: ", paste(setdiff(METHODS, allowed), collapse = ", "))
}
if (!T_ASDP_MODE %in% c("template", "exact")) {
  stop("--t-asdp-mode must be template or exact")
}
if (any(c("approx_gaussian_oracle", "approx_gaussian_approx", "approx_t_oracle") %in% METHODS) &&
    MODEL != "ARX") {
  stop("Known-parameter oracles are implemented only for linear ARX")
}
if (any(c("approx_gaussian_approx", "approx_t_oracle") %in% METHODS) &&
    FAMILY != "stationary") {
  stop("t5 Oracle and Gaussian approximation require stationary ARX")
}
if ("approx_gaussian_oracle" %in% METHODS && INNOV != "gaussian") {
  stop("Gaussian oracle is available only with Gaussian innovations")
}
if ("approx_gaussian_approx" %in% METHODS && INNOV != "student_t5") {
  stop("Known-parameter Gaussian approximation requires student_t5 innovations")
}
if ("approx_t_oracle" %in% METHODS && INNOV != "student_t5") {
  stop("t5 oracle requires --innovation student_t5")
}
if (!length(METHODS)) stop("No methods requested")
if (T_ASDP_MODE == "exact" && "approx_t_oracle" %in% METHODS) {
  message("Warning: exact rowwise t5 ASDP is computationally very expensive")
}

script <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script)) {
  root <- dirname(normalizePath(sub("^--file=", "", script[1L])))
  setwd(dirname(root))
  here::i_am("functions/multiple_lag_asdp.R")
}
# The revised MXt-Approx also needs the original ISEE implementation.
if ("approx_isee" %in% METHODS || any(grepl("^(modelx|tski)", METHODS))) {
  for (f in c("functions/isee_all.R", "functions/LCD_MDA.R")) {
    if (!file.exists(f)) stop("Missing dependency: ", f,
                              ". Copy this script to the root of the Model-Xt R project.")
    source(f)
  }
  stopifnot(exists("isee", mode = "function"))
  if (any(grepl("^(modelx|tski)", METHODS))) {
    stopifnot(exists("gknockoffX", mode = "function"))
  }
}

# Data generation -----------------------------------------------------------

toeplitz_cov <- function(p = PZ, rho = RHO2) {
  rho^abs(outer(seq_len(p), seq_len(p), "-"))
}

simulate_data <- function(n, seed) {
  set.seed(seed)
  nt <- n + BURNIN
  rho <- if (FAMILY == "stationary") {
    rep(ETA, nt)
  } else {
    c(rep(RHO_START, BURNIN), seq(RHO_START, RHO_END, length.out = n))
  }
  ez <- MASS::mvrnorm(nt, rep(0, PZ), toeplitz_cov())
  Z <- matrix(0, nt, PZ)
  Z[1L, ] <- ez[1L, ]
  for (t in 2:nt) Z[t, ] <- rho[t] * Z[t - 1L, ] + ez[t, ]

  ey <- if (INNOV == "gaussian") rnorm(nt) else sqrt(3 / 5) * rt(nt, df = 5)
  Y <- numeric(nt)
  for (t in seq_len(nt)) {
    y1 <- if (t >= 2L) Y[t - 1L] else 0
    y2 <- if (t >= 3L) Y[t - 2L] else 0
    if (MODEL == "ARX") {
      mu <- BASE * y1 - BASE / 2 * y2 + ALPHA_X * sum(Z[t, 1:15])
    } else {
      high <- y1 > THRESHOLD
      ypart <- if (high) BASE * y1 - BASE / 2 * y2 else -BASE * y1 + BASE / 2 * y2
      if (high || IOTA == 0L) {
        zpart <- ALPHA_X * sum(Z[t, 1:15])
      } else {
        zpart <- ALPHA_X * (-sum(Z[t, 1:5]) + sum(Z[t, 6:15]))
      }
      mu <- ypart + zpart
    }
    Y[t] <- mu + ey[t]
  }
  keep <- (BURNIN + 1L):nt
  list(Z = Z[keep, , drop = FALSE], Y = Y[keep])
}

build_X <- function(Z, Y, times) {
  X <- matrix(0, length(times), P)
  for (i in seq_along(times)) {
    t <- times[i]
    X[i, 1:LY] <- Y[t - seq_len(LY)]
    for (lag in 0:(LZ - 1L)) {
      j <- LY + lag * PZ + seq_len(PZ)
      X[i, j] <- Z[t - lag, ]
    }
  }
  X
}

# Estimate P(X^t | B^t) by ISEE on the full augmented design.
# B^t = (Y_{t-2*LY : t-LY-1}, Z_{t-LY-LZ+1 : t-LZ}).
# None of its entries overlap with X^t.
build_boundary <- function(Z, Y, times) {
  nb <- LY + LY * PZ
  B <- matrix(NA_real_, length(times), nb)
  for (i in seq_along(times)) {
    t <- times[i]
    B[i, seq_len(LY)] <- Y[(t - 2L * LY):(t - LY - 1L)]
    zpast <- Z[(t - LY - LZ + 1L):(t - LZ), , drop = FALSE]
    B[i, LY + seq_len(LY * PZ)] <- as.numeric(t(zpast))
  }
  B
}

# Let Omega be the ISEE precision of (X,B), partitioned in that order.
# Sigma(X|B) = Omega_XX^{-1},
# E(X|B=b) = mu_X - Omega_XX^{-1} Omega_XB (b-mu_B).
fit_isee_conditional <- function(Z, Y, times) {
  X <- build_X(Z, Y, times)
  B <- build_boundary(Z, Y, times)
  aug <- cbind(X, B)
  message("ISEE on augmented design: n=", nrow(aug), ", p=", ncol(aug))
  fit <- isee(aug, "log", 5, 0, 0)
  Omega <- get_precision(fit)
  if (any(dim(Omega) != ncol(aug))) {
    stop("Unexpected ISEE precision dimensions")
  }
  Oxx <- as.matrix(Omega[seq_len(P), seq_len(P), drop = FALSE])
  Oxb <- as.matrix(Omega[seq_len(P), P + seq_len(ncol(B)), drop = FALSE])
  Oxx <- (Oxx + t(Oxx)) / 2
  # ISEE may return a slightly indefinite estimated precision in small samples.
  ee <- eigen(Oxx, symmetric = TRUE)
  floor <- 1e-5 * max(mean(abs(ee$values)), 1)
  if (min(ee$values) < floor) {
    message("Regularizing ISEE Omega_XX (min eigenvalue: ",
            signif(min(ee$values), 3), ")")
    Oxx <- ee$vectors %*% (pmax(ee$values, floor) * t(ee$vectors))
  }
  Sigma <- chol2inv(chol(Oxx))
  K <- Sigma %*% Oxb
  center <- sweep(B, 2L, colMeans(B), "-")
  mu <- matrix(colMeans(X), nrow(X), P, byrow = TRUE) - center %*% t(K)
  list(X = X, mu = mu, Sigma = (Sigma + t(Sigma)) / 2)
}

# Oracle transition parameters from the ARX data-generating mechanism.
true_transition <- function() {
  list(rho = ETA, zint = rep(0, PZ), omega = toeplitz_cov(),
       intercept = 0, phi = c(BASE, -BASE / 2),
       beta = c(rep(ALPHA_X, 15L), rep(0, PZ - 15L)), sig_y = 1)
}

# X^t | B^t has 20 response innovations and five 50-dimensional Z innovations.
# The matrix maps these independent innovations into the coordinates of X^t.
make_covariance_components <- function(par) {
  A <- matrix(0, P, P)
  zpath <- vector("list", LZ)
  prev_z <- matrix(0, PZ, P)
  rho_steps <- if (is.null(par$rho_steps)) rep(par$rho, LZ) else par$rho_steps
  for (h in seq_len(LZ)) {
    current <- rho_steps[h] * prev_z
    j <- LY + (h - 1L) * PZ + seq_len(PZ)
    current[cbind(seq_len(PZ), j)] <- current[cbind(seq_len(PZ), j)] + 1
    zpath[[h]] <- current
    prev_z <- current
  }

  ypath <- matrix(0, LY, P)
  prev1 <- prev2 <- numeric(P)
  for (h in seq_len(LY)) {
    zh <- h - LY + LZ - 1L
    zpart <- if (zh >= 1L) as.numeric(par$beta %*% zpath[[zh]]) else numeric(P)
    cur <- par$phi[1L] * prev1 + par$phi[2L] * prev2 + zpart
    cur[h] <- cur[h] + 1
    ypath[h, ] <- cur
    prev2 <- prev1
    prev1 <- cur
  }
  A[1:LY, ] <- ypath[LY:1, , drop = FALSE]
  for (lag in 0:(LZ - 1L)) {
    j <- LY + lag * PZ + seq_len(PZ)
    A[j, ] <- zpath[[LZ - lag]]
  }

  Q <- matrix(0, P, P)
  Q[cbind(seq_len(LY), seq_len(LY))] <- par$sig_y^2
  for (h in 0:(LZ - 1L)) {
    j <- LY + h * PZ + seq_len(PZ)
    Q[j, j] <- par$omega
  }
  S <- A %*% Q %*% t(A)
  list(S = (S + t(S)) / 2, Ay = A[, seq_len(LY), drop = FALSE])
}


# The ARX mapping from innovations to X^t is fixed within each setting.
# Only the t5 innovation variances change across time points.
conditional_covariance <- local({
  cached <- NULL
  cached_rho <- NULL
  function(par, y_var = rep(par$sig_y^2, LY)) {
    stopifnot(length(y_var) == LY, all(is.finite(y_var)), all(y_var > 0))
    rho_key <- if (is.null(par$rho_steps)) par$rho else par$rho_steps
    if (is.null(cached) || !identical(cached_rho, rho_key)) {
      cached <<- make_covariance_components(par)
      cached_rho <<- rho_key
    }
    d <- y_var - par$sig_y^2
    if (all(abs(d) < 1e-15)) return(cached$S)
    A <- cached$Ay
    S <- cached$S + sweep(A, 2L, d, "*") %*% t(A)
    (S + t(S)) / 2
  }
})

conditional_mean <- function(t, Z, Y, par) {
  prevz <- Z[t - LZ, ]
  zpath <- vector("list", LZ)
  rho_steps <- if (is.null(par$rho_steps)) rep(par$rho, LZ) else par$rho_steps
  for (h in seq_len(LZ)) {
    prevz <- par$zint + rho_steps[h] * prevz
    zpath[[h]] <- prevz
  }
  prev1 <- Y[t - LY - 1L]
  prev2 <- Y[t - LY - 2L]
  ymu <- numeric(LY)
  for (h in seq_len(LY)) {
    s <- t - LY + h - 1L
    j <- h - LY + LZ - 1L
    zmu <- if (j >= 1L) zpath[[j]] else Z[s, ]
    ymu[h] <- par$intercept + par$phi[1L] * prev1 +
      par$phi[2L] * prev2 + sum(par$beta * zmu)
    prev2 <- prev1
    prev1 <- ymu[h]
  }
  c(rev(ymu), unlist(rev(zpath), use.names = FALSE))
}

# Gaussian conditional knockoffs. ASDP selects a coordinate-specific diag(s).
# For the t oracle, an ASDP template may be shrunk to remain feasible at the
# row-specific scale-mixture covariance. This changes s, not the true t law.
make_kernel <- function(Sigma, template = NULL) {
  Sigma <- (Sigma + t(Sigma)) / 2
  p <- nrow(Sigma)
  if (any(!is.finite(Sigma)) || any(diag(Sigma) <= 0)) stop("Invalid covariance")
  Sinv <- chol2inv(chol(Sigma))
  if (is.null(template)) {
    s <- as.numeric(knockoff::create.solve_asdp(
      Sigma, max.size = 500, verbose = FALSE))
  } else {
    if (length(template) != p) stop("Wrong ASDP template dimension")
    s0 <- pmax(as.numeric(template), 0)
    if (any(s0 > 0)) {
      # 2 Sigma - a diag(s0) >= 0  iff
      # a lambda_max(D0^1/2 Sigma^-1 D0^1/2) <= 2.
      ds <- sqrt(s0)
      M <- Sinv * outer(ds, ds)
      lam <- max(eigen(M, symmetric = TRUE, only.values = TRUE)$values)
      factor <- min(1, 2 / lam)
      s <- factor * s0
    } else {
      s <- s0
    }
  }
  s <- 0.95 * pmax(as.numeric(s), 0)
  D <- diag(s, p)
  V <- 2 * D - D %*% Sinv %*% D
  V <- (V + t(V)) / 2
  root <- tryCatch(t(chol(V)), error = function(e) NULL)
  if (is.null(root)) {
    ev <- eigen(V, symmetric = TRUE)
    tol <- 1e-8 * max(1, max(diag(Sigma)))
    if (min(ev$values) < -tol) stop("ASDP diag(s) is not positive semidefinite")
    root <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), p)
  }
  list(A = diag(p) - D %*% Sinv, root = root,
       ratio = mean(s / diag(Sigma)), s = s)
}

sample_kernel <- function(x, mu, kernel) {
  as.numeric(mu + kernel$A %*% (x - mu) +
               kernel$root %*% rnorm(length(x)))
}

prepare_two_stage <- function(Sigma, templates = NULL) {
  iy <- seq_len(LY)
  iz <- (LY + 1L):P
  Syy <- Sigma[iy, iy, drop = FALSE]
  Szz <- Sigma[iz, iz, drop = FALSE]
  Syz <- Sigma[iy, iz, drop = FALSE]
  Szy <- t(Syz)

  By <- Syz %*% chol2inv(chol(Szz))
  Cy <- Syy - By %*% Szy
  Cy <- (Cy + t(Cy)) / 2
  ky <- make_kernel(Cy, if (is.null(templates)) NULL else templates$y)

  D <- diag(ky$s, LY)
  H <- rbind(cbind(Syy, Syy - D), cbind(Syy - D, Syy))
  Szh <- cbind(Szy, Szy)
  # The Y pair may contain identical coordinates if an ASDP s_j is zero.
  # In that case H is singular; its Moore--Penrose inverse is the correct
  # conditional Gaussian formula on the support of (Y, Yk).
  eh <- eigen((H + t(H)) / 2, symmetric = TRUE)
  tol <- 1e-10 * max(eh$values)
  Hinv <- eh$vectors %*% diag(ifelse(eh$values > tol, 1 / eh$values, 0),
                               length(eh$values)) %*% t(eh$vectors)
  Bz <- Szh %*% Hinv
  Cz <- Szz - Bz %*% t(Szh)
  Cz <- (Cz + t(Cz)) / 2
  kz <- make_kernel(Cz, if (is.null(templates)) NULL else templates$z)
  list(By = By, Bz = Bz, ky = ky, kz = kz)
}

# One pair per row, generated Y first and Z second.
sample_two_stage_row <- function(x, mu, prep) {
  yy <- x[seq_len(LY)]
  zz <- x[(LY + 1L):P]
  muy <- mu[seq_len(LY)]
  muz <- mu[(LY + 1L):P]
  my <- as.numeric(muy + prep$By %*% (zz - muz))
  yk <- sample_kernel(yy, my, prep$ky)
  mz <- as.numeric(muz + prep$Bz %*% c(yy - muy, yk - muy))
  zk <- sample_kernel(zz, mz, prep$kz)
  c(yk, zk)
}

build_isee_design <- function(Z, Y, times, seed) {
  fit <- fit_isee_conditional(Z, Y, times)
  prep <- prepare_two_stage(fit$Sigma)
  Xk <- matrix(NA_real_, length(times), P)
  set.seed(seed)
  for (i in seq_along(times)) {
    Xk[i, ] <- sample_two_stage_row(fit$X[i, ], fit$mu[i, ], prep)
  }
  list(X = fit$X, Xk = Xk, y = Y[times], times = times,
       sratio_y = prep$ky$ratio, sratio_z = prep$kz$ratio)
}

# Cached within a setting; the Gaussian ARX conditional covariance is constant.
get_gaussian_oracle_prep <- local({
  stored <- NULL
  function(par) {
    if (is.null(stored)) stored <<- prepare_two_stage(conditional_covariance(par))
    stored
  }
})

# Gaussian oracle for the correctly specified ARX model.
build_gaussian_oracle_design <- function(Z, Y, times, seed) {
  par <- true_transition()
  prep <- get_gaussian_oracle_prep(par)
  X <- build_X(Z, Y, times)
  Xk <- matrix(NA_real_, length(times), P)
  set.seed(seed)
  for (i in seq_along(times)) {
    mu <- conditional_mean(times[i], Z, Y, par)
    Xk[i, ] <- sample_two_stage_row(X[i, ], mu, prep)
  }
  list(X = X, Xk = Xk, y = Y[times], times = times,
       sratio_y = prep$ky$ratio, sratio_z = prep$kz$ratio)
}

# True Gaussian Oracle when the AR(1) coefficient changes with time.
# Use the known rho path for each row; the ASDP reference diagonal is
# rescaled against the exact, time-specific conditional covariance.
build_local_gaussian_oracle_design <- function(Z, Y, times, seed) {
  par <- true_transition()
  rho_path <- seq(RHO_START, RHO_END, length.out = nrow(Z))
  ref <- par
  ref$rho <- (RHO_START + RHO_END) / 2
  base <- prepare_two_stage(conditional_covariance(ref))
  templates <- if (T_ASDP_MODE == "template") {
    list(y = base$ky$s, z = base$kz$s)
  } else NULL

  X <- build_X(Z, Y, times)
  Xk <- matrix(NA_real_, length(times), P)
  sr_y <- sr_z <- numeric(length(times))
  set.seed(seed)
  for (i in seq_along(times)) {
    t <- times[i]
    par$rho_steps <- rho_path[(t - LZ + 1L):t]
    Sigma <- conditional_covariance(par)
    prep <- prepare_two_stage(Sigma, templates)
    mu <- conditional_mean(t, Z, Y, par)
    Xk[i, ] <- sample_two_stage_row(X[i, ], mu, prep)
    sr_y[i] <- prep$ky$ratio
    sr_z[i] <- prep$kz$ratio
  }
  list(X = X, Xk = Xk, y = Y[times], times = times,
       sratio_y = mean(sr_y), sratio_z = mean(sr_z))
}

# Gaussian approximation to the t5 ARX model, with known transition
# parameters but N(0,1) working Y innovations. This is NOT a true t oracle.
build_gaussian_approx_design <- function(Z, Y, times, seed) {
  build_gaussian_oracle_design(Z, Y, times, seed)
}

# True t5 oracle: standardized t5 innovation has Gaussian scale-mixture form
#   lambda ~ InverseGamma(5/2, 3/2), eps | lambda ~ N(0, lambda).
# Draw lambda from its EXACT posterior given observed ARX innovations:
#   lambda | eps ~ InverseGamma(3, (3 + eps^2)/2).
# Conditional on lambda, the complete X-block is Gaussian. Integrating lambda
# out preserves coordinatewise exchangeability for the ORIGINAL t5 model.
posterior_t_variances <- function(t, Z, Y, par) {
  times <- (t - LY):(t - 1L)
  eps <- vapply(times, function(h) {
    Y[h] - par$phi[1L] * Y[h - 1L] - par$phi[2L] * Y[h - 2L] -
      sum(par$beta * Z[h, ])
  }, numeric(1L))
  (3 + eps^2) / (2 * rgamma(LY, shape = 3, rate = 1))
}

build_t_oracle_design <- function(Z, Y, times, seed) {
  par <- true_transition()
  X <- build_X(Z, Y, times)
  Xk <- matrix(NA_real_, length(times), P)
  sr_y <- sr_z <- numeric(length(times))
  templates <- NULL
  if (T_ASDP_MODE == "template") {
    base <- get_gaussian_oracle_prep(par)
    templates <- list(y = base$ky$s, z = base$kz$s)
  }
  set.seed(seed)
  for (i in seq_along(times)) {
    t <- times[i]
    v <- posterior_t_variances(t, Z, Y, par)
    Sigma <- conditional_covariance(par, y_var = v)
    prep <- prepare_two_stage(Sigma, templates)
    mu <- conditional_mean(t, Z, Y, par)
    Xk[i, ] <- sample_two_stage_row(X[i, ], mu, prep)
    sr_y[i] <- prep$ky$ratio
    sr_z[i] <- prep$kz$ratio
  }
  list(X = X, Xk = Xk, y = Y[times], times = times,
       sratio_y = mean(sr_y), sratio_z = mean(sr_z))
}

# Knockoff statistics and comparison methods --------------------------------

lcd_W <- function(X, Xk, y) {
  if (nrow(X) < 5L) return(rep(0, ncol(X)))
  nf <- min(10L, max(3L, nrow(X) - 1L))
  knockoff::stat.glmnet_coefdiff(X, Xk, y, family = "gaussian",
                                cores = 1, nfolds = nf)
}

knockoff_threshold <- function(W, level, offset) {
  vals <- sort(unique(abs(W[is.finite(W) & abs(W) > 1e-12])))
  for (u in vals) {
    if ((offset + sum(W <= -u)) / max(1L, sum(W >= u)) <= level) return(u)
  }
  Inf
}

evalues_from_W <- function(W, level) {
  u <- knockoff_threshold(W, level, offset = 1L)
  if (!is.finite(u)) return(rep(0, length(W)))
  length(W) * as.numeric(W >= u) / (1 + sum(W <= -u))
}

eBH <- function(e) {
  d <- length(e)
  v <- sort(e, decreasing = TRUE)
  ok <- which(v >= d / (FDR * seq_len(d)))
  if (!length(ok)) return(integer(0))
  which(e >= d / (FDR * max(ok)))
}

run_groups <- function(design, k, level, seed) {
  e <- numeric(P)
  Wlist <- vector("list", k)
  counts <- integer(k)
  for (r in 0:(k - 1L)) {
    idx <- which(design$times %% k == r)
    counts[r + 1L] <- length(idx)
    set.seed(seed + r)
    W <- lcd_W(design$X[idx, , drop = FALSE],
               design$Xk[idx, , drop = FALSE], design$y[idx])
    Wlist[[r + 1L]] <- W
    e <- e + evalues_from_W(W, level)
  }
  list(selected = eBH(e / k), Wlist = Wlist, nfit = mean(counts))
}

get_precision <- function(obj) {
  if (!is.null(obj$Omega.isee)) return(obj$Omega.isee)
  if (!is.null(obj$Omega.is)) return(obj$Omega.is)
  stop("ISEE returned no precision matrix")
}

prepare_tski <- function(Z, Y) {
  times <- (LY + 1L):length(Y)
  X <- build_X(Z, Y, times)
  y <- Y[times]
  obj <- isee(X, "log", 5, 0, 0)
  Omega <- get_precision(obj)
  Xaug <- gknockoffX(X, Omega)
  if (ncol(Xaug) == 2L * P) {
    Xorig <- Xaug[, 1:P, drop = FALSE]
    Xk <- Xaug[, (P + 1L):(2L * P), drop = FALSE]
  } else if (ncol(Xaug) == P) {
    Xorig <- X
    Xk <- Xaug
  } else stop("Unexpected gknockoffX output dimension")
  list(X = Xorig, Xk = Xk, y = y, times = times)
}

run_modelx_pair <- function(design, seed_fit) {
  # Model-X and Model-X+ use the same full-data W statistics.
  # The only difference is the knockoff threshold offset:
  #   Model-X  : offset = 0
  #   Model-X+ : offset = 1
  set.seed(seed_fit)
  W <- lcd_W(design$X, design$Xk, design$y)
  common <- list(W_list = list(W), N_per_fit = nrow(design$X))
  list(
    modelx = c(common, list(selected = which(W >= knockoff_threshold(W, FDR, 0L)))),
    modelx_plus = c(common, list(selected = which(W >= knockoff_threshold(W, FDR, 1L))))
  )
}


selected_metrics <- function(selected, Wlist) {
  selected <- as.integer(selected)
  null <- setdiff(seq_len(P), TRUE_INDEX)
  pos_rate <- function(js) {
    v <- unlist(lapply(Wlist, function(w) w[js]), use.names = FALSE)
    v <- v[is.finite(v) & abs(v) > 1e-12]
    c(sum(v > 0), length(v))
  }
  a <- pos_rate(null)
  b <- pos_rate(3:LY)
  c0 <- pos_rate((LY + 16L):(LY + PZ))
  d0 <- pos_rate((LY + PZ + 1L):P)
  c(FDP = length(setdiff(selected, TRUE_INDEX)) / max(length(selected), 1L),
    Power = length(intersect(selected, TRUE_INDEX)) / length(TRUE_INDEX),
    Power_Y = length(intersect(selected, 1:2)) / 2,
    Power_Z = length(intersect(selected, 21:35)) / 15,
    NSelected = length(selected),
    NullWPositive_All = a[1L], NullWNonzero_All = a[2L],
    NullWPositive_Y = b[1L], NullWNonzero_Y = b[2L],
    NullWPositive_ZCurrent = c0[1L], NullWNonzero_ZCurrent = c0[2L],
    NullWPositive_ZPast = d0[1L], NullWNonzero_ZPast = d0[2L])
}

method_result <- function(name, selected, Wlist, rep_id, nfit, elapsed, kind,
                          sratio_y = NA_real_, sratio_z = NA_real_) {
  m <- selected_metrics(selected, Wlist)
  data.frame(rep = rep_id, family = FAMILY, model = MODEL, innovation = INNOV,
             n = N, eta = if (FAMILY == "stationary") ETA else NA_real_,
             iota = IOTA, Method = name, Estimation = kind, N_per_fit = nfit,
             as.list(m), Sratio_Y = sratio_y, Sratio_Z = sratio_z,
             RuntimeSec = elapsed, check.names = FALSE)
}

setting_seed <- function(rep_id) {
  family_no <- if (FAMILY == "stationary") 1L else 2L
  model_no <- if (MODEL == "ARX") 1L else 2L
  rho_no <- if (FAMILY == "stationary") as.integer(ETA * 1000) else 999L
  as.integer(SEED + family_no * 100000000L + model_no * 10000000L +
               N * 1000L + rho_no + IOTA + rep_id * 1000003L)
}

one_rep <- function(rep_id) {
  seed <- setting_seed(rep_id)
  dat <- simulate_data(N, seed)
  Z <- dat$Z
  Y <- dat$Y
  out <- list()
  add <- function(x) out[[length(out) + 1L]] <<- x

  times <- L:N
  if ("approx_isee" %in% METHODS) {
    start <- proc.time()[3L]
    D <- build_isee_design(Z, Y, times, seed + 10002L)
    result <- run_groups(D, 2L, FDR / 2, seed + 10003L)
    add(method_result("MXt-A-ISEE", result$selected, result$Wlist, rep_id,
                      result$nfit, proc.time()[3L] - start, "ISEE Gaussian",
                      D$sratio_y, D$sratio_z))
  }
  if ("approx_gaussian_oracle" %in% METHODS) {
    start <- proc.time()[3L]
    D <- if (FAMILY == "stationary") {
      build_gaussian_oracle_design(Z, Y, times, seed + 20002L)
    } else {
      build_local_gaussian_oracle_design(Z, Y, times, seed + 20002L)
    }
    result <- run_groups(D, 2L, FDR / 2, seed + 20003L)
    add(method_result("MXt-A-GaussianOracle", result$selected, result$Wlist,
                      rep_id, result$nfit, proc.time()[3L] - start,
                      if (FAMILY == "stationary") "True Gaussian ARX"
                      else "True time-varying Gaussian ARX",
                      D$sratio_y, D$sratio_z))
  }
  if ("approx_gaussian_approx" %in% METHODS) {
    start <- proc.time()[3L]
    D <- build_gaussian_approx_design(Z, Y, times, seed + 20502L)
    result <- run_groups(D, 2L, FDR / 2, seed + 20503L)
    add(method_result("MXt-A-GaussianApprox", result$selected, result$Wlist,
                      rep_id, result$nfit, proc.time()[3L] - start,
                      "True ARX parameters, Gaussian working law",
                      D$sratio_y, D$sratio_z))
  }
  if ("approx_t_oracle" %in% METHODS) {
    start <- proc.time()[3L]
    D <- build_t_oracle_design(Z, Y, times, seed + 21002L)
    result <- run_groups(D, 2L, FDR / 2, seed + 21003L)
    add(method_result("MXt-A-t5Oracle", result$selected, result$Wlist,
                      rep_id, result$nfit, proc.time()[3L] - start,
                      "Exact t5 scale-mixture", D$sratio_y, D$sratio_z))
  }

  if (any(c("modelx", "modelx_plus", "tski_q0", "tski_q1", "tski_q2") %in% METHODS)) {
    start <- proc.time()[3L]
    set.seed(seed + 30001L)
    D <- prepare_tski(Z, Y)
    build_time <- proc.time()[3L] - start
    if (any(c("modelx", "modelx_plus") %in% METHODS)) {
      start <- proc.time()[3L]
      pair <- run_modelx_pair(D, seed + 30002L)
      tm <- build_time + proc.time()[3L] - start
      if ("modelx" %in% METHODS) {
        add(method_result("Model-X", pair$modelx$selected, pair$modelx$W_list,
                          rep_id, nrow(D$X), tm, "ISEE"))
      }
      if ("modelx_plus" %in% METHODS) {
        add(method_result("Model-X+", pair$modelx_plus$selected, pair$modelx_plus$W_list,
                          rep_id, nrow(D$X), tm, "ISEE"))
      }
    }
    for (q in 0:2) {
      key <- paste0("tski_q", q)
      if (!key %in% METHODS) next
      start <- proc.time()[3L]
      result <- run_groups(D, q + 1L, FDR / (q + 1L), seed + 40000L + q * 100L)
      add(method_result(paste0("TSKI-q", q), result$selected, result$Wlist,
                        rep_id, result$nfit, build_time + proc.time()[3L] - start, "ISEE"))
    }
  }
  do.call(rbind, out)
}

# Results, checkpoints, and parallel repetitions -----------------------------

fmt <- function(x) gsub("\\.", "p", as.character(x))
name <- paste(FAMILY, MODEL, INNOV, paste0("n", N),
              if (FAMILY == "stationary") paste0("rho", fmt(ETA)) else paste0("rho", fmt(RHO_START), "to", fmt(RHO_END)),
              if (MODEL == "SETARX") paste0("iota", IOTA) else "", sep = "_")
name <- sub("_$", "", name)
folder <- file.path(OUT_ROOT, name)
dir.create(folder, showWarnings = FALSE, recursive = TRUE)
checkpoint <- file.path(folder, "checkpoint.csv")

config <- data.frame(name = c("seed", "reps", "methods", "family", "model", "innovation",
                              "n", "rho", "rho_start", "rho_end", "iota", "FDR", "LY", "LZ", "PZ", "L", "s_method", "t_asdp_mode", "code_version"),
                     value = c(SEED, REPS, paste(METHODS, collapse = ","), FAMILY, MODEL,
                               INNOV, N, ETA, RHO_START, RHO_END, IOTA, FDR, LY, LZ, PZ, L, S_METHOD, T_ASDP_MODE, "2026-11-14-full-asdp-v2"))
if (RESUME && file.exists(file.path(folder, "config.csv"))) {
  old_config <- read.csv(file.path(folder, "config.csv"), stringsAsFactors = FALSE)
  keys <- setdiff(config$name, "reps")
  old <- setNames(as.character(old_config$value), old_config$name)
  now <- setNames(as.character(config$value), config$name)
  if (!identical(unname(old[keys]), unname(now[keys]))) {
    stop("Existing checkpoint has a different configuration: ", folder)
  }
}
write.csv(config, file.path(folder, "config.csv"), row.names = FALSE)

raw <- if (RESUME && file.exists(checkpoint)) read.csv(checkpoint) else NULL
expected <- c(if ("approx_isee" %in% METHODS) "MXt-A-ISEE",
              if ("approx_gaussian_oracle" %in% METHODS) "MXt-A-GaussianOracle",
              if ("approx_gaussian_approx" %in% METHODS) "MXt-A-GaussianApprox",
              if ("approx_t_oracle" %in% METHODS) "MXt-A-t5Oracle",
              if ("modelx" %in% METHODS) "Model-X",
              if ("modelx_plus" %in% METHODS) "Model-X+",
              paste0("TSKI-q", 0:2)[paste0("tski_q", 0:2) %in% METHODS])

finished <- integer(0)
if (!is.null(raw) && nrow(raw)) {
  tab <- table(raw$rep, raw$Method)
  if (all(expected %in% colnames(tab))) {
    finished <- as.integer(rownames(tab)[rowSums(tab[, expected, drop = FALSE] > 0) == length(expected)])
  }
}
pending <- setdiff(seq_len(REPS), finished)
message(name, ": ", length(pending), "/", REPS, " replications remaining")

if (length(pending)) {
  chunks <- split(pending, ceiling(seq_along(pending) / max(1L, CORES)))
  for (i in seq_along(chunks)) {
    ids <- chunks[[i]]
    message("  batch ", i, "/", length(chunks), ", reps ", paste(ids, collapse = ","))
    ans <- if (CORES > 1L && .Platform$OS.type != "windows") {
      parallel::mclapply(ids, one_rep, mc.cores = min(CORES, length(ids)), mc.preschedule = FALSE)
    } else lapply(ids, one_rep)
    bad <- vapply(ans, inherits, logical(1L), what = "try-error")
    if (any(bad)) stop("Replication failed: ", paste(ids[bad], collapse = ","))
    fresh <- do.call(rbind, ans)
    raw <- if (is.null(raw)) fresh else rbind(raw, fresh)
    key <- paste(raw$rep, raw$Method)
    raw <- raw[!duplicated(key, fromLast = TRUE), , drop = FALSE]
    raw <- raw[order(raw$rep, raw$Method), , drop = FALSE]
    tmp <- paste0(checkpoint, ".tmp")
    write.csv(raw, tmp, row.names = FALSE)
    if (!file.rename(tmp, checkpoint)) stop("Cannot save checkpoint: ", checkpoint)
  }
}
if (is.null(raw) || !nrow(raw)) stop("No results")

summarize_one <- function(x) {
  count_ratio <- function(a, b) if (sum(x[[b]]) > 0) sum(x[[a]]) / sum(x[[b]]) else NA_real_
  data.frame(Method = x$Method[1L], Estimation = x$Estimation[1L],
             FDR = mean(x$FDP), SD_FDR = sd(x$FDP),
             Power = mean(x$Power), SD_Power = sd(x$Power),
             Power_Y = mean(x$Power_Y), Power_Z = mean(x$Power_Z),
             Mean_Selected = mean(x$NSelected), N_per_fit = mean(x$N_per_fit),
             Sratio_Y = if (all(is.na(x$Sratio_Y))) NA_real_ else mean(x$Sratio_Y, na.rm = TRUE),
             Sratio_Z = if (all(is.na(x$Sratio_Z))) NA_real_ else mean(x$Sratio_Z, na.rm = TRUE),
             NullWPos_All = count_ratio("NullWPositive_All", "NullWNonzero_All"),
             NullWPos_Y = count_ratio("NullWPositive_Y", "NullWNonzero_Y"),
             NullWPos_ZCurrent = count_ratio("NullWPositive_ZCurrent", "NullWNonzero_ZCurrent"),
             NullWPos_ZPast = count_ratio("NullWPositive_ZPast", "NullWNonzero_ZPast"),
             Mean_RuntimeSec = mean(x$RuntimeSec), R = nrow(x))
}
summary <- do.call(rbind, lapply(split(raw, raw$Method), summarize_one))
summary <- summary[match(expected, summary$Method), , drop = FALSE]
write.csv(raw, file.path(folder, "raw_results.csv"), row.names = FALSE)
write.csv(summary, file.path(folder, "summary.csv"), row.names = FALSE)
print(summary, row.names = FALSE)
message("Saved to ", folder)
