# Tables 1 and E.1. Baseline calculations from the original simulation.R.
# The entry point supplies sample size, temporal correlation, and a seed.
original_competing_methods <- function(n, alpha, setting, seed) {
  set.seed(seed)
  p <- 250L
  fdr <- 0.2
  sigma <- 0.7 ^ abs(outer(seq_len(p), seq_len(p), "-"))
  A <- diag(alpha, p)
  nonzero <- seq_len(20L)
  beta <- rep(0, p)
  beta[nonzero] <- 0.4
  if (setting == "SETARX") {
    nonzero <- c(nonzero, p + 1L)
    data_result <- data_generate_setarx(n, p, beta, sigma, A)
  } else {
    data_result <- data_generate_arx(n, p, beta, sigma, A)
  }
  X <- data_result$X
  y <- data_result$y

  e.values.results.saving <- list(LCD1 = list(), LCD2 = list(), LCD3 = list())
  x_fdp <- x_power <- xp_fdp <- xp_power <- numeric()
  FDP.total.LCD1 <- FDP.total.LCD2 <- FDP.total.LCD3 <- numeric()
  PP.LCD1 <- PP.LCD2 <- PP.LCD3 <- numeric()
  # -----TSKI-----
  obj <- isee(X, "log", 5, 0, 0)
  Omega <- obj$Omega.is
  X_1 = gknockoffX(X, Omega)
  
  p <- ncol(X)
  # --TSKI(q=0)--
  
  subsample.list1 <- list()
  indices <- seq(from = 1, to=n, by=1)
  subsample.list1[[1]] <- list(X_1[indices,], y[indices])

  e.values.results.LCD1 <- e.value.calculator(subsample.list1, fdr, p, method = 'LCD')

  e.values.results.saving[['LCD1']][[1]] <- e.values.results.LCD1
  
  # --TKSI(q=1)--
  
  subsample.list2 <- list()
  for (sub in 1:2) {
    indices <- seq(from = sub, to=n, by=2)
    subsample.list2[[sub]] <- list(X_1[indices,], y[indices])
  }
  
  e.values.results.LCD2 <- e.value.calculator(subsample.list2, fdr / 2, p, method = 'LCD')
  
  e.values.results.saving[['LCD2']][[1]] <- e.values.results.LCD2
  
  # --TKSI(q=2)--
  subsample.list3 <- list()
  for (sub in 1:3) {
    indices <- seq(from = sub, to=n, by=3)
    subsample.list3[[sub]] <- list(X_1[indices,], y[indices])
  }
  
  e.values.results.LCD3 <- e.value.calculator(subsample.list3, fdr / 3, p, method = 'LCD')
  
  e.values.results.saving[['LCD3']][[1]] <- e.values.results.LCD3
  
  
  
  # ModelX
  W <- knockoff_stats(X, X_1[,(p+1):(2*p)], y)
  
  t <- knockoff_threshold(W, fdr, 0) #0 for knockoff
  select_modelx <- which(W >= t)
  x_fdp <- c(x_fdp, fdr_compute(select_modelx, p, nonzero))
  x_power <- c(x_power, power_compute(select_modelx, nonzero))
  
  t <- knockoff_threshold(W, fdr, 1) #1 for knockoff+
  select_modelx <- which(W >= t)
  xp_fdp <- c(xp_fdp, fdr_compute(select_modelx, p, nonzero))
  xp_power <- c(xp_power, power_compute(select_modelx, nonzero))
  
  # --TSKI(q=0)--
  eBH.threshold <- eBH(e.values.results.saving[['LCD1']][[1]], 0.2)
  selected <- which(e.values.results.saving[['LCD1']][[1]] >= eBH.threshold)
  false.positive <- setdiff(selected, nonzero)
  FDP.LCD1 <- length(false.positive) / max(length(selected), 1)
  FDP.total.LCD1 <- c(FDP.total.LCD1, FDP.LCD1)
  overlap <- intersect(selected, nonzero)
  PP.LCD1 <- c(PP.LCD1, length(overlap) / length(nonzero))

  # --TSKI(q=1)--
  eBH.threshold <- eBH(e.values.results.saving[['LCD2']][[1]], 0.2)
  selected <- which(e.values.results.saving[['LCD2']][[1]] >= eBH.threshold)
  false.positive <- setdiff(selected, nonzero)
  FDP.LCD2 <- length(false.positive) / max(length(selected), 1)
  FDP.total.LCD2 <- c(FDP.total.LCD2, FDP.LCD2)
  overlap <- intersect(selected, nonzero)
  PP.LCD2 <- c(PP.LCD2, length(overlap) / length(nonzero))
  
  # --TSKI(q=2)--
  eBH.threshold <- eBH(e.values.results.saving[['LCD3']][[1]], 0.2)
  selected <- which(e.values.results.saving[['LCD3']][[1]] >= eBH.threshold)
  false.positive <- setdiff(selected, nonzero)
  FDP.LCD3 <- length(false.positive) / max(length(selected), 1)
  FDP.total.LCD3 <- c(FDP.total.LCD3, FDP.LCD3)
  overlap <- intersect(selected, nonzero)
  PP.LCD3 <- c(PP.LCD3, length(overlap) / length(nonzero))

  data.frame(
    Method = c("TSKI-q0", "TSKI-q1", "TSKI-q2", "MX", "MX+"),
    FDP = c(FDP.total.LCD1, FDP.total.LCD2, FDP.total.LCD3, x_fdp, xp_fdp),
    Power = c(PP.LCD1, PP.LCD2, PP.LCD3, x_power, xp_power)
  )
}
