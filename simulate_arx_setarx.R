#!/usr/bin/env Rscript
# Tables 1 and E.1. From the repository root, run:
# Rscript simulate_arx_setarx.R --models ARX,SETARX --n-grid 200,500,1000
# Set --rho-grid, --reps, --seed, --cores, --s-method, or --out-root as needed.
# The original competing methods use nominal FDR 0.20.
# Model-Xt main-paper RE-RUN: half-data A.2 (alpha0=alpha/2), and k=3-gapped.
# Version main-rerun-v2: triple-time Z ISEE, optional equicorrelated s.
# z_t is handled separately from the lagged response Y_{t-1}.
# Est.: joint ISEE precision -> Gaussian conditional distribution -> ASDP.
# Oracle: known ARX/SETARX transition laws and known Gaussian VAR distribution.
# 3G-Y is deliberately generated row by row from its past-only transition;
# joint cross-time exchangeability of these Y-lag pairs is NOT asserted.

rm(list = ls())
suppressPackageStartupMessages({
  library(glmnet)
  library(knockoff)
})

parse_args <- function(a) {
  ans <- list(); i <- 1L
  while (i <= length(a)) {
    if (!startsWith(a[i], '--') || i == length(a)) stop('Invalid argument: ', a[i])
    ans[[substring(a[i], 3L)]] <- a[i + 1L]
    i <- i + 2L
  }
  ans
}
args <- parse_args(commandArgs(trailingOnly = TRUE))
arg <- function(key, default) if (!is.null(args[[key]])) args[[key]] else default
split_num <- function(s) as.numeric(strsplit(as.character(s), ',', fixed = TRUE)[[1]])
MODELS <- toupper(strsplit(arg('models', 'ARX,SETARX'), ',', fixed = TRUE)[[1]])
N_GRID <- as.integer(split_num(arg('n-grid', '200,500,1000')))
RHO_GRID <- split_num(arg('rho-grid', '0.2,0.5,0.8'))
REPS <- as.integer(arg('reps', '100'))
CORES <- as.integer(arg('cores', '16'))
SEED <- as.integer(arg('seed', '2026'))
ALPHA <- as.numeric(arg('fdr', '0.2'))
S_METHOD <- tolower(arg('s-method','asdp'))
OUT_ROOT <- arg('out-root', file.path('results', paste0('arx_setarx_',S_METHOD)))
RESUME <- tolower(arg('resume', 'true')) %in% c('true','yes','1')
ASDP_BLOCK <- as.integer(arg('asdp-max-size', '250'))
ISEE_SHRINK <- as.numeric(arg('isee-shrink', '0.05'))
ISEE_FLOOR <- as.numeric(arg('isee-floor', '1e-5'))
if (!all(MODELS %in% c('ARX','SETARX'))) stop('Only ARX,SETARX')
if (any(N_GRID < 30) || any(abs(RHO_GRID) >= 1)) stop('Invalid T or rho')
if (REPS < 1 || CORES < 1 || SEED < 1) stop('Invalid reps, cores, or seed')
if (!isTRUE(ALPHA == 0.2)) stop('Tables 1 and E.1 use --fdr 0.2 for all methods')
ALPHA0 <- ALPHA / 2
if (!S_METHOD %in% c('asdp','equi')) stop('--s-method must be asdp or equi')
here::i_am("simulate_arx_setarx.R")
source("functions/isee_all.R")
source("functions/LCD_MDA.R")
source("functions/Modelxt_knockoff.R")
source("functions/original_competing_methods.R")
if (!exists('isee', mode='function')) stop('isee() was not loaded')

PZ <- 250L
P <- PZ + 1L
TRUE_INDEX <- seq_len(21L)
ACTIVE_Z <- 2:21
BETA <- c(rep(0.4, 20), rep(0, PZ - 20))
AR_COEF <- 0.30
THRESHOLD <- 0.70
RHO_SPACE <- 0.70
BURNIN <- 200L
METHODS <- c('MXt-A2-Est', 'MXt-A2-Oracle', 'MXt-3G-Est', 'TSKI-q0', 'TSKI-q1', 'TSKI-q2', 'MX', 'MX+')

sym <- function(A) (A + t(A)) / 2
spd <- function(A, floor_ratio=1e-9) {
  A <- sym(A); eg <- eigen(A, symmetric=TRUE)
  ref <- max(1, mean(abs(eg$values)))
  vv <- pmax(eg$values, floor_ratio * ref)
  sym(eg$vectors %*% (vv * t(eg$vectors)))
}
inv_spd <- function(A) chol2inv(chol(spd(A)))
pinv_psd <- function(A, tol=1e-9) {
  eg <- eigen(sym(A), symmetric=TRUE)
  cut <- max(eg$values,0) * tol
  vv <- ifelse(eg$values > cut, 1 / eg$values, 0)
  sym(eg$vectors %*% (vv * t(eg$vectors)))
}
root_psd <- function(A) {
  eg <- eigen(sym(A), symmetric=TRUE)
  eg$vectors %*% diag(sqrt(pmax(eg$values, 0)), length(eg$values))
}

# Both methods require 2*Sigma - diag(s) to be positive definite.
# 'equi' is the standard standardized equicorrelated formula, NOT a claim that
# it is numerically identical to the historical TSKI gknockoffX implementation.
make_knockoff_kernel <- function(Sigma) {
  Sigma <- spd(Sigma)
  d <- nrow(Sigma)
  if (S_METHOD == 'asdp') {
    s <- as.numeric(knockoff::create.solve_asdp(Sigma, max.size=min(ASDP_BLOCK,d)))
  } else {
    sd <- sqrt(diag(Sigma))
    Corr <- Sigma / outer(sd,sd)
    e_min <- min(eigen(sym(Corr),symmetric=TRUE,only.values=TRUE)$values)
    s <- pmax(0, min(1, 2*e_min))*diag(Sigma)
  }
  if (length(s) != d || any(!is.finite(s))) stop('Invalid ASDP output')
  s <- pmax(s, 0) * 0.999
  if (min(eigen(2 * Sigma - diag(s,d), symmetric=TRUE,only.values=TRUE)$values) < 1e-9) {
    lo <- 0; hi <- 1
    for (j in seq_len(35L)) {
      mid <- (lo + hi) / 2
      feasible <- min(eigen(2*Sigma-diag(mid*s,d), symmetric=TRUE,
                            only.values=TRUE)$values) >= 1e-9
      if (feasible) lo <- mid else hi <- mid
    }
    s <- s * lo * 0.999
  }
  Prec <- inv_spd(Sigma)
  M <- diag(d) - sweep(Prec, 1L, s, '*')
  V <- diag(2*s,d) - (s %o% s) * Prec
  V <- sym(V)
  ev <- eigen(V, symmetric=TRUE,only.values=TRUE)$values
  if (min(ev) < -1e-7) stop('Invalid Gaussian knockoff covariance')
  list(M=M, V=V, Vroot=root_psd(V), s=s, Sigma=Sigma)
}
sample_knockoff <- function(z, mu, K) {
  as.numeric(mu + K$M %*% (z-mu) + K$Vroot %*% rnorm(length(z)))
}

make_sigma_z <- function() {
  i <- seq_len(PZ)
  outer(i, i, function(a,b) RHO_SPACE^abs(a-b))
}
response_mean <- function(model, ylag, z) {
  b <- if (model=='ARX' || ylag > THRESHOLD) AR_COEF else -AR_COEF
  b*ylag + sum(z*BETA)
}
simulate_dgp <- function(N,rho,model,seed) {
  set.seed(seed)
  total <- BURNIN + N + 2L
  Sig <- make_sigma_z()
  E <- matrix(rnorm(total*PZ), total, PZ) %*% chol(Sig)
  Z <- matrix(0,total,PZ)
  Z[1,] <- E[1,]
  for (i in 2:total) Z[i,] <- rho*Z[i-1,] + sqrt(1-rho^2)*E[i,]
  Y <- numeric(total)
  Y[1] <- rnorm(1)
  for (i in 2:total) Y[i] <- response_mean(model,Y[i-1],Z[i,]) + rnorm(1)
  idx <- function(t) BURNIN + t
  list(Z=Z,Y=Y,idx=idx)
}
z_at <- function(dat,t) as.numeric(dat$Z[dat$idx(t),])
y_at <- function(dat,t) as.numeric(dat$Y[dat$idx(t)])

get_omega <- function(X) {
  X <- as.matrix(X)
  X <- scale(X, center=TRUE, scale=FALSE)
  fit <- isee(X,'log',5,0,0)
  O <- if (!is.null(fit$Omega.isee)) fit$Omega.isee else fit$Omega.is
  if (is.null(O) || !identical(dim(O),c(ncol(X),ncol(X)))) stop('Invalid ISEE matrix')
  O <- sym(as.matrix(O))
  if (any(!is.finite(O))) stop('Non-finite ISEE precision')
  O <- (1-ISEE_SHRINK)*O + ISEE_SHRINK*diag(diag(O),nrow(O))
  spd(O, ISEE_FLOOR)
}

# The estimated Z law starts from the requested THREE-TIME joint precision:
#   U_s = (Z_{s-1}, Z_s, Z_{s+1}), dimension 3*PZ = 750.
# ISEE is applied to U (not to residuals / not to the 500-dimensional pair).
# Invert the estimated joint precision to obtain covariance blocks and project
# their lag-0/lag-1 moments onto one coherent stationary Gaussian VAR(1).
# This Markov projection is important for k=3, whose second conditional depends
# on the first generated knockoff. Both A.2 and 3G use this SAME fitted VAR law.
fit_z_var <- function(dat,N) {
  ids <- seq_len(N)
  Zprev <- dat$Z[dat$idx(ids-1L),,drop=FALSE]
  Zcurr <- dat$Z[dat$idx(ids),,drop=FALSE]
  Znext <- dat$Z[dat$idx(ids+1L),,drop=FALSE]
  U <- cbind(Zprev,Zcurr,Znext)
  mu <- (colMeans(Zprev) + colMeans(Zcurr) + colMeans(Znext))/3
  O <- get_omega(U)                  # 750 x 750 joint precision
  S <- inv_spd(O)                    # joint covariance via precision
  i0 <- seq_len(PZ); i1 <- PZ+i0; i2 <- 2L*PZ+i0
  S0 <- spd((S[i0,i0] + S[i1,i1] + S[i2,i2])/3)
  C1 <- (S[i1,i0] + S[i2,i1])/2
  A <- C1 %*% inv_spd(S0)
  # Ensure the projection defines a valid stable VAR(1), preserving the
  # estimated innovation covariance Q = S0 - A S0 A'.
  R <- A %*% S0 %*% t(A)
  S0inv_sqrt <- { ee <- eigen(S0,symmetric=TRUE);
    ee$vectors %*% (1/sqrt(ee$values) * t(ee$vectors)) }
  contraction <- sqrt(max(0, eigen(sym(S0inv_sqrt%*%R%*%S0inv_sqrt),
                                    symmetric=TRUE,only.values=TRUE)$values))
  if (!is.finite(contraction)) stop('Invalid estimated VAR contraction')
  if (contraction > 0.98) A <- (0.98/contraction)*A
  Q <- spd(S0 - A%*%S0%*%t(A))
  c0 <- as.numeric(mu - A%*%mu)
  list(A=A,Q=Q,intercept=c0, z_center=mu,
       joint_dim=ncol(U), contraction=contraction)
}
true_z_var <- function(rho) {
  list(A=diag(rho,PZ),Q=(1-rho^2)*make_sigma_z(),
       intercept=rep(0,PZ), z_center=rep(0,PZ))
}

# Conditional Y_s | Y_{s-1}, Z_s from joint precision for V=(Y_s,Y_{s-1},Z_s).
fit_y_model <- function(dat,N,model) {
  Yn <- vapply(seq_len(N),function(s)y_at(dat,s),0.0)
  Yp <- vapply(seq_len(N),function(s)y_at(dat,s-1L),0.0)
  Zn <- dat$Z[dat$idx(seq_len(N)),,drop=FALSE]
  group <- if (model=='ARX') rep(1L,N) else ifelse(Yp>THRESHOLD,2L,1L)
  out <- list()
  for (g in sort(unique(group))) {
    ids <- which(group==g)
    if (length(ids)<25L) stop('Too few observations in SETARX regime ',g)
    J <- cbind(Yn[ids],Yp[ids],Zn[ids,,drop=FALSE])
    cent <- colMeans(J)
    O <- get_omega(J)
    yprec <- O[1,1]
    out[[as.character(g)]] <- list(center=cent,coef=-O[1,-1]/yprec,
                                    sd=sqrt(1/yprec))
  }
  list(model=model,groups=out)
}
cond_y <- function(model,dat,t,fit=NULL) {
  s <- t-1L
  if (is.null(fit)) return(c(mu=response_mean(model,y_at(dat,s-1L),z_at(dat,s)),sd=1))
  yprev <- y_at(dat,s-1L)
  g <- if (model=='ARX' || yprev <= THRESHOLD) '1' else '2'
  ff <- fit$groups[[g]]
  if (is.null(ff)) stop('Y conditional regime absent: ',g)
  cond <- c(yprev,z_at(dat,s))
  c(mu=ff$center[1] + sum(ff$coef*(cond-ff$center[-1])),sd=ff$sd)
}

# Construct Gaussian bridge and sequential second-row conditionals.
prepare_z <- function(fit, include_k3=TRUE) {
  A <- fit$A; Qinv <- inv_spd(fit$Q)
  H <- spd(Qinv + t(A)%*%Qinv%*%A)
  Gamma <- inv_spd(H)
  L <- Gamma%*%Qinv%*%A
  R <- Gamma%*%t(A)%*%Qinv
  K1 <- make_knockoff_kernel(Gamma)
  ans <- list(K1=K1,L=L,R=R,intercept=fit$intercept,
              a0=as.numeric(Gamma%*%(Qinv-t(A)%*%Qinv)%*%fit$intercept),
              A=A,Qinv=Qinv)
  if (include_k3) {
    D <- (diag(PZ)-K1$M) %*% R
    C <- (diag(PZ)-K1$M) %*% L
    V1inv <- pinv_psd(K1$V)
    H2 <- spd(H + t(D)%*%V1inv%*%D)
    Gamma2 <- inv_spd(H2)
    K2 <- make_knockoff_kernel(Gamma2)
    ans$D <- D; ans$C <- C; ans$V1inv <- V1inv
    ans$Gamma2 <- Gamma2; ans$K2 <- K2
  }
  ans
}
bridge_mean <- function(zprev,znext,prep) {
  as.numeric(prep$a0 + prep$L%*%zprev + prep$R%*%znext)
}
make_z_a2 <- function(dat,N,prep) {
  Zk <- matrix(NA_real_,N,PZ)
  for (t in seq_len(N)) {
    mu <- bridge_mean(z_at(dat,t-1L),z_at(dat,t+1L),prep)
    Zk[t,] <- sample_knockoff(z_at(dat,t),mu,prep$K1)
  }
  Zk
}
make_z_k3 <- function(dat,N,prep) {
  Zk <- matrix(NA_real_,N,PZ)
  for (t0 in seq.int(0L,N-1L,by=3L)) {
    t1 <- t0+1L; t2 <- t0+2L; t3 <- t0+3L
    z0 <- z_at(dat,t0); z1 <- z_at(dat,t1)
    mu1 <- bridge_mean(z0,z_at(dat,t2),prep)
    z1k <- sample_knockoff(z1,mu1,prep$K1)
    Zk[t1,] <- z1k
    if (t2<=N) {
      z2 <- z_at(dat,t2); z3 <- z_at(dat,t3)
      # z1k | z1,z0,z2 was generated as N(M z1 + C z0 + D z2 + c, V1)
      cst <- as.numeric((diag(PZ)-prep$K1$M)%*%prep$a0)
      rhs <- prep$Qinv%*%(prep$A%*%z1+prep$intercept) +
        t(prep$A)%*%prep$Qinv%*%(z3-prep$intercept) +
        t(prep$D)%*%prep$V1inv%*%
          (z1k - as.numeric(prep$K1$M%*%z1+prep$C%*%z0+cst))
      mu2 <- as.numeric(prep$Gamma2%*%rhs)
      Zk[t2,] <- sample_knockoff(z2,mu2,prep$K2)
    }
  }
  Zk
}

make_y_knockoffs <- function(dat,N,model,fit,method) {
  times <- if (method=='A2') seq_len(N) else which(seq_len(N)%%3L != 0L)
  Yk <- rep(NA_real_,N)
  for (t in times) {
    par <- cond_y(model,dat,t,fit)
    Yk[t] <- rnorm(1,mean=par['mu'],sd=par['sd'])
  }
  Yk
}
make_design <- function(dat,N,model,yfit,zprep,method,seed) {
  set.seed(seed)
  Zk <- if (method=='A2') make_z_a2(dat,N,zprep) else make_z_k3(dat,N,zprep)
  Yk <- make_y_knockoffs(dat,N,model,yfit,method)
  times <- if (method=='A2') seq_len(N) else which(seq_len(N)%%3L != 0L)
  X <- cbind(vapply(times,function(t)y_at(dat,t-1L),0.0),
             dat$Z[dat$idx(times),,drop=FALSE])
  Xk <- cbind(Yk[times],Zk[times,,drop=FALSE])
  yy <- vapply(times,function(t)y_at(dat,t),0.0)
  colnames(X) <- colnames(Xk) <- c('Ylag',paste0('Z',seq_len(PZ)))
  list(X=X,Xk=Xk,y=yy,times=times)
}
lcd <- function(X,Xk,y,seed) {
  set.seed(seed)
  fit <- glmnet::cv.glmnet(cbind(X,Xk),y,alpha=1,family='gaussian',
                           nfolds=min(10L,nrow(X)-1L),parallel=FALSE,
                           standardize=TRUE,intercept=TRUE)
  b <- as.numeric(stats::coef(fit,s='lambda.min'))[-1L]
  abs(b[seq_len(P)]) - abs(b[P+seq_len(P)])
}
threshold <- function(W,alpha=ALPHA) {
  vals <- sort(unique(abs(W[abs(W)>1e-12])))
  for (t in vals) if ((1+sum(W<=-t))/max(1,sum(W>=t)) <= alpha) return(t)
  Inf
}
select_k3 <- function(W) {
  th <- threshold(W)
  if (is.infinite(th)) integer(0) else which(W>=th)
}
# A.2: record inner-threshold diagnostics alongside the final selection.
# Null W signs, positive-signal signs and the finite/Inf thresholds help distinguish
# generator weakness from conservativeness of the final e-BH aggregation.
select_a2 <- function(d,seed) {
  es <- matrix(0,P,2L)
  inner <- data.frame(group=c('odd','even'),n=0L,positiveW=0L,
                      activePositiveW=0L,negativeW=0L,
                      threshold=Inf,innerSelected=0L)
  for (g in seq_len(2L)) {
    times <- if (g==1L) which(d$times%%2L==1L) else which(d$times%%2L==0L)
    W <- lcd(d$X[times,,drop=FALSE],d$Xk[times,,drop=FALSE],d$y[times],seed+g)
    # A.2 inner Knockoff+ uses alpha0=alpha/2, final e-BH uses alpha.
    th <- threshold(W,alpha=ALPHA0)
    inner$n[g] <- length(times)
    inner$positiveW[g] <- sum(W>1e-12)
    inner$activePositiveW[g] <- sum(W[TRUE_INDEX]>1e-12)
    inner$negativeW[g] <- sum(W< -1e-12)
    inner$threshold[g] <- th
    if (is.finite(th)) {
      es[,g] <- P*as.numeric(W>=th)/(1+sum(W<=-th))
      inner$innerSelected[g] <- sum(W>=th)
    }
  }
  ev <- rowMeans(es)
  ord <- order(ev,decreasing=TRUE)
  passing <- which(ev[ord] >= P/(ALPHA*seq_len(P)))
  chosen <- if (!length(passing)) integer(0) else sort(ord[seq_len(max(passing))])
  list(selected=chosen,info=inner,n_nonzero_e=sum(ev>0))
}
metrics <- function(selected) {
  c(FDP=length(setdiff(selected,TRUE_INDEX))/max(1L,length(selected)),
    Power=length(intersect(selected,TRUE_INDEX))/length(TRUE_INDEX),
    Power_Y=as.integer(1L %in% selected),
    Power_Z=length(intersect(selected,ACTIVE_Z))/length(ACTIVE_Z),
    NSelected=length(selected))
}
setting_seed <- function(model,N,rho,rid) {
  m <- if (model=='ARX') 1L else 2L
  as.integer(SEED + m*10000000L + N*1000L + round(rho*1000)*10L + rid)
}

one_rep <- function(rid,model,N,rho,oracle_z) {
  seed <- setting_seed(model,N,rho,rid)
  tm <- proc.time()[3]
  dat <- simulate_dgp(N,rho,model,seed)
  zfit <- fit_z_var(dat,N)
  yfit <- fit_y_model(dat,N,model)
  est_z <- prepare_z(zfit,include_k3=TRUE)
  rows <- list(); kk <- 1L
  for (mode in c('Est','Oracle')) {
    zprep <- if (mode=='Est') est_z else oracle_z
    yf <- if (mode=='Est') yfit else NULL
    for (construction in if (mode == 'Est') c('A2', '3G') else 'A2') {
      method <- paste0('MXt-',construction,'-',mode)
      ds <- make_design(dat,N,model,yf,zprep,construction,
                        seed + if (mode=='Est') 200000L else 300000L)
      if (construction=='A2') {
        sel <- select_a2(ds,seed+400000L)
        selected <- sel$selected
        inner <- sel$info
        nn_e <- sel$n_nonzero_e
      } else {
        selected <- select_k3(lcd(ds$X,ds$Xk,ds$y,seed+500000L))
        inner <- NULL
        nn_e <- NA_integer_
      }
      mm <- metrics(selected)
      sr1 <- mean(zprep$K1$s/diag(zprep$K1$Sigma))
      sr2 <- mean(zprep$K2$s/diag(zprep$K2$Sigma))
      rows[[kk]] <- data.frame(rep=rid,model=model,T=N,rho=rho,
           Method=method,FDP=unname(mm['FDP']),Power=unname(mm['Power']),
           Power_Y=unname(mm['Power_Y']),Power_Z=unname(mm['Power_Z']),
           NSelected=unname(mm['NSelected']),
           NRows=nrow(ds$X),SMethod=S_METHOD,Alpha0=ALPHA0,
           Sratio1=sr1,Sratio2=sr2,
           InnerN1=if(is.null(inner)) NA_integer_ else inner$innerSelected[1],
           InnerN2=if(is.null(inner)) NA_integer_ else inner$innerSelected[2],
           ActiveWpos1=if(is.null(inner)) NA_integer_ else inner$activePositiveW[1],
           ActiveWpos2=if(is.null(inner)) NA_integer_ else inner$activePositiveW[2],
           NegativeW1=if(is.null(inner)) NA_integer_ else inner$negativeW[1],
           NegativeW2=if(is.null(inner)) NA_integer_ else inner$negativeW[2],
           NonzeroE=nn_e,
           RuntimeSec=proc.time()[3]-tm,
           stringsAsFactors=FALSE)
      kk <- kk + 1L
    }
  }
  modelxt <- do.call(rbind, rows)
  competing <- original_competing_methods(N, rho, model, seed + 600000L)
  baseline <- modelxt[rep(NA_integer_, nrow(competing)), , drop = FALSE]
  baseline$rep <- rid
  baseline$model <- model
  baseline$T <- N
  baseline$rho <- rho
  baseline$Method <- competing$Method
  baseline$FDP <- competing$FDP
  baseline$Power <- competing$Power
  rbind(modelxt, baseline)
}
write_atomic <- function(x,path) {
  tmp <- paste0(path,'.',Sys.getpid(),'.tmp')
  write.csv(x,tmp,row.names=FALSE)
  if (!file.rename(tmp,path)) {
    file.copy(tmp,path,overwrite=TRUE)
    unlink(tmp)
  }
}
summarize_results <- function(raw) {
  if (is.null(raw)||!nrow(raw)) return(data.frame())
  ans <- lapply(split(raw,raw$Method),function(x) {
    data.frame(model=x$model[1],T=x$T[1],rho=x$rho[1],Method=x$Method[1],
      Reps=length(unique(x$rep)),FDR=mean(x$FDP),SD_FDR=sd(x$FDP),
      Power=mean(x$Power),SD_Power=sd(x$Power),
      Power_Y=mean(x$Power_Y),Power_Z=mean(x$Power_Z),
      MeanSelected=mean(x$NSelected),SMethod=x$SMethod[1],Alpha0=x$Alpha0[1],
      MeanSratio1=mean(x$Sratio1),MeanSratio2=mean(x$Sratio2),
      InnerN1=if(all(is.na(x$InnerN1))) NA_real_ else mean(x$InnerN1,na.rm=TRUE),
      InnerN2=if(all(is.na(x$InnerN2))) NA_real_ else mean(x$InnerN2,na.rm=TRUE),
      NonzeroE=if(all(is.na(x$NonzeroE))) NA_real_ else mean(x$NonzeroE,na.rm=TRUE),
      stringsAsFactors=FALSE)
  })
  do.call(rbind,ans)
}
run_setting <- function(model,N,rho) {
  key <- sprintf('%s_T%d_rho%s',model,N,gsub('\\.','p',format(rho,trim=TRUE)))
  folder <- file.path(OUT_ROOT,key)
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  checkpoint <- file.path(folder,'raw_checkpoint.csv')
  config_file <- file.path(folder,'config.txt')
  config <- c('version=replication-v1; A.2 alpha0=alpha/2; k3 alpha; original competing methods',
      'algorithm=main A.2 and k=3; Y,Z separately',
      paste0('model=',model),paste0('T=',N),paste0('rho=',rho),
      paste0('seed=',SEED),paste0('alpha=',ALPHA),paste0('alpha0=',ALPHA0),
      paste0('s_method=',S_METHOD),
      paste0('asdp_max_size=',ASDP_BLOCK),
      paste0('isee_shrink=',ISEE_SHRINK),paste0('isee_floor=',ISEE_FLOOR),
      'est_z=ISEE 750-dimensional joint (Zprev,Zcurr,Znext) precision + Markov projection',
      'est_y=ISEE of joint (Ycurr,Yprev,Zcurr) precision; regime-specific SETARX',
      'k3_ylag=rowwise past-only resampling; joint time swap unproven')
  if (file.exists(config_file) && RESUME && !identical(readLines(config_file),config)) {
    stop('Existing checkpoint has different configuration: ',folder)
  }
  writeLines(config,config_file)
  raw <- if (RESUME && file.exists(checkpoint)) read.csv(checkpoint) else NULL
  if (!is.null(raw)) {
    if (!all(c('rep','Method','FDP','Power')%in%names(raw))) stop('Bad checkpoint')
    rep_counts <- table(raw$rep)
    ids <- as.integer(names(rep_counts)[rep_counts == length(METHODS)])
    complete_ids <- ids[vapply(ids,function(id) {
      block <- raw[raw$rep==id,,drop=FALSE]
      identical(sort(as.character(block$Method)),sort(METHODS)) &&
        all(is.finite(as.matrix(block[,c('FDP','Power')])))
    },FALSE)]
    complete_ids <- intersect(complete_ids, seq_len(REPS))
    raw <- raw[raw$rep %in% complete_ids,,drop=FALSE]
  } else complete_ids <- integer(0)
  remaining <- setdiff(seq_len(REPS),complete_ids)
  cat(sprintf('%s: %d/%d done; %d remaining\n',key,length(complete_ids),REPS,length(remaining)))
  flush.console()
  if (length(remaining)) {
    oracle <- prepare_z(true_z_var(rho),include_k3=TRUE)
    batches <- split(remaining,ceiling(seq_along(remaining)/CORES))
    for (bb in seq_along(batches)) {
      ids <- batches[[bb]]
      worker <- function(id) tryCatch(one_rep(id,model,N,rho,oracle),
                                      error=function(e) list(error=conditionMessage(e),rep=id))
      results <- if (.Platform$OS.type=='unix' && CORES>1L && length(ids)>1) {
        parallel::mclapply(ids,worker,mc.cores=min(CORES,length(ids)),mc.preschedule=FALSE)
      } else lapply(ids,worker)
      failures <- vapply(results,function(z) is.list(z)&&!is.data.frame(z)&&!is.null(z$error),FALSE)
      if (any(failures)) {
        msg <- paste(vapply(results[failures],function(z)
          sprintf('rep %d: %s',z$rep,z$error),''),collapse='; ')
        warning(key,' failed: ',msg)
      }
      ok <- results[!failures]
      if (length(ok)) {
        new <- do.call(rbind,ok)
        raw <- if (is.null(raw)) new else rbind(raw,new)
        raw <- raw[order(raw$rep,match(raw$Method,METHODS)),,drop=FALSE]
        write_atomic(raw,checkpoint)
        write_atomic(summarize_results(raw),file.path(folder,'summary.csv'))
      }
      cat(sprintf('%s batch %d/%d: %d saved replications\n',key,bb,length(batches),
                  if (is.null(raw)) 0 else length(unique(raw$rep))))
      flush.console()
    }
  }
  if (!is.null(raw)) write_atomic(summarize_results(raw),file.path(folder,'summary.csv'))
  done <- if(is.null(raw)) 0L else length(unique(raw$rep))
  if (done < REPS) stop('Incomplete setting ',key,': ',done,'/',REPS,
                        ' successful replications. Rerun with --resume true.')
  writeLines(c(sprintf('Complete: %s',key),sprintf('Reps=%d',REPS),
               sprintf('SMethod=%s',S_METHOD),sprintf('Alpha0=%.6g',ALPHA0)),
             file.path(folder,'completed.ok'))
  file.path(folder, 'summary.csv')
}

dir.create(OUT_ROOT,recursive=TRUE,showWarnings=FALSE)
settings <- expand.grid(model = MODELS, T = N_GRID, rho = RHO_GRID, stringsAsFactors = FALSE)
summary_files <- mapply(run_setting, settings$model, settings$T, settings$rho, USE.NAMES = FALSE)
summary <- do.call(rbind, lapply(summary_files, read.csv))
summary <- summary[order(summary$model, summary$rho, summary$T, match(summary$Method, METHODS)), ]
for (model_name in MODELS) {
  write.csv(subset(summary, model == model_name), file.path(OUT_ROOT, paste0("table_", model_name, ".csv")), row.names = FALSE)
}
writeLines(c('All requested settings complete.',
  sprintf('Settings=%d',length(MODELS)*length(N_GRID)*length(RHO_GRID)),
  sprintf('Reps=%d',REPS),sprintf('SMethod=%s',S_METHOD)),
  file.path(OUT_ROOT,'ALL_COMPLETE.ok'))
cat('Finished all requested settings.\n')
