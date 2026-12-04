#!/usr/bin/env Rscript
# Table E.7. Rscript simulate_third_order_markov.R --reps 100 --seed 2026
# Other options: --n-grid, --rho-grid, --cores, --fdr, --estimator, --out-root.
# AR(3), p=200. Pooled Bundle, local Approx and 3G-direct,
# marginal TSKI. All use standardized equicorrelated Gaussian knockoffs.
for(v in c('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS')) do.call(Sys.setenv,setNames(list('1'),v))
suppressPackageStartupMessages({library(MASS); library(Matrix); library(glmnet); library(knockoff); library(parallel)})
parse_args <- function(a) {
  if (length(a) %% 2L) stop('Arguments must be --key value pairs')
  out <- list(); if (length(a)) for (i in seq(1L,length(a),by=2L)) {
    if (!startsWith(a[i],'--')) stop('Invalid option: ',a[i]); k <- substring(a[i],3L)
    if (!is.null(out[[k]])) stop('Repeated option: ',k); out[[k]] <- a[i+1L]
  }; out
}
a <- parse_args(commandArgs(TRUE))
allowed <- c('n-grid','rho-grid','reps','cores','seed','out-root','estimator','fdr','iseefloor','kernel-test')
if(length(setdiff(names(a),allowed)))stop('Unknown options: ',paste(setdiff(names(a),allowed),collapse=', '))
arg <- function(k,d) if(is.null(a[[k]]))d else a[[k]]
grid <- function(k,d) unique(as.numeric(strsplit(arg(k,d),',',fixed=TRUE)[[1L]]))
N_RAW <- grid('n-grid','200,500,1000'); if(any(!is.finite(N_RAW))||any(N_RAW!=floor(N_RAW)))stop('Invalid n-grid'); N_GRID <- as.integer(N_RAW); RHO_GRID <- grid('rho-grid','0.2,0.5,0.8')
REPS <- as.integer(arg('reps','100')); CORES <- as.integer(arg('cores','16')); SEED <- as.integer(arg('seed','2026'))
ALPHA <- as.numeric(arg('fdr','0.2')); FLOOR <- as.numeric(arg('iseefloor','1e-5'))
ESTIMATOR <- arg('estimator','joint-isee')
OUT <- arg('out-root','results/third_order_markov'); P <- 200L; Q <- 3L; ACTIVE <- 1:20; BETA <- c(rep(.4,20),rep(0,P-20L)); SPACE <- .7
WEIGHTS <- c(.45,.25,.20)
METHODS <- c('MXt-Bundle-Est','MXt-Approx-Est','MXt-3G-direct-Est','TSKI-q0','TSKI-q1')
if(any(!is.finite(c(N_GRID,RHO_GRID,REPS,CORES,SEED,ALPHA,FLOOR)))||any(N_GRID<60L)||any(RHO_GRID<=0|RHO_GRID>=1)||REPS<1||CORES<1||SEED<1||ALPHA<=0||ALPHA>=1||FLOOR<=0)stop('Invalid options')
if(!ESTIMATOR %in% c('joint-isee','structured-isee'))stop('Invalid estimator')
sym <- function(A) (A+t(A))/2
spd <- function(A, floor=FLOOR) {
  A <- sym(as.matrix(A)); if(any(!is.finite(A)))stop('Nonfinite matrix')
  e <- eigen(A,symmetric=TRUE); v <- pmax(e$values,floor*max(1e-12,mean(abs(e$values))))
  sym(tcrossprod(sweep(e$vectors,2L,sqrt(v),'*')))
}
# ISEE helpers are sourced after the standalone kernel check, so the latter
# can run even without the original project's helper files.
fit_precision <- function(X, marginal=FALSE) {
  z <- isee(as.matrix(X),'log',5,0,0)
  O <- if(marginal && !is.null(z$Omega.is)) z$Omega.is else if(!is.null(z$Omega.isee))z$Omega.isee else z$Omega.is
  O <- as.matrix(O); if(!all(dim(O)==c(ncol(X),ncol(X)))||any(!is.finite(O)))stop('Bad ISEE precision')
  O
}
true_a <- function(rho)rho*WEIGHTS
spatial_cov <- SPACE^abs(outer(seq_len(P),seq_len(P),'-')); spatial_chol <- chol(spatial_cov)
acf_ar <- function(a,L)as.numeric(stats::ARMAacf(ar=a,lag.max=max(L-1L,length(a))))[seq_len(L)]
make_data <- function(N,rho) {
  ar <- true_a(rho); r <- acf_ar(ar,Q+1L); iv <- 1-sum(ar*r[-1L]); if(iv<=0)stop('Nonpositive innovation variance')
  # Stationary initial Q covariate rows; right context includes padding
  # to finish a partial final bundle. No response is used beyond N.
  pad <- (Q-N%%Q)%%Q; n <- N+2L*Q+pad; path <- matrix(0,n,P)
  path[seq_len(Q),] <- t(chol(toeplitz(r[seq_len(Q)])))%*%matrix(rnorm(Q*P),Q,P)%*%spatial_chol
  E <- sqrt(iv)*matrix(rnorm((n-Q)*P),n-Q,P)%*%spatial_chol
  for(t in (Q+1L):n)path[t,] <- as.numeric(ar%*%path[t-seq_len(Q),,drop=FALSE])+E[t-Q,]
  X <- path[Q+seq_len(N),,drop=FALSE]; y <- as.numeric(X%*%BETA+rnorm(N))
  list(X=X,path=path,y=y,a=ar,innovation_scale=iv)
}
fit_ar <- function(X) {
  X <- sweep(X,2L,colMeans(X),'-'); n <- nrow(X)
  g <- vapply(0:Q,function(h)sum(X[(h+1L):n,,drop=FALSE]*X[seq_len(n-h),,drop=FALSE])/n,numeric(1))
  if(g[1]<=0)stop('Zero pooled variance')
  a <- as.numeric(solve(toeplitz(g[seq_len(Q)])+diag(g[1]*1e-8,Q),g[2:(Q+1L)]))
  for(i in 1:100) {if(all(Mod(polyroot(c(1,-a)))>1.001))break; a <- .95*a}
  if(any(Mod(polyroot(c(1,-a)))<=1.001))stop('Could not stabilize estimated AR')
  a
}
window_matrix <- function(X,L) {
  n <- nrow(X); i <- seq_len(n-L+1L)
  do.call(cbind,lapply(0:(L-1L),function(h)X[i+h,,drop=FALSE]))
}
# Compute conditional blocks from a joint precision. For the separable model
# these formulas use small temporal blocks, avoiding a 1800 x 1800 inversion.
structured_law <- function(ar,Omega_sp,center,L,I) {
  Otime <- chol2inv(chol(toeplitz(acf_ar(ar,L)))); J <- setdiff(seq_len(L),I)
  Vtime <- chol2inv(chol(Otime[I,I,drop=FALSE])); Btime <- -Vtime%*%Otime[I,J,drop=FALSE]
  Vsp <- chol2inv(chol(Omega_sp)); V <- kronecker(Vtime,Vsp)
  list(Sigma=sym(V),B=kronecker(Btime,diag(P)),muI=rep(center,length(I)),muJ=rep(center,length(J)),I=I,J=J)
}
joint_law <- function(X,L,I,keep=seq_len(L)) {
  # Default unstructured ISEE: estimate full joint precision of
  # consecutive windows, without using population parameters. 'keep' permits
  # marginalization of unconditioned times (needed for adjacent/past contexts).
  U <- window_matrix(X,L); centers <- colMeans(U); O <- spd(fit_precision(sweep(U,2L,centers,'-')))
  ix <- function(v) as.integer(unlist(lapply(v,function(j)(j-1L)*P+seq_len(P)),use.names=FALSE))
  J <- setdiff(keep,I); ii <- ix(I); jj <- ix(J); dd <- ix(setdiff(seq_len(L),keep)); kk <- c(ii,jj)
  O2 <- O[kk,kk,drop=FALSE]
  if(length(dd))O2 <- sym(O2-O[kk,dd,drop=FALSE]%*%solve(O[dd,dd,drop=FALSE],O[dd,kk,drop=FALSE]))
  d <- length(ii); Oii <- sym(O2[seq_len(d),seq_len(d),drop=FALSE]); V <- chol2inv(chol(Oii))
  list(Sigma=V,B=-V%*%O2[seq_len(d),d+seq_along(jj),drop=FALSE],muI=centers[ii],muJ=centers[jj],I=I,J=J)
}
# Standardized Equi: D = s * diag(Sigma), s = .999 min(1,2 lambda_min(C)).
# No ASDP or optimizer fallback. Cholesky validates PSD with strict margin.
make_kernel <- function(Sigma) {
  Sigma <- sym(Sigma); d <- nrow(Sigma); O <- chol2inv(chol(Sigma)); sd <- sqrt(diag(Sigma))
  C <- sym(Sigma/outer(sd,sd)); ratio <- .999*min(1,2*min(eigen(C,symmetric=TRUE,only.values=TRUE)$values))
  if(!is.finite(ratio)||ratio<=0)stop('Invalid Equi ratio')
  s <- ratio*diag(Sigma); invisible(chol(sym(2*Sigma-diag(s,d))))
  V <- sym(diag(2*s,d)-O*outer(s,s)); root <- chol(V)
  list(O=O,s=s,root=root,ratio=ratio,noise=V)
}
# Row-wise Gaussian draws; root is upper Cholesky (root^T root = noise).
knock <- function(X,mu,K) X-sweep((X-mu)%*%K$O,2L,K$s,'*')+matrix(rnorm(length(X)),nrow(X),ncol(X))%*%K$root
mu_law <- function(C,law)sweep(sweep(C,2L,law$muJ,'-')%*%t(law$B),2L,law$muI,'+')
draw_knockoffs <- function(X,C,law,K)knock(X,mu_law(C,law),K)
block <- function(path,starts,h)do.call(cbind,lapply(0:(h-1L),function(i)path[starts+i,,drop=FALSE]))
unblock <- function(X,h) {
  n <- nrow(X); out <- matrix(NA_real_,n*h,P)
  for(i in seq_len(h))out[seq.int(i,n*h,by=h),] <- X[,(i-1L)*P+seq_len(P),drop=FALSE]
  out
}
bridge_draw <- function(path,starts,h,law,K) {
  X <- block(path,starts,h); C <- cbind(block(path,starts-h,h),block(path,starts+h,h))
  draw_knockoffs(X,C,law,K)
}
# A coherent stationary Gaussian local working law for sequential 3G.
# If Omega = V^{-1}, the cross precision must satisfy
# -Omega B_R = (-Omega B_L)^T. Project estimated left/right coefficients
# to this constraint, and enforce positive definiteness of the two-block
# conditional precision. This defines a local working law, not the true AR(3) law.
seq_kernel <- function(law,K1=make_kernel(law$Sigma)) {
  V <- sym(law$Sigma); d <- nrow(V); O <- K1$O; L <- chol(O)
  BL0 <- law$B[,seq_len(d),drop=FALSE]; BR0 <- law$B[,d+seq_len(d),drop=FALSE]
  J1 <- -O%*%BR0; J2 <- -t(O%*%BL0); J <- (J1+J2)/2
  mismatch <- max(abs(J1-J2))/max(1,max(abs(J)))
  Linv <- backsolve(L,diag(d)); W <- t(Linv)%*%J%*%Linv
  # Largest singular value must be < 1 for [[O,J],[J^T,O]] > 0.
  # Use symmetric eigenvalue of W^T W, avoiding a full SVD.
  normW <- sqrt(max(0,max(eigen(crossprod(W),symmetric=TRUE,only.values=TRUE)$values)))
  scale <- if(normW>=.999) .999/normW else 1
  J <- scale*J; BL <- -V%*%t(J); BR <- -V%*%J
  M <- diag(d)-sweep(O,1L,K1$s,'*')
  C <- (diag(d)-M)%*%BL; D <- (diag(d)-M)%*%BR
  # x2 | x1,right in the working model has covariance V. The first
  # knockoff supplies a Gaussian linear observation of x2 with noise N.
  Ninv <- chol2inv(K1$root)
  V2 <- chol2inv(chol(sym(O+crossprod(D,Ninv%*%D))))
  G <- V2%*%t(D)%*%Ninv
  err <- max(abs((diag(d)-G%*%D)%*%BL-G%*%M-G))
  if(err>1e-6*max(1,max(abs(G)),max(abs(BL))))stop('Second conditional mean is not swap invariant: ',err)
  K2 <- make_kernel(V2)
  list(BL=BL,BR=BR,M=M,C=C,D=D,G=G,K1=K1,K2=K2,center=law$muI,
       projection_mismatch=mismatch,projection_scale=scale,swap_error=err)
}
seq_draw <- function(path,starts,h,K) {
  get <- function(off)sweep(block(path,starts+off,h),2L,K$center,'-')
  left <- get(-h); x1 <- get(0L); x2 <- get(h); right <- get(2L*h)
  mu1 <- left%*%t(K$BL)+x2%*%t(K$BR); k1 <- knock(x1,mu1,K$K1)
  mu0 <- x1%*%t(K$BL)+right%*%t(K$BR)
  mu2 <- mu0+(k1-x1%*%t(K$M)-left%*%t(K$C)-mu0%*%t(K$D))%*%t(K$G)
  k2 <- knock(x2,mu2,K$K2)
  cbind(sweep(k1,2L,K$center,'+'),sweep(k2,2L,K$center,'+'))
}
make_bundle <- function(dat,law,K,h) {
  N <- nrow(dat$X); start <- seq.int(1L,N,by=h)
  Xk <- unblock(bridge_draw(dat$path,start+Q,h,law,K),h)
  list(Xk=Xk[seq_len(N),,drop=FALSE],group=((seq_len(N)-1L)%/%h)%%2L)
}
make_gapped <- function(dat,law,K,h=1L) {
  stopifnot(h==1L)
  N <- nrow(dat$X); start <- seq.int(1L,N,by=3L*h); full <- start[start+2L*h-1L<=N]; tail <- setdiff(start,full)
  ix <- as.integer(unlist(lapply(full,function(i)i+0:(2L*h-1L)),use.names=FALSE))
  Xk <- unblock(seq_draw(dat$path,full+Q,h,K),2L*h)
  if(length(tail)) {
    stopifnot(length(tail)==1L,tail+h-1L<=N)
    # A final singleton uses the same projected first-stage bridge.
    center <- K$center; cl <- list(B=cbind(K$BL,K$BR),muI=center,muJ=rep(center,2L))
    Xk <- rbind(Xk,unblock(bridge_draw(dat$path,tail+Q,h,cl,K$K1),h)); ix <- c(ix,tail+0:(h-1L))
  }
  stopifnot(identical(as.integer(ix),which(((seq_len(N)-1L)%/%h)%%3L!=2L)),nrow(Xk)==length(ix))
  list(Xk=Xk,ix=ix)
}
ho_lcd <- function(X,Xk,y) {
  if(nrow(X)<5L)stop('Too few rows for LCD')
  stopifnot(identical(dim(X),dim(Xk)),nrow(X)==length(y),ncol(X)==P,all(is.finite(X)),all(is.finite(Xk)),all(is.finite(y)))
  w <- as.numeric(knockoff::stat.glmnet_coefdiff(X,Xk,y,family='gaussian',cores=1,nfolds=min(10L,max(3L,nrow(X)-1L))))
  if(length(w)!=P || any(!is.finite(w)))stop('Invalid LCD statistics'); w
}
ho_threshold <- function(w,level) {
  for(t in sort(unique(abs(w[abs(w)>1e-12])))) if((1+sum(w<=-t))/max(1,sum(w>=t))<=level)return(t)
  Inf
}
ho_infer <- function(X,Xk,y,group,k,seed) {
  if(any(!is.finite(Xk)))stop('Nonfinite knockoff design')
  e <- numeric(P); nfit <- numeric(k); pos <- neg <- selected <- numeric(k); thresholds <- numeric(k)
  for(r in 0:(k-1L)) {
    ix <- which(group==r); nfit[r+1L] <- length(ix); set.seed(seed+r)
    w <- ho_lcd(X[ix,,drop=FALSE],Xk[ix,,drop=FALSE],y[ix]); t <- ho_threshold(w,ALPHA/k)
    if(is.finite(t)) e <- e+P*(w>=t)/(1+sum(w<=-t))
    pos[r+1L] <- sum(w[ACTIVE]>0); neg[r+1L] <- sum(w<0); selected[r+1L] <- sum(w>=t); thresholds[r+1L] <- t
  }
  e <- e/k; pass <- which(sort(e,decreasing=TRUE)>=P/(ALPHA*seq_len(P)))
  chosen <- if(length(pass))which(e>=P/(ALPHA*max(pass))) else integer(0)
  list(chosen=chosen,nfit=mean(nfit),pos_active=mean(pos),negative=mean(neg),preselect=mean(selected),nonzero_e=sum(e>0),group_sizes=paste(nfit,collapse=';'),thresholds=paste(thresholds,collapse=';'))
}
ho_direct <- function(X,Xk,y,seed) {
  set.seed(seed); w <- ho_lcd(X,Xk,y); t <- ho_threshold(w,ALPHA); ch <- which(w>=t)
  list(chosen=ch,nfit=nrow(X),pos_active=sum(w[ACTIVE]>0),negative=sum(w<0),preselect=length(ch),nonzero_e=NA_integer_,group_sizes=as.character(nrow(X)),thresholds=as.character(t))
}
# Numerical self-test: no oracle methods are run in the simulations.
# Uses a separable Gaussian law only to validate the algebra and indices.
if(tolower(arg('kernel-test','false')) %in% c('true','1','yes')) {
  for(rho in RHO_GRID) {
    law <- structured_law(true_a(rho),chol2inv(spatial_chol),rep(0,P),3L*Q,(Q+1L):(2L*Q))
    kb <- make_kernel(law$Sigma)
    la <- structured_law(true_a(rho),chol2inv(spatial_chol),rep(0,P),3L,2L)
    ka <- make_kernel(la$Sigma); kd <- seq_kernel(la,ka)
    stopifnot(kd$swap_error<1e-7)
    for(N in N_GRID) {
      set.seed(2026); d <- make_data(N,rho)
      b <- make_bundle(d,law,kb,Q); a0 <- make_bundle(d,la,ka,1L)
      g <- make_gapped(d,la,kd,1L)
      stopifnot(identical(dim(b$Xk),c(N,P)),all(is.finite(b$Xk)),
                identical(dim(a0$Xk),c(N,P)),all(is.finite(a0$Xk)),
                all(is.finite(g$Xk)),nrow(g$Xk)==length(g$ix),
                length(b$group)==N,all(tabulate(b$group+1L)>0))
    }
    cat('Kernel/index test passed: rho=',rho,'\n')
  }; quit(status=0L)
}
source_dir <- if(all(file.exists(file.path('R',c('isee_all.R','LCD_MDA.R')))))'R' else if(all(file.exists(file.path('functions',c('isee_all.R','LCD_MDA.R')))))'functions' else stop('Missing R/isee_all.R and R/LCD_MDA.R (or functions/)')
# Use a separate environment so source helpers cannot overwrite our functions.
here::i_am('simulate_third_order_markov.R')
helper <- new.env(parent=globalenv()); sys.source(file.path(source_dir,'isee_all.R'),envir=helper); sys.source(file.path(source_dir,'LCD_MDA.R'),envir=helper)
isee <- get('isee',envir=helper,mode='function')
rep_seed <- function(N,rho,rep)as.integer((as.double(SEED)+100003*N+101*round(rho*10000)+17*rep)%%1500000000+1)
run_rep <- function(N,rho,rep) {
  base <- rep_seed(N,rho,rep); set.seed(base); dat <- make_data(N,rho); X <- dat$X; y <- dat$y; rows <- list()
  add <- function(name,f,seconds,k1=NULL,k2=NULL,proj=NULL,dist=ESTIMATOR) {
    ch <- f$chosen
    rows[[length(rows)+1L]] <<- data.frame(T=N,rho=rho,a1=dat$a[1],a2=dat$a[2],a3=dat$a[3],rep=rep,method=name,
       FDP=length(setdiff(ch,ACTIVE))/max(1L,length(ch)),Power=length(intersect(ch,ACTIVE))/length(ACTIVE),NSelected=length(ch),n_per_fit=f$nfit,
       s_ratio1=if(is.null(k1))NA_real_ else k1$ratio,s_ratio2=if(is.null(k2))NA_real_ else k2$ratio,
       projection_mismatch=if(is.null(proj))NA_real_ else proj$projection_mismatch,projection_scale=if(is.null(proj))NA_real_ else proj$projection_scale,
       swap_error=if(is.null(proj))NA_real_ else proj$swap_error,positive_active=f$pos_active,negative_W=f$negative,preselected=f$preselect,nonzero_e=f$nonzero_e,
       group_sizes=f$group_sizes,thresholds=f$thresholds,selected_indices=paste(ch,collapse=';'),distribution=dist,seconds=seconds,stringsAsFactors=FALSE)
  }
  # Fit marginal precision once for TSKI (original Omega.is), plus optional structured model.
  set.seed(base+10000001L); t0 <- proc.time()[3L]; Oraw <- fit_precision(X,marginal=TRUE); margtime <- proc.time()[3L]-t0
  center <- colMeans(X); Osp <- spd(Oraw); Vsp <- chol2inv(chol(Osp)); ahat <- if(ESTIMATOR=='structured-isee')fit_ar(X) else NULL
  build <- function(h)if(ESTIMATOR=='structured-isee')structured_law(ahat,Osp,center,3L*h,(h+1L):(2L*h)) else joint_law(X,3L*h,(h+1L):(2L*h))
  cat(sprintf('  rep %d: marginal ISEE done (%.1fs); starting %s Bundle\n',rep,margtime,ESTIMATOR)); flush.console()
  # Shared fits: nine-time windows for Bundle; three-time for Approx/direct.
  t0 <- proc.time()[3L]; set.seed(base+20000001L); lb <- build(Q); kb <- make_kernel(lb$Sigma); bt <- proc.time()[3L]-t0
  cat(sprintf('  rep %d: Bundle kernel done (%.1fs); starting local kernel\n',rep,bt)); flush.console()
  t0 <- proc.time()[3L]; set.seed(base+30000001L); la <- build(1L); ka <- make_kernel(la$Sigma); kd <- seq_kernel(la,ka); at <- proc.time()[3L]-t0
  cat(sprintf('  rep %d: local kernels done (%.1fs); starting LCD\n',rep,at)); flush.console()
  two <- function(name,law,K,h,offset,prep,dist=ESTIMATOR) {
    t0 <- proc.time()[3L]; set.seed(base+offset); z <- make_bundle(dat,law,K,h); f <- ho_infer(X,z$Xk,y,z$group,2L,base+offset+100L); add(name,f,prep+proc.time()[3L]-t0,K,dist=dist)
  }
  three <- function(name,law,K,h,offset,prep,dist=ESTIMATOR) {
    t0 <- proc.time()[3L]; set.seed(base+offset); z <- make_gapped(dat,law,K,h); f <- ho_direct(X[z$ix,,drop=FALSE],z$Xk,y[z$ix],base+offset+100L); add(name,f,prep+proc.time()[3L]-t0,K$K1,K$K2,K,dist)
  }
  two('MXt-Bundle-Est',lb,kb,Q,41000001L,bt)
  two('MXt-Approx-Est',la,ka,1L,43000001L,at)
  three('MXt-3G-direct-Est',la,kd,1L,46000001L,at,paste(ESTIMATOR,'coherent local working bridge'))
  set.seed(base+50000001L); t0 <- proc.time()[3L]
  kt <- make_kernel(Vsp); Xk <- knock(X,matrix(center,N,P,byrow=TRUE),kt); orig <- X
  prep <- margtime+proc.time()[3L]-t0
  for(q in 0:1) {t0 <- proc.time()[3L]; k <- q+1L; f <- ho_infer(orig,Xk,y,(seq_len(N)-1L)%%k,k,base+51000001L+100L*q); add(paste0('TSKI-q',q),f,prep+proc.time()[3L]-t0,kt,dist='marginal ISEE equi')}
  z <- do.call(rbind,rows); stopifnot(nrow(z)==length(METHODS),identical(z$method,METHODS),all(is.finite(z$FDP)),all(is.finite(z$Power))); z
}
# Checkpoints are atomic per repetition. Do not mix different settings/configs.
atomic_rds <- function(obj,path) {tmp <- paste0(path,'.tmp.',Sys.getpid()); saveRDS(obj,tmp); if(!file.rename(tmp,path))stop('Cannot rename checkpoint')}
atomic_csv <- function(obj,path) {tmp <- paste0(path,'.tmp.',Sys.getpid()); write.csv(obj,tmp,row.names=FALSE); if(!file.rename(tmp,path))stop('Cannot rename CSV')}
fmt <- function(x)gsub('[.]','p',format(x,scientific=FALSE,trim=TRUE))
root_cfg <- list(version='ar3-equi-v1',p=P,q=Q,weights=WEIGHTS,active=ACTIVE,beta=BETA,space=SPACE,seed=SEED,alpha=ALPHA,s_method='equi',estimator=ESTIMATOR,tski_generator='equi',floor=FLOOR,methods=METHODS)
dir.create(OUT,recursive=TRUE,showWarnings=FALSE); config <- file.path(OUT,'configuration.rds')
if(file.exists(config)) {if(!identical(readRDS(config),root_cfg))stop('Output directory has different configuration; use another --out-root')} else atomic_rds(root_cfg,config)
manifest <- expand.grid(T=N_GRID,rho=RHO_GRID); manifest$folder <- mapply(function(n,r)paste0('T',n,'_rho',fmt(r)),manifest$T,manifest$rho)
manifest$expected_reps <- REPS; manifest$expected_methods <- length(METHODS)
manpath <- file.path(OUT,'manifest.csv')
if(file.exists(manpath)) {
  old <- read.csv(manpath,stringsAsFactors=FALSE)
  if(!isTRUE(all.equal(old,manifest,check.attributes=FALSE)))stop('Grid or repetition count differs from the existing manifest; use a new --out-root')
} else atomic_csv(manifest,manpath)
writeLines(capture.output(sessionInfo()),file.path(OUT,'sessionInfo.txt'))
unlink(file.path(OUT,'ALL_COMPLETE.ok'))
for(j in seq_len(nrow(manifest))) {
  N <- manifest$T[j]; rho <- manifest$rho[j]; folder <- file.path(OUT,manifest$folder[j]); dir.create(folder,showWarnings=FALSE)
  repdir <- file.path(folder,'checkpoints'); dir.create(repdir,showWarnings=FALSE)
  path <- function(r)file.path(repdir,sprintf('rep_%04d.rds',r))
  valid <- function(r) {
    if(!file.exists(path(r)))return(FALSE)
    z <- readRDS(path(r)); if(nrow(z)!=length(METHODS)||!identical(as.character(z$method),METHODS)||any(!is.finite(z$FDP))||any(!is.finite(z$Power))||any(z$FDP<0|z$FDP>1|z$Power<0|z$Power>1)||any(z$rep!=r)||any(z$T!=N)||any(abs(z$rho-rho)>1e-12))stop('Invalid checkpoint: ',path(r)); TRUE
  }
  missing <- which(!vapply(seq_len(REPS),valid,logical(1)))
  cat(sprintf('[%s] T=%d rho=%.3f completed=%d/%d\n',Sys.time(),N,rho,REPS-length(missing),REPS)); flush.console()
  if(length(missing)) {
    unlink(file.path(folder,'completed.ok'))
    for(batch in split(missing,ceiling(seq_along(missing)/CORES))) {
      ans <- parallel::mclapply(batch,function(r)tryCatch({z <- run_rep(N,rho,r); atomic_rds(z,path(r)); z},error=function(e)list(error=conditionMessage(e))),mc.cores=min(CORES,length(batch)),mc.preschedule=FALSE,mc.set.seed=FALSE)
      bad <- character(0)
      for(i in seq_along(batch)) {
        z <- ans[[i]]; r <- batch[i]
        if(is.data.frame(z)&&nrow(z)==length(METHODS)) {cat('  saved replication ',r,'/',REPS,'\n',sep='')} else {msg <- if(is.list(z)&&!is.null(z$error))z$error else paste(z,collapse=' '); bad <- c(bad,paste('rep',r,msg))}
      }
      flush.console()
      if(length(bad)) {cat(paste(bad,collapse='\n'),'\n',file=file.path(folder,'errors.log'),append=TRUE);stop('Replication error(s): ',paste(bad,collapse='; '))}
    }
  }
  z <- do.call(rbind,lapply(seq_len(REPS),function(r)readRDS(path(r)))); atomic_csv(z,file.path(folder,'all_reps.csv')); writeLines('complete',file.path(folder,'completed.ok'))
}
cat('Simulation finished. Per-repetition checkpoints are under ', OUT, '.\n', sep = '')
