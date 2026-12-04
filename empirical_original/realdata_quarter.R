library(readxl)
library(dplyr)
library(tidyr)
library(zoo)
library(tseries)

set.seed(10)

#----------Data Processing------------

df <- read_excel("realdata/outdata2407_hz_quarterly.xlsx",
                 sheet="QuarterlyData")

df_filtered <- df %>%
  filter(q_dates_data>=2000 & q_dates_data<2022)


non_na <- colSums(!is.na(df_filtered))
total_rows <- nrow(df_filtered)

variable_quality <- data.frame(
  var_name=names(df_filtered),
  non_na=non_na,
  non_na_pct=round(non_na/total_rows*100,1)
) %>%
  filter(var_name!="q_dates_data") %>%
  filter(non_na_pct>=90) %>%   
  arrange(desc(non_na_pct))

selected_vars <- setdiff(variable_quality$var_name,"CPI")

df_selected <- df_filtered[,c("q_dates_data",selected_vars,"CPI")]


linear_interpolate <- function(x){
  
  if(sum(!is.na(x))<2) return(x)
  
  x_interp <- zoo::na.approx(x,na.rm=FALSE)
  x_interp <- zoo::na.locf(x_interp,na.rm=FALSE)
  x_interp <- zoo::na.locf(x_interp,fromLast=TRUE)
  
  return(x_interp)
}

df_imputed <- df_selected

for(v in names(df_selected)){
  if(v!="q_dates_data"){
    df_imputed[[v]] <- linear_interpolate(df_selected[[v]])
  }
}


df_imputed <- df_imputed %>%
  arrange(q_dates_data)

df_imputed$inflation <- c(NA,diff(df_imputed$CPI)/df_imputed$CPI[-nrow(df_imputed)]*100)

df_transformed <- data.frame(
  date=df_imputed$q_dates_data,
  inflation=df_imputed$inflation
)

transformation_log <- data.frame(
  variable=selected_vars,
  transformation=NA,
  stringsAsFactors=FALSE
)

for(v in selected_vars){
  
  x <- df_imputed[[v]]
  
  if(min(x,na.rm=TRUE)>0){
    
    logx <- log(x)
    df_transformed[[v]] <- 100*c(NA,diff(logx))
    transformation_log$transformation[transformation_log$variable==v] <- "log_diff_pct"
    
  }else{
    
    df_transformed[[v]] <- c(NA,diff(x))
    transformation_log$transformation[transformation_log$variable==v] <- "diff"
    
  }
  
}

df_transformed <- na.omit(df_transformed)

vars <- setdiff(names(df_transformed),c("date","inflation"))

adf_results <- data.frame(
  variable=vars,
  adf_stat=NA,
  p_value=NA,
  stationary=NA
)

for(v in vars){
  
  x <- df_transformed[[v]]
  
  if(sd(x)<1e-6){
    adf_results$stationary[adf_results$variable==v] <- TRUE
    next
  }
  
  k_lag <- floor((length(x)-1)^(1/3))
  
  tryCatch({
    
    test <- adf.test(x,k=k_lag)
    
    adf_results$adf_stat[adf_results$variable==v] <- test$statistic
    adf_results$p_value[adf_results$variable==v] <- test$p.value
    adf_results$stationary[adf_results$variable==v] <- test$p.value<0.05
    
  },error=function(e){})
}

non_stationary <- adf_results %>% filter(stationary==FALSE)

## transform nonstationary variable

for(v in non_stationary$variable){
  
  x <- df_transformed[[v]]
  df_transformed[[v]] <- c(NA,diff(x))
  
}

df_transformed <- na.omit(df_transformed)

df_scaled <- df_transformed

vars_scale <- setdiff(names(df_scaled),c("date","inflation"))

for(v in vars_scale){
  
  m <- mean(df_scaled[[v]])
  s <- sd(df_scaled[[v]])
  
  if(s>0){
    df_scaled[[v]] <- (df_scaled[[v]]-m)/s
  }
  
}

X <- df_scaled %>%
  dplyr::select(-date, -inflation)

y <- df_scaled$inflation

final_data_list <- list(
  
  y = as.numeric(y),
  
  X = as.matrix(X),
  
  time = df_scaled$date,
  
  metadata=list(
    
    n_obs=nrow(df_scaled),
    n_vars=ncol(X),
    selected_vars=selected_vars,
    transformations=transformation_log,
    adf_results=adf_results
  )
)


#--------- Selcting Variables  ------------

library(here)


source(here("functions", "isee_all.R"))
source(here("functions", "LCD_MDA.R"))
source(here("functions", "Modelxt_knockoff.R"))


X <- final_data_list$X
y <- final_data_list$y

n_total <- nrow(X)
p <- ncol(X)

fdr <- 0.2
T <- 40          # rolling window length
R <- 1         # replications Default '100'

n_total <- nrow(X)
p <- ncol(X)
n_windows <- length(y) - T + 1

# ----- TSKI q=0 -----
counter0 <- array(0, c(p, n_windows))
frequency0 <- rep(0, n_windows)
counter0.R.covariate <- array(0, c(p, R))

# ----- TSKI q=1 -----
counter1 <- array(0, c(p, n_windows))
frequency1 <- rep(0, n_windows)
counter1.R.covariate <- array(0, c(p, R))

# ----- Model-Xt -----
counter.modelxt <- array(0, c(p, n_windows))
frequency.modelxt <- rep(0, n_windows)
counter.R.covariate.modelxt <- array(0, c(p, R))


# ----- Precision Estimation -----
obj <- isee(X, "log", 5, 0, 0)
Omega <- obj$Omega.is

aug_X <- matrix(0, nrow = n_total - 2, ncol = 3*p)
for (t in 1:(n_total-2)){
  aug_X[t,] <- c(X[t,], X[t+1,], X[t+2,])
}
aug_obj <- isee(aug_X, "log", 5, 0, 0)
aug_Omega <- aug_obj$Omega.isee

for (r in 1:R) {
  
  #  TSKI Knockoff generation
  X_1 <- gknockoffX(X, Omega)

  #  Model-Xt Knockoff generation
  X_k <- ModelXt_knockoff_generate_gaussian(X, aug_Omega)
  
  #  rolling window 
  for (t in 1:n_windows){
    
    y_window <- y[t:(t+T-1)]
    X_window <- X[t:(t+T-1),]
    X_TSKI_window <- X_1[t:(t+T-1),]
    X_K_window <- X_k[t:(t+T-1),]
    
    n <- nrow(X_window)
    p <- ncol(X_window)
    

    # Model-Xt knockoff + Knockoff filter
    even <- seq(1, T, by=2)

    W <- knockoff_stats(
      X_window[even,],
      X_K_window[even,],
      y_window[even]
    )

    thres <- knockoff_threshold(W, fdr, 0)
    
    e_selection <- which(W >= thres)
    
    if(length(e_selection)){
      frequency.modelxt[t] <- frequency.modelxt[t] + 1
    }
    
    counter.modelxt[e_selection, t] <-
      counter.modelxt[e_selection, t] + 1
    
    counter.R.covariate.modelxt[e_selection, r] <- 1
    
    
    # TSKI q=0
    subsample.list1 <- list()
    
    indices <- seq(1, T)
    
    subsample.list1[[1]] <- list(
      X_TSKI_window[indices,],
      y_window[indices]
    )
    
    e.values.results <- e.value.calculator(
      subsample.list1, fdr, p, method="LCD"
    )
    
    eBH.threshold <- eBH(e.values.results, fdr)
    
    selected0 <- which(e.values.results >= eBH.threshold)
    
    if(length(selected0)){
      frequency0[t] <- frequency0[t] + 1
    }
    
    counter0[selected0,t] <- counter0[selected0,t] + 1
    counter0.R.covariate[selected0,r] <- 1
    
    
    # TSKI q=1
    subsample.list2 <- list()
    for(sub in 1:2){
      
      indices <- seq(from=sub,to=n,by=2)
      
      subsample.list2[[sub]] <- list(
        X_TSKI_window[indices,],
        y_window[indices]
      )
      
    }
    
    e.values.results <- e.value.calculator(
      subsample.list2, fdr/2, p, method="LCD"
    )
    
    eBH.threshold <- eBH(e.values.results, fdr)
    
    selected1 <- which(e.values.results >= eBH.threshold)
    
    if(length(selected1)){
      frequency1[t] <- frequency1[t] + 1
    }
    
    counter1[selected1,t] <- counter1[selected1,t] + 1
    counter1.R.covariate[selected1,r] <- 1
    
  }
  cat("Run", r, "completed\n")
}


save(counter0, frequency0, counter0.R.covariate,
     counter1, frequency1, counter1.R.covariate,
     counter.modelxt, frequency.modelxt, counter.R.covariate.modelxt,
     file = "experiment_results.RData")

