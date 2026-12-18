

####################################################################
## Initialization ##

# Function to get initial values of all parameters of a GEV distribution
fct_initialization_GEV <- function(data, covariable){
  # data: vector
  # covariable: vector
  
  res_mat_ini <- matrix(NA, 1, 4)
  colnames(res_mat_ini) <- c("a", "b", "sigma", "xi")
  
  form_gev <- list(var ~covar_centree, ~1, ~1)
  fit_gev <- evgam(form_gev, data.frame(var=data, covar_centree=covariable-mean(covariable)), family = "gev")$coefficients
  res_mat_ini[1,] <- c(fit_gev[1] - (exp(fit_gev[3])/fit_gev[4]), fit_gev[2], exp(fit_gev[3]), fit_gev[4])
  
  return(res_mat_ini)
}


# Function to get initial values of all parameters of Model 4 with copula
fct_initialization_GEV_model4_copula <- function(mat_ini_data1_data2, data1, data2, covariable){
  # mat_ini: matric of initial values for Tphy and Ts
  # data1: matrix of observations of Tphy
  # data2: matrix of observations of Ts
  # covariable: vector of values of the covariable
  
  mat_ini <- matrix(NA, 1, 7) # a, b, sigma_Tphy, xi_Tphy, sigma_Ts, xi_Ts, alpha
  colnames(mat_ini) <- c("a_Ts", "b_Ts", "sigma_Tphy", "xi_Tphy", "sigma_Ts", "xi_Ts", "alpha")
  
  mat_ini[1,c("sigma_Tphy", "xi_Tphy", "sigma_Ts", "xi_Ts")] <- mat_ini_data1_data2[c("sigma_Tphy", "xi_Tphy", "sigma_Ts", "xi_Ts")]
  
  # Loglikelihood to optimize to estimate the dependence parameter alpha (all parameters imposed except alpha)
  fct_loglikelihood_copula_alpha <- function(x, param_set, data, covariable){
    # x: parameter of dependance
    # param_set: vector of fixed parameters
    # data: matrix with one column by variable
    # covariable: vector
    
    # Parameters for the distribution of the variable
    a <- param_set[1]
    b <- param_set[2]
    sigma1 <- exp(param_set[3])
    xi1 <- -exp(param_set[4])
    sigma2 <- exp(param_set[5])
    xi2 <- -exp(param_set[6])
    
    # Upper bound
    beta <- a + b * (covariable - mean(covariable))
    
    # Computation of the location parameter
    mu1 <- beta + (sigma1/xi1)
    mu2 <- beta + (sigma2/xi2)
    
    # Matrix of parameters for the marginal distribution of every variable
    param_mar1 <- matrix(c(mu1, rep(sigma1,length(mu1)), rep(xi1, length(mu1))), length(mu1), 3, byrow=FALSE)
    param_mar2 <- matrix(c(mu2, rep(sigma2,length(mu2)), rep(xi2, length(mu2))), length(mu2), 3, byrow=FALSE)
    
    # Parameter for the dependance between the variables
    alpha <- x
    
    log_likelihood <- sum(dbvevd(data, mod="log", log=TRUE, dep=alpha, mar1=param_mar1, mar2=param_mar2))
    
    if(log_likelihood==-Inf){
      log_likelihood <- -exp(100) # Because the value -Inf is not accepted in the optimization step
    }
    
    return(log_likelihood)
  }
  
  if (max(data1) > max(data2)){
    mat_ini[1,c("a_Ts", "b_Ts")] <- mat_ini_data1_data2[c("a_Tphy","b_Tphy")]
  } else {
    mat_ini[1,c("a_Ts", "b_Ts")] <- mat_ini_data1_data2[c("a_Ts","b_Ts")]
  }
  
  # Initialization for alpha
  mat_ini[1,c("alpha")] <- optimize(f=fct_loglikelihood_copula_alpha, interval=c(0.01,1), param_set=mat_ini[1,c("a_Ts", "b_Ts", "sigma_Tphy", "xi_Tphy", "sigma_Ts", "xi_Ts")], data=as.matrix(cbind(data1, data2)), covariable=covariable, maximum=TRUE)$maximum
  
  return(mat_ini)
}
####################################################################




####################################################################
## Log-likelihoods to optimize ##

# Function to compute the log-likelihood of a GEV variable
fct_loglikelihood_GEV <- function(x, data, covariable){
  # x: vector of parameters
  # data: vector
  # covariable: vector
  
  # Parameters for the distribution of the variable
  a <- x[1]
  b <- x[2]
  sigma <- exp(x[3])
  xi <- -exp(x[4])
  
  # Upper bound
  beta <- a + b * (covariable - mean(covariable))
  
  # Computation of the location parameter
  mu <- beta + (sigma/xi)
  
  log_likelihood <- sum(dgev(data, log=TRUE, loc=mu, scale=sigma, shape=xi))
  
  if(log_likelihood==-Inf){
    log_likelihood <- -exp(100) # Because the value -Inf is not accepted in the optimization step
  }
  
  return(log_likelihood)
}


# Function to compute the log-likelihood when we set the bound (with the coefficients (a,b) of the linear regression)
fct_loglikelihood_GEV_betaset <- function(x, data, betaset, covariable){
  # x: vector of parameters
  # data: vector
  # betaset: vector of values (a, b)
  # covariable: vector
  
  # Parameters for the distribution of the variable
  sigma <- exp(x[1])
  xi <- -exp(x[2])
  
  # Upper bound
  a <- betaset[1]
  b <- betaset[2]
  beta <- a + b * (covariable - mean(covariable))
  
  # Computation of the location parameter
  mu <- beta + (sigma/xi)
  
  log_likelihood <- sum(dgev(data, log=TRUE, loc=mu, scale=sigma, shape=xi))
  
  if(log_likelihood==-Inf){
    log_likelihood <- -exp(100) # Because the value -Inf is not accepted in the optimization step
  }
  
  return(log_likelihood)
}


# Function to compute the log-likelihood when we set the bound (with the values of the upper bound)
fct_loglikelihood_GEV_betaset_model3 <- function(x, data, betaset){
  # x: vector of parameters
  # data: vector of observations
  # beta: vector
  
  # Parameters for the distribution of the variable
  sigma <- exp(x[1])
  xi <- -exp(x[2])
  
  # Computation of the location parameter
  mu <- betaset + (sigma/xi)
  
  log_likelihood <- sum(dgev(data, log=TRUE, loc=mu, scale=sigma, shape=xi))
  
  if(log_likelihood==-Inf){
    log_likelihood <- -exp(100) # Because the value -Inf is not accepted in the optimization step
  }
  
  return(log_likelihood)
}


# Function to compute the log-likelihood for two independent GEV variables
fct_loglikelihood_GEV_2vars <- function(x, data1, data2, covariable){
  # x: vector of parameters (a, b, sigma1, xi1, sigma2, xi2)
  # data1: vector of observations
  # data2: vector of observations
  # covariable: vector of values of the covariable
  
  # Parameters for the distribution of the variable
  a <- x[1]
  b <- x[2]
  sigma1 <- exp(x[3])
  xi1 <- -exp(x[4])
  sigma2 <- exp(x[5])
  xi2 <- -exp(x[6])
  
  # Upper bound
  beta <- a + b * (covariable - mean(covariable))
  
  # Computation of the location parameter
  mu1 <- beta + (sigma1/xi1)
  mu2 <- beta + (sigma2/xi2)
  
  log_likelihood <- sum(dgev(data1, log=TRUE, loc=mu1, scale=sigma1, shape=xi1)) + sum(dgev(data2, log=TRUE, loc=mu2, scale=sigma2, shape=xi2))
  
  if(log_likelihood==-Inf){
    log_likelihood <- -exp(100) # Because the value -Inf is not accepted in the optimization step
  }
  
  return(log_likelihood)
}


# Function to compute the log-likelihood for two GEV variables with bivariate logistic copula
fct_loglikelihood_GEV_2vars_copula <- function(x, data1, data2, covariable){
  # x: vector of parameters (a, b, sigma1, xi1, sigma2, xi2)
  # data1: vector of observations
  # data2: vector of observations
  # covariable: vector of values of the covariable
  
  # Parameters for the distribution of the variable
  a <- x[1]
  b <- x[2]
  sigma1 <- exp(x[3])
  xi1 <- -exp(x[4])
  sigma2 <- exp(x[5])
  xi2 <- -exp(x[6])
  
  # Parameter for the dependance between the variables
  alpha <- invlogit(x[7])
  
  # Upper bound
  beta <- a + b * (covariable - mean(covariable))
  
  # Computation of the location parameter
  mu1 <- beta + (sigma1/xi1)
  mu2 <- beta + (sigma2/xi2)
  
  # Matrix of parameters for the marginal distribution of every variable
  param_mar1 <- matrix(c(mu1, rep(sigma1,length(mu1)), rep(xi1, length(mu1))), length(mu1), 3, byrow=FALSE)
  param_mar2 <- matrix(c(mu2, rep(sigma2,length(mu2)), rep(xi2, length(mu2))), length(mu2), 3, byrow=FALSE)
  
  data <- as.matrix(cbind(data1,data2))
  
  log_likelihood <- sum(dbvevd(data, mod="log", log=TRUE, dep=alpha, mar1=param_mar1, mar2=param_mar2))
  
  if(log_likelihood==-Inf){
    log_likelihood <- -exp(100) # Because the value -Inf is not accepted in the optimization step
  }
  
  return(log_likelihood)
}
####################################################################




####################################################################
## Models ##

# Function for the physical equation
fct_physical_equation <- function(T500, Z500, mQ, Zs){
  # T500: vector
  # Z500: vector
  # mQ: vector
  # Zs: vector
  
  Lv <- 2.5008*1e6
  cp <- 1004.7090
  g <- 9.81
  epsilon <- 0.0180153/0.028964
  
  qsat_T500 <- epsilon * 6.11 * exp( Lv / 461.52 * ( 1 / 273.15 - 1 / (T500+273.15) ) ) / 500
  qsat_T500_mQ <- rep(NA, length(qsat_T500))
  for (year in 1:length(qsat_T500)){
    qsat_T500_mQ[year] <- min(qsat_T500[year] + mQ[year], 0)
  }
  Tsmax <- (T500+273.15) + (Lv/cp)*(qsat_T500_mQ) + (g/cp)*(Z500 - Zs)
  return(Tsmax - 273.15)
}

# Function to compute the variable Tphy
varTphy_model4 <- function(data, covariable){
  # data: matrix with ine row per year, one column per variable
  # covariable: vector
  
  varTphy <- rep(NA, dim(data)[1])
  
  # Transformation of Q as in the paper of Noyelle et al. (2026)
  mQ_data <- data[,"mQ"]
  Q_temp <- -mQ_data
  res_lm_Q_temp <- lm(Q ~ covariable, data=data.frame(Q=Q_temp, covariable=covariable))
  # if the trend on QN is non significant
  if (summary(res_lm_Q_temp)$coefficients[, "Pr(>|t|)"]["covariable"] < 0.05){
    arg <- which.min(Q_temp - res_lm_Q_temp$coefficients[2] * covariable)
    val_Q_temp <- Q_temp[arg] + res_lm_Q_temp$coefficients[2] * (covariable - covariable[arg])
  } else {
    val_Q_temp <- rep(min(Q_temp[which(Q_temp!=0)]),dim(data)[1])
  }
  mQ_data <- -val_Q_temp
  
  varTphy <- fct_physical_equation(T500=data[,"T500"], Z500=data[,"Z500"], mQ=mQ_data, Zs=data[,"Zs"])
  
  return(varTphy)
}


### Model 1 ###
fct_model1 <- function(data, mat_ini, covariable){
  # data: vector
  # mat_ini: vector of initial values (a, b, sigma, xi)
  # covariable: vector

  mat_param_est <- matrix(NA, 1, 4) # one line per location, one column per parameter
  colnames(mat_param_est) <- c("a_Ts", "b_Ts", "sigma_Ts", "xi_Ts")
  
  result <- tryCatch(
    {
      param_opt <- optim(par=c(mat_ini[1], mat_ini[2], log(mat_ini[3]), log(-mat_ini[4])), fn=fct_loglikelihood_GEV, data=data, covariable=covariable, control=list(fnscale=-1, maxit=10000))$par
      c(param_opt[1], param_opt[2], exp(param_opt[3]), -exp(param_opt[4]))
    },
    error = function(e) {
      # If an error occurs, return a vector of NA
      rep(NA, 4)
    }
  )

  mat_param_est[1,] <- result
  
  return(mat_param_est)
}


### Model 2 ###
fct_model2 <- function(data, mat_ini, covariable){
  # data: matrix with one row per year and one column by variable
  # mat_ini: vector of initial values (sigma, xi)
  # covariable: vector
  
  mat_param_est <- matrix(NA, 1, 4) # one line per location, one column per parameter
  colnames(mat_param_est) <- c("a_Ts", "b_Ts", "sigma_Ts", "xi_Ts")
  
  result <- tryCatch(
    {
      # Optimization procedure
      # Transformation of Q as in the paper of Noyelle et al. (2026)
      mQ_data <- data[,"mQ"]
      
      # Transformation on Q
      Q_temp <- -mQ_data
      res_lm_Q_temp <- lm(Q ~ covariable, data=data.frame(Q=Q_temp, covariable=covariable))
      # if the trend on QN is non significant
      if (summary(res_lm_Q_temp)$coefficients[, "Pr(>|t|)"]["covariable"] < 0.05){
        arg <- which.min(Q_temp - res_lm_Q_temp$coefficients[2] * covariable)
        val_Q_temp <- Q_temp[arg] + res_lm_Q_temp$coefficients[2] * (covariable - covariable[arg])
      } else {
        val_Q_temp <- rep(min(Q_temp[which(Q_temp!=0)]),dim(data)[1])
      }
      
      mQ_data <- -val_Q_temp
      
      # Computation of the bound
      beta <- fct_physical_equation(T500=data[,"T500"], Z500=data[,"Z500"], mQ=mQ_data, Zs=data[,"Zs"])

      # Linear regression
      res_lm <- lm(beta ~ covariable_centree, data=data.frame(beta=beta, covariable_centree=covariable-mean(covariable)))$coefficients
      
      # Estimation of the scale and shape parameters
      param_opt <- optim(par=c(log(mat_ini["sigma_Ts"]), log(-mat_ini["xi_Ts"])), fn=fct_loglikelihood_GEV_betaset, betaset=res_lm, data=data[,"Ts"], covariable=covariable, control=list(fnscale=-1, maxit=10000))$par
      
      c(res_lm, exp(param_opt[1]), -exp(param_opt[2]))
    },
    error = function(e) {
      # If an error occurs, return a vector of NA
      rep(NA, 4)
    }
  )

  mat_param_est[1,] <- result

  return(mat_param_est)
}


### Model 3 ###
fct_model3 <- function(data, mat_ini, covariable){
  # data: array of dimension nb_obs x nb_variables x nb_locations
  # mat_ini: matrix of initial values for the optimization procedure (sigma1, xi1, a2, b2, sigma2, xi2, alpha), one line per location
  # covariable: vector of values of the covariable
  
  mat_param_est <- matrix(NA, 1, 2+4*3) # one line per location, one column per parameter
  colnames(mat_param_est) <- c("sigma_Ts", "xi_Ts", "a_T500", "b_T500", "sigma_T500", "xi_T500", "a_Z500", "b_Z500", "sigma_Z500", "xi_Z500", "a_mQ", "b_mQ", "sigma_mQ", "xi_mQ")

  result <- tryCatch(
    {
      # T500
      param_opt_T500 <- optim(par=c(mat_ini["a_T500"], mat_ini["b_T500"], log(mat_ini["sigma_T500"]), log(-mat_ini["xi_T500"])), fn=fct_loglikelihood_GEV, data=data[,"T500"], covariable=covariable, control=list(fnscale=-1, maxit=10000))$par
      
      # Z500
      param_opt_Z500 <- optim(par=c(mat_ini["a_Z500"], mat_ini["b_Z500"], log(mat_ini["sigma_Z500"]), log(-mat_ini["xi_Z500"])), fn=fct_loglikelihood_GEV, data=data[,"Z500"], covariable=covariable, control=list(fnscale=-1, maxit=10000))$par
      
      # mQ
      param_opt_mQ <- optim(par=c(mat_ini["a_mQ"], mat_ini["b_mQ"], log(mat_ini["sigma_mQ"]), log(-mat_ini["xi_mQ"])), fn=fct_loglikelihood_GEV, data=data[,"mQ"], covariable=covariable, control=list(fnscale=-1, maxit=10000))$par
      
      # Computation of the bound
      beta_T500 <- param_opt_T500[1] + param_opt_T500[2] * (covariable - mean(covariable))
      beta_Z500 <- param_opt_Z500[1] + param_opt_Z500[2] * (covariable - mean(covariable))
      beta_mQ <- param_opt_mQ[1] + param_opt_mQ[2] * (covariable - mean(covariable))
      if (any(beta_mQ > 0)){
        beta_mQ[which(beta_mQ > 0)] <- 0
      }
      
      beta <- fct_physical_equation(beta_T500, beta_Z500, beta_mQ, Zs=data[,"Zs"])
      
      # Estimation of the scale and shape parameters
      param_opt_Ts <- optim(par=c(log(mat_ini["sigma_Ts"]), log(-mat_ini["xi_Ts"])), fn=fct_loglikelihood_GEV_betaset_model3, data=data[,"Ts"], betaset=beta, control=list(fnscale=-1, maxit=10000))$par
      c(exp(param_opt_Ts[1]), -exp(param_opt_Ts[2]), param_opt_T500[1], param_opt_T500[2], exp(param_opt_T500[3]), -exp(param_opt_T500[4]), param_opt_Z500[1], param_opt_Z500[2], exp(param_opt_Z500[3]), -exp(param_opt_Z500[4]), param_opt_mQ[1], param_opt_mQ[2], exp(param_opt_mQ[3]), -exp(param_opt_mQ[4]))
    },
    error = function(e) {
      # If an error occurs, return a vector of NA
      rep(NA, 2+4*3)
    }
  )

  mat_param_est[1,] <- result
  
  return(mat_param_est)
}


### Model 4 ###
fct_model4 <- function(data1, data2, mat_ini_data1_data2, covariable){
  # data1: vector of observations of Tphy
  # data2: matrix with on row per year, one column per variable
  # mat_ini_data1_data2: vector of initial values (a_Ts, b_Ts, sigma_Ts, xi_Ts, a_Tphy, b_Tphy, sigma_Tphy, xi_Tphy)
  # covariable: vector
  
  mat_param_est <- matrix(NA, 1, 6) # one line by location, one column by parameter
  colnames(mat_param_est) <- c("a_Ts", "b_Ts", "sigma_Tphy", "xi_Tphy", "sigma_Ts", "xi_Ts")

  result <- tryCatch(
    {
      param_opt <- optim(par=c(mat_ini_data1_data2[1], mat_ini_data1_data2[2], log(mat_ini_data1_data2[3]), log(-mat_ini_data1_data2[4]), log(mat_ini_data1_data2[5]), log(-mat_ini_data1_data2[6])), fn=fct_loglikelihood_GEV_2vars, data1=data1, data2=data2[,"Ts"], covariable=covariable, control=list(fnscale=-1, maxit=10000))$par
      c(param_opt[1], param_opt[2], exp(param_opt[3]), -exp(param_opt[4]), exp(param_opt[5]), -exp(param_opt[6]))
    },
    error = function(e) {
      # If an error occurs, return a vector of NA
      rep(NA, 6)
    }
  )
  
  mat_param_est[1,] <- result

  return(mat_param_est)
}


### Model 4 with copula ###
fct_model4copula <- function(data1, data2, mat_ini_data1_data2, covariable){
  # data1: vector of observations of Tphy
  # data2: matrix with on row per year, one column per variable
  # mat_ini_data1_data2: vector of initial values (a_Ts, b_Ts, sigma_Ts, xi_Ts, a_Tphy, b_Tphy, sigma_Tphy, xi_Tphy, alpha)
  # covariable: vector
  
  mat_param_est <- matrix(NA, 1, 7) # one line by location, one column by parameter
  colnames(mat_param_est) <- c("a_Ts", "b_Ts", "sigma_Tphy", "xi_Tphy", "sigma_Ts", "xi_Ts", "alpha")

  result <- tryCatch(
    {
      param_opt <- optim(par=c(mat_ini_data1_data2[1], mat_ini_data1_data2[2], log(mat_ini_data1_data2[3]), log(-mat_ini_data1_data2[4]), log(mat_ini_data1_data2[5]), log(-mat_ini_data1_data2[6]), logit(mat_ini_data1_data2[7])), fn=fct_loglikelihood_GEV_2vars_copula, data1=data1, data2=data2[,"Ts"], covariable=covariable, control=list(fnscale=-1, maxit=10000))$par
      c(param_opt[1], param_opt[2], exp(param_opt[3]), -exp(param_opt[4]), exp(param_opt[5]), -exp(param_opt[6]), invlogit(param_opt[7]))
    },
    error = function(e) {
      # If an error occurs, return a vector of NA
      rep(NA, 7)
    }
  )
  
  mat_param_est[1,] <- result
  
  return(mat_param_est)  
}


# Function to run all the models
fct_run_models <- function(data, covariable){
  # data: matrix with one row per year, one column per variable
  # covariable: vector
  
  # Variable Tphy for Model 4
  dataTphy <- varTphy_model4(data[,c("T500","Z500","mQ","Zs")], covariable=covariable) # years x locs
  
  # Initialization
  res_mat_ini <- matrix(NA, 1, 4*5) # Ts, T500, Z500, mQ, Tphy
  colnames(res_mat_ini) <- c("a_Ts","b_Ts","sigma_Ts","xi_Ts","a_T500","b_T500","sigma_T500","xi_T500","a_Z500","b_Z500","sigma_Z500","xi_Z500","a_mQ","b_mQ","sigma_mQ","xi_mQ","a_Tphy","b_Tphy","sigma_Tphy","xi_Tphy")
  res_mat_ini[1,1:4] <- fct_initialization_GEV(data=data[,"Ts"], covariable=covariable)
  res_mat_ini[1,5:8] <- fct_initialization_GEV(data=data[,"T500"], covariable=covariable)
  res_mat_ini[1,9:12] <- fct_initialization_GEV(data=data[,"Z500"], covariable=covariable)
  res_mat_ini[1,13:16] <- fct_initialization_GEV(data=data[,"mQ"], covariable=covariable)
  res_mat_ini[1,17:20] <- fct_initialization_GEV(data=dataTphy, covariable=covariable)

  # Model 1
  res_model1 <- fct_model1(mat_ini=res_mat_ini[,c("a_Ts","b_Ts","sigma_Ts","xi_Ts")], data=data[,c("Ts")], covariable=covariable)

  # Model 2
  res_model2 <- fct_model2(mat_ini=res_mat_ini[,c("sigma_Ts","xi_Ts")], data=data, covariable=covariable)

  # Model 3
  res_model3 <- fct_model3(mat_ini=res_mat_ini[,c("a_Ts","b_Ts","sigma_Ts","xi_Ts","a_T500","b_T500","sigma_T500","xi_T500","a_Z500","b_Z500","sigma_Z500","xi_Z500","a_mQ","b_mQ","sigma_mQ","xi_mQ")], data=data, covariable=covariable)

  # Model 4
  res_mat_ini_model4 <- fct_initialization_GEV_model4_copula(mat_ini_data1_data2=res_mat_ini[,c("a_Ts","b_Ts","sigma_Ts","xi_Ts","a_Tphy","b_Tphy","sigma_Tphy","xi_Tphy")], data1=dataTphy, data2=data[,"Ts"], covariable=covariable)
  colnames(res_mat_ini_model4) <- c("a_Ts","b_Ts","sigma_Tphy","xi_Tphy","sigma_Ts","xi_Ts","alpha")

  res_model4 <- fct_model4(data1=dataTphy, data2=data[,c("Ts","lat","long")], mat_ini_data1_data2=res_mat_ini_model4[,c("a_Ts","b_Ts","sigma_Tphy","xi_Tphy","sigma_Ts","xi_Ts")], covariable=covariable)

  # Model 4 with copula
  res_model4copula <- fct_model4copula(data1=dataTphy, data2=data[,c("Ts","lat","long")], mat_ini_data1_data2=res_mat_ini_model4[,c("a_Ts","b_Ts","sigma_Tphy","xi_Tphy","sigma_Ts","xi_Ts","alpha")], covariable=covariable)

  return(list(res_mat_ini, res_model1, res_model2, res_model3, res_model4, res_model4copula))
}


# Function to compute the bound with the estimated parameters, except for Model 3
fct_bound <- function(param_est, covariable, data_validation, covariable_validation){
  # param_est: vector of estimated parameters
  # covariable: vector of values of the covariable
  # data_validation: matrix with one row per year, one column per ensemble member
  # covariable_validation: matrix with one row per year, one column per ensemble member
  
  bound <- matrix(NA, dim(data_validation)[1], dim(data_validation)[2])
  for (mb in 1:dim(data_validation)[2])
    bound[,mb] <- param_est[1] + param_est[2] * (covariable_validation[,mb] - mean(covariable))
  return(bound)
}

# Function to compute the bound with the estimated parameters from Model 3
fct_bound_model3 <- function(param_est, covariable, data_validation, covariable_validation, data_Zs){
  # param_est: vector of estimated parameters
  # covariable: vector of values of the covariable
  # data_validation: matrix with one row per year, one column per ensemble member
  # covariable_validation: matrix with one row per year, one column per ensemble member
  # data_Zs: value
  
  bound <- matrix(NA, dim(data_validation)[1], dim(data_validation)[2])
  
  bound_T500 <- fct_bound(param_est=param_est[,c("a_T500", "b_T500")], covariable=covariable, data_validation=data_validation, covariable_validation=covariable_validation) # on s'en fiche de data_validation, c'est juste pour les dimensions
  bound_Z500 <- fct_bound(param_est=param_est[,c("a_Z500", "b_Z500")], covariable=covariable, data_validation=data_validation, covariable_validation=covariable_validation)
  bound_mQ <- fct_bound(param_est=param_est[,c("a_mQ", "b_mQ")], covariable=covariable, data_validation=data_validation, covariable_validation=covariable_validation)

  for (mb in 1:dim(data_validation)[2]){
    if (any(bound_mQ[,mb]>0)){
      bound_mQ[which(bound_mQ[,mb]>0),mb] <- 0
    }
    bound[,mb] <- fct_physical_equation(T500=bound_T500[,mb], Z500=bound_Z500[,mb], mQ=bound_mQ[,mb], Zs=data_Zs) # même Zs pour tous les membres
  }

  return(bound)
}
####################################################################




####################################################################
## Functions to plot the Q-Q plots ##

# Function for the Q-Q plot of one statistical model and the periods 1945-2014, 2015-2059 and 2060-2100
fct_qqplot_onemodel <- function(theoretical_data_train, data_transformed_train, theoretical_data_proj2059, data_transformed_proj2059, theoretical_data_proj2100, data_transformed_proj2100, title){
  # theoretical_data_train: vector
  # data_transformed_train: vector
  # theoretical_data_proj2059: vector
  # data_transformed_proj2059: vector
  # theoretical_data_proj2100: vector
  # data_transformed_proj2100: vector
  # title: character
  
  qq_train <- extRemes::qqplot(x=theoretical_data_train, y=data_transformed_train, regress=FALSE, make.plot=FALSE)
  qq_proj2059 <- extRemes::qqplot(x=theoretical_data_proj2059, y=data_transformed_proj2059, regress=FALSE, make.plot=FALSE)
  qq_proj2100 <- extRemes::qqplot(x=theoretical_data_proj2100, y=data_transformed_proj2100, regress=FALSE, make.plot = FALSE)
  
  limits <- range(c(qq_train$qdata$x,qq_train$qdata$y,qq_train$qdata$lower,qq_train$qdata$upper,qq_proj2059$qdata$x,qq_proj2059$qdata$y,qq_proj2059$qdata$lower,qq_proj2059$qdata$upper,qq_proj2100$qdata$x,qq_proj2100$qdata$y,qq_proj2100$qdata$lower,qq_proj2100$qdata$upper,0), na.rm=TRUE)
  
  plot(NA, NA, xlim=limits, ylim=limits, main=title, xlab="Theoretical quantiles", ylab="Sample quantiles")
  lines(qq_train$qdata$x, qq_train$qdata$lower, col="#8C510A", lty=4, lwd=1)
  lines(qq_train$qdata$x, qq_train$qdata$upper, col="#8C510A", lty=4, lwd=1)
  lines(qq_proj2059$qdata$x, qq_proj2059$qdata$lower, col="#0072B2", lty=4, lwd=1)
  lines(qq_proj2059$qdata$x, qq_proj2059$qdata$upper, col="#0072B2", lty=4, lwd=1)
  lines(qq_proj2100$qdata$x, qq_proj2100$qdata$lower, col="#009E73", lty=4, lwd=1)
  lines(qq_proj2100$qdata$x, qq_proj2100$qdata$upper, col="#009E73", lty=4, lwd=1)
  
  points(qq_train$qdata$x, qq_train$qdata$y, col="#8C510A", pch=16, cex=0.5)
  points(qq_proj2059$qdata$x, qq_proj2059$qdata$y, col="#0072B2", pch=16, cex=0.5)
  points(qq_proj2100$qdata$x, qq_proj2100$qdata$y, col="#009E73", pch=16, cex=0.5)
  
  abline(a=0, b=1, col="#E41A1C", lty=2, lwd=1)
  abline(h=0, col="#E41A1C", lty=1, lwd=1)
  abline(v=0, col="#E41A1C", lty=1, lwd=1)
}


# Function for the Q-Q plot of four statistical models and the periods 1945-2014, 2015-2059 and 2060-2100
fct_qqplot_4models <- function(data_validation, bound_model1, bound_model2, bound_model3, bound_model4copula, param_est){
  # data_validation: matrix with one row per year, one column per ensemble member
  # bound_model1: matrix with one row per year, one column per ensemble member
  # bound_model2: matrix with one row per year, one column per ensemble member
  # bound_model3: matrix with one row per year, one column per ensemble member
  # bound_model4copula: matrix with one row per year, one column per ensemble member
  # param_est: list of parameter for the four statistical models
  
  qgev_reparam <- function(p, beta, scale, shape){
    loc <- beta + (scale/shape)
    return(qgev(p, loc, scale, shape))
  }
  
  data_gev_train <- unlist(data_validation[96:165,2:100])
  data_gev_proj2059 <- unlist(data_validation[166:210,1:100])
  data_gev_proj2100 <- unlist(data_validation[211:251,1:100])
  
  
  # Model 1
  beta_mod1_train <- bound_model1[96:165,2:100]
  data_gev_transformed_mod1_train <- (data_gev_train-beta_mod1_train)/param_est$Model1[3]
  theoretical_mod1_train <- qgev_reparam(ppoints(length(data_gev_transformed_mod1_train)), beta=0, scale=1, shape=param_est$Model1[4])
  
  beta_mod1_proj2059 <- bound_model1[166:210,1:100]
  data_gev_transformed_mod1_proj2059 <- (data_gev_proj2059-beta_mod1_proj2059)/param_est$Model1[3]
  theoretical_mod1_proj2059 <- qgev_reparam(ppoints(length(data_gev_transformed_mod1_proj2059)), beta=0, scale=1, shape=param_est$Model1[4])
  
  beta_mod1_proj2100 <- bound_model1[211:251,1:100]
  data_gev_transformed_mod1_proj2100 <- (data_gev_proj2100-beta_mod1_proj2100)/param_est$Model1[3]
  theoretical_mod1_proj2100 <- qgev_reparam(ppoints(length(data_gev_transformed_mod1_proj2100)), beta=0, scale=1, shape=param_est$Model1[4])
  
  
  # Model 2
  beta_mod2_train <- bound_model2[96:165,2:100]
  data_gev_transformed_mod2_train <- (data_gev_train-beta_mod2_train)/param_est$Model2[3]
  theoretical_mod2_train <- qgev_reparam(ppoints(length(data_gev_transformed_mod2_train)), beta=0, scale=1, shape=param_est$Model2[4])
  
  beta_mod2_proj2059 <- bound_model2[166:210,1:100]
  data_gev_transformed_mod2_proj2059 <- (data_gev_proj2059-beta_mod2_proj2059)/param_est$Model2[3]
  theoretical_mod2_proj2059 <- qgev_reparam(ppoints(length(data_gev_transformed_mod2_proj2059)), beta=0, scale=1, shape=param_est$Model2[4])
  
  beta_mod2_proj2100 <- bound_model2[211:251,1:100]
  data_gev_transformed_mod2_proj2100 <- (data_gev_proj2100-beta_mod2_proj2100)/param_est$Model2[3]
  theoretical_mod2_proj2100 <- qgev_reparam(ppoints(length(data_gev_transformed_mod2_proj2100)), beta=0, scale=1, shape=param_est$Model2[4])
  
  
  # Model 3
  beta_mod3_train <- bound_model3[96:165,2:100]
  data_gev_transformed_mod3_train <- (data_gev_train-beta_mod3_train)/param_est$Model3[1]
  theoretical_mod3_train <- qgev_reparam(ppoints(length(data_gev_transformed_mod3_train)), beta=0, scale=1, shape=param_est$Model3[2])
  
  beta_mod3_proj2059 <- bound_model3[166:210,1:100]
  data_gev_transformed_mod3_proj2059 <- (data_gev_proj2059-beta_mod3_proj2059)/param_est$Model3[1]
  theoretical_mod3_proj2059 <- qgev_reparam(ppoints(length(data_gev_transformed_mod3_proj2059)), beta=0, scale=1, shape=param_est$Model3[2])
  
  beta_mod3_proj2100 <- bound_model3[211:251,1:100]
  data_gev_transformed_mod3_proj2100 <- (data_gev_proj2100-beta_mod3_proj2100)/param_est$Model3[1]
  theoretical_mod3_proj2100 <- qgev_reparam(ppoints(length(data_gev_transformed_mod3_proj2100)), beta=0, scale=1, shape=param_est$Model3[2])
  
  
  # Model 4 with copula
  beta_mod4copula_train <- bound_model4copula[96:165,2:100]
  data_gev_transformed_mod4copula_train <- (data_gev_train-beta_mod4copula_train)/param_est$Model4copula[5]
  theoretical_mod4copula_train <- qgev_reparam(ppoints(length(data_gev_transformed_mod4copula_train)), beta=0, scale=1, shape=param_est$Model4copula[6])
  
  beta_mod4copula_proj2059 <- bound_model4copula[166:210,1:100]
  data_gev_transformed_mod4copula_proj2059 <- (data_gev_proj2059-beta_mod4copula_proj2059)/param_est$Model4copula[5]
  theoretical_mod4copula_proj2059 <- qgev_reparam(ppoints(length(data_gev_transformed_mod4copula_proj2059)), beta=0, scale=1, shape=param_est$Model4copula[6])
  
  beta_mod4copula_proj2100 <- bound_model4copula[211:251,1:100]
  data_gev_transformed_mod4copula_proj2100 <- (data_gev_proj2100-beta_mod4copula_proj2100)/param_est$Model4copula[5]
  theoretical_mod4copula_proj2100 <- qgev_reparam(ppoints(length(data_gev_transformed_mod4copula_proj2100)), beta=0, scale=1, shape=param_est$Model4copula[6])
  
  
  par(mfrow=c(3,2))
  fct_qqplot_onemodel(theoretical_data_train=theoretical_mod1_train, data_transformed_train=data_gev_transformed_mod1_train, theoretical_data_proj2059=theoretical_mod1_proj2059, data_transformed_proj2059=data_gev_transformed_mod1_proj2059, theoretical_data_proj2100=theoretical_mod1_proj2100, data_transformed_proj2100=data_gev_transformed_mod1_proj2100, title="Model 1")
  fct_qqplot_onemodel(theoretical_data_train=theoretical_mod2_train, data_transformed_train=data_gev_transformed_mod2_train, theoretical_data_proj2059=theoretical_mod2_proj2059, data_transformed_proj2059=data_gev_transformed_mod2_proj2059, theoretical_data_proj2100=theoretical_mod2_proj2100, data_transformed_proj2100=data_gev_transformed_mod2_proj2100, title="Model 2")
  fct_qqplot_onemodel(theoretical_data_train=theoretical_mod3_train, data_transformed_train=data_gev_transformed_mod3_train, theoretical_data_proj2059=theoretical_mod3_proj2059, data_transformed_proj2059=data_gev_transformed_mod3_proj2059, theoretical_data_proj2100=theoretical_mod3_proj2100, data_transformed_proj2100=data_gev_transformed_mod3_proj2100, title="Model 3")
  fct_qqplot_onemodel(theoretical_data_train=theoretical_mod4copula_train, data_transformed_train=data_gev_transformed_mod4copula_train, theoretical_data_proj2059=theoretical_mod4copula_proj2059, data_transformed_proj2059=data_gev_transformed_mod4copula_proj2059, theoretical_data_proj2100=theoretical_mod4copula_proj2100, data_transformed_proj2100=data_gev_transformed_mod4copula_proj2100, title="Model 4 with copula")
  plot.new()
  legend("center", title = " Validation data over:", legend = c("1945-2014", "2015-2059", "2060-2100", "", "95% confidence bands", "1-1 line", "Upper bound"), col = c("#8C510A", "#0072B2", "#009E73", NA, "black", "#E41A1C", "#E41A1C"), pch = c(16, 16, 16, NA, NA, NA, NA), lty = c(NA, NA, NA, NA, 4, 2, 1), lwd = c(NA, NA, NA, NA, 1, 1, 1), cex = 1.5, title.col = "black", text.col = "black", , title.adj = 0)
}
####################################################################

