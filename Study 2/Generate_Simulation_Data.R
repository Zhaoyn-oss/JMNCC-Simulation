beta1 <- 0
beta2 <- 0
M <- 100

library(tidyr)
library(dplyr)
library(nlme)
library(survival)
library(JM)
library(statmod)
library(glmmTMB)
library(mvQuad)
library(lme4)
library(stringr) 
library(parallel)

dir0 <-"~/Study 2" 
setwd(dir0) 
source("SyntheticData_linearmodel.R")
################################################################################
# parameters setup
n <- 8000        # the number of full cohort  
beta <- c(beta1, beta2) # the odd parameter for second phase
log.lambda <- list(c(-5, -4, -2), c(-4, -3, -2)) 
alpha <- 0.3 
gamma0 <- 0.2
gamma <- 0.8
log.sigma.eps <- 0
log.sigma.b0 <- log(sqrt(1.2))
log.sigma.b1 <- log(sqrt(1.5))
rho.b0b1 <- 0.5
 
################################################################################
generate_data <- function(i){
  set.seed(i)
  # m=1
  para1 <- list(n=n, nc=1, gamma0=gamma0, gamma=gamma, log.sigma.b0=log.sigma.b0, log.sigma.b1=log.sigma.b1,
                rho.b0b1=rho.b0b1, log.sigma.eps=log.sigma.eps, log.lambda=log.lambda, beta=beta, alpha=alpha)  
  data1 <- simudata(para1, nsub.stop=400)
  # m= 3
  para2 <- list(n=n, nc=3, gamma0=gamma0, gamma=gamma, log.sigma.b0=log.sigma.b0, log.sigma.b1=log.sigma.b1,
                rho.b0b1=rho.b0b1, log.sigma.eps=log.sigma.eps, log.lambda=log.lambda, beta=beta, alpha=alpha)
  data2 <- simudata(para2, nsub.stop=400)
  # m= 5
  para3 <- list(n=n, nc=5, gamma0=gamma0, gamma=gamma, log.sigma.b0=log.sigma.b0, log.sigma.b1=log.sigma.b1,
                rho.b0b1=rho.b0b1, log.sigma.eps=log.sigma.eps, log.lambda=log.lambda, beta=beta, alpha=alpha)
  data3 <- simudata(para3, nsub.stop=400)
  
  obs.data <- list(nc1=data1$obs.data, nc3=data2$obs.data, nc5=data3$obs.data) 
  sur.data <- list(nc1=data1$sur.data, nc3=data2$sur.data, nc5=data3$sur.data) 
  cc.data <- list(nc1=data1$cc.data, nc3=data2$cc.data, nc5=data3$cc.data)
  
  res <- list(obs=obs.data, sur=sur.data, cc=cc.data)
  
  return(res)
}

result_list <- mclapply(1:M, generate_data, mc.cores = 5) 
obs.data <- lapply(result_list, function(x) x$obs)
sur.data <- lapply(result_list, function(x) x$sur)
cc.data  <- lapply(result_list, function(x) x$cc)

saveRDS(obs.data, file = paste0("Simulation_Results/Data/", "Obs_Data", "_", beta1,"_", beta2, ".rds"), compress = "xz")
saveRDS(sur.data, file = paste0("Simulation_Results/Data/", "Sur_Data", "_", beta1,"_", beta2, ".rds"), compress = "xz")
saveRDS(cc.data,  file = paste0("Simulation_Results/Data/", "NCC_Data", "_", beta1,"_", beta2, ".rds"), compress = "xz")
