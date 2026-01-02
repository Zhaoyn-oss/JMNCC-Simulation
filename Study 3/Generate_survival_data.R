library(tidyr)
library(dplyr)
library(nlme)
library(survival)
library(JM)
library(statmod) 
library(mvQuad)
library(lme4)
library(stringr)
library(numDeriv)
library(mvtnorm)
library(future.apply)

dir0 <-"~/Study 3" 
setwd(dir0) 
source("Survival_simulation.R")

# load longitudinal measurements and metadata
load(file = "Simulation_Results/Data/spiked_absolute_abundance.RData")
load(file = "Simulation_Results/Data/metadata.RData")

###################parameters setting in survival model###################### 
log.lambda <- list(c(-6, -5, -6), c(-6, -4, -4))  
alpha <- 0.3  # sub-survival model parameter 
num.ncc <- 1   # control-to-case ratio
par <- data <- list() 
 
for(i in 1:length(Xs.list)){
  set.seed(i)
  Xs <- Xs.list[[i]]
  new.Xs <- apply(Xs, 2, function(x){
    x[x!=0] <- log(x[x!=0])
    return(x)
  })
  
  metadata <- metadata.list[[i]]
  beta1 <- beta2 <- rep(0, ncol(Xs))
  id <- which(colMeans(Xs!=0)>0.1)
  num.feature <- length(id)
  sig.taxa <- round(0.1*num.feature)
  id.beta1 <- sample(id, sig.taxa, replace = FALSE)
  id.beta2 <- sample(id, sig.taxa, replace = FALSE)
  beta1[id.beta1] <- 0.5 
  beta2[id.beta2] <- -0.5
 
  par[[i]] <- list(num.ncc=num.ncc, 
              log.lambda=log.lambda, 
              alpha=alpha, 
              beta1=beta1,  
              beta2=beta2) 
 
  data[[i]] <- Data_synthetic(par=par[[i]], metadata=metadata, biodata=new.Xs, nsub.stop=400) 
  print(i)
}

save(par, file=paste0("Simulation_Results/Data/SparseDOSSA2_",num.ncc, "/" , "true_par",  ".RData"))
save(data, file = paste0("Simulation_Results/Data/SparseDOSSA2_", num.ncc, "/", "SimulateData", ".RData"))
 