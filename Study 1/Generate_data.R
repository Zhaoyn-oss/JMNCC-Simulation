dir0 <-"~/Study 1" 
setwd(dir0) 

library(tidyr)
library(MASS)
library(multipleNCC)
source("Simudata_function.R")

# Note beta.1*b1>0 and beta2*b1>0

n <- 8000        # the number of full cohort
M <- 1000     # repeat times
nc <- 1         # match number
beta.1 <- 1e-4
beta.2 <- 1e-4    # the odd parameter for second phase
log.lambda.1 <- -5   
log.lambda.2 <- -4   
beta.g <- -0.2
b1 <- 0.1
log.sigma.eps <- 0
log.sigma.b0 <- log(sqrt(2))

beta <- seq(0.01, 0.09, 0.01)

for(beta.2 in beta){
  
  tru <- c(log.sigma.b0, b1, log.sigma.eps, beta.g, log.lambda.1, log.lambda.2, beta.1, beta.2)
  para <- list(n=n, nc=nc, log.sigma.eps=log.sigma.eps, log.sigma.b0=log.sigma.b0, beta.1=beta.1, beta.2=beta.2,
               log.lambda.1=log.lambda.1, log.lambda.2=log.lambda.2, beta.g=beta.g, b1=b1)
  
  re.function <- function(x){
    
    data <- simudata(para)
    
    return(data)
  }
  
  data <- re.function(1)
  full.data <- data$full.data
  table(full.data$y)
  
  cc.data <- data$cc.data
  table(cc.data$y)
  
  library(doParallel)
  cores <- detectCores()
  cl <- makeCluster(4)
  registerDoParallel(cl)
  re <- foreach(i = 1:M) %dopar% {
    library(tidyr)
    library(MASS)
    library(multipleNCC)
    re.function(i)
  }
  stopCluster(cl)
  
#  re <- list()
#  for(i in 1:M){
#    re[[i]] <- re.function(i)  
#    gc()
#  }
  
  save(re, file=paste0(dir0, "/Simulation Data/data_",nc, "_", beta.1, "_", beta.2, ".RData"))
}


#



 