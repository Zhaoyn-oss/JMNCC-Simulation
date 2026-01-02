dir0 <-"~/Study 1" 
setwd(dir0) 

library(survival)
library(tidyr)
source("CLR_function.R")
 
n <- 8000        # the number of full cohort
M <- 1000       # repeat times
nc <- 3      # match number
beta.1 <- 0.1
beta.2 <- 0.1
log.lambda.1 <- -5   
log.lambda.2 <- -4   
beta.g <- -0.2
b1 <- 0.1
log.sigma.eps <- 0
log.sigma.b0 <- log(sqrt(2))
beta <- seq(0, 0.3, 0.01)

for(beta.2 in beta){
  #dir <- paste0("/Simulation Results/CLR","/CLR_", nc,"_", beta.1, "_all","/CLR_", nc, "_", beta.1, "_", beta.2, ".RData") 
  dir <- paste0("/Simulation Results/CLR","/CLR_", nc,"_","all","_", beta.2, "/CLR_", nc, "_", beta.1, "_", beta.2, ".RData") 
  tru <- c(log.sigma.b0, b1, log.sigma.eps, beta.g, log.lambda.1, log.lambda.2, beta.1, beta.2)
  load(file=paste0(dir0, "/Simulation Data/data_",nc, "_", beta.1, "_", beta.2, ".RData")) #load simulation dataset
  
  re.function <- function(re, x){
    data <- re[[x]] 
    re <- CLR(data)
    return(re)
  }
  
  dir.data <- paste0(dir0, dir)
  if(file.exists(dir.data)){
    load(file=dir.data)
    id <- (length(res_clr)+1):(length(res_clr)+5)
  }else{
    res_clr <- NULL
    id <- 1:5
  }
  
  while(max(id)<=M){
    
    tryCatch({
      
      library(doParallel)
      cores <- detectCores()
      cl <- makeCluster(5)
      registerDoParallel(cl)
      res <- foreach(i = id) %dopar% {
        library(survival)
        library(tidyr)
        re.function(re, i)
      }
      stopCluster(cl)
      
      
      for(i in 1:length(id)){
        j <- id[i]
        res_clr[[j]] <- res[[i]] 
      }    
      
      save(res_clr, file=dir.data)
      
    }, error = function(e) {
      
      for(j in id){
        res_clr[[j]] <- re.function(re,j)
        save(res_clr, file=dir.data)
        print(j)
      }
    })
     
    id <- id+5
  }
}
