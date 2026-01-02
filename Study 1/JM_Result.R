dir0 <-"~/Study 1" 
setwd(dir0) 
 
library(JM)
library(tidyr)
library(doParallel)
source("JM_function.R")
 
n <- 8000        # the number of full cohort
M <- 1000       # repeat times
nc <- 1     # match number
beta.1 <- 0
beta.2 <- 0.1
log.lambda.1 <- -5   
log.lambda.2 <- -4   
beta.g <- -0.2
b1 <- 0.1
log.sigma.eps <- 0
log.sigma.b0 <- log(sqrt(2))
 
beta <- seq(0, 0.3, 0.01)

for(beta.2 in beta){
  dir <- paste0("/Simulation Results/JM","/JM_", nc,"_", beta.1, "_all","/JM_", nc, "_", beta.1, "_", beta.2, ".RData") 
  tru <- c(log.sigma.b0, b1, log.sigma.eps, beta.g, log.lambda.1, log.lambda.2, beta.1, beta.2)
  load(file=paste0(dir0, "/Simulation Data/data_",nc, "_", beta.1, "_", beta.2, ".RData"))
  
  re.function <- function(re, tru, x){
    data <- re[[x]] 
    re <- JM(data, tru)
    return(re)
  }
  
  dir.data <- paste0(dir0, dir)
  if(file.exists(dir.data)){
    load(file=dir.data)
    id <- (length(res_jm)+1):(length(res_jm)+5)
  }else{
    res_jm <- NULL
    id <- 1:5
  }
   
  while(max(id)<=M){
    
    tryCatch({
      
      cores <- detectCores()
      cl <- makeCluster(5)
      registerDoParallel(cl)
      res <- foreach(i = id) %dopar% {
        library(tidyr) 
        library(JM)
        re.function(re, tru, i)
      }
      stopCluster(cl)
      
      for(i in 1:length(id)){
        j <- id[i]
        res_jm[[j]] <- res[[i]] 
      }    
      
      save(res_jm, file=paste0(dir0, dir))
      
    }, error = function(e) {
      
      for(j in id){
        res_jm[[j]] <- re.function(re, tru,j)
        save(res_jm, file=paste0(dir0,dir))
        print(j)
      }
      
    })
    id <- id+5
  }
}
