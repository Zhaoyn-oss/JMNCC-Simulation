dir0 <-"~/Study 1" 
setwd(dir0) 
 
source('cohort.mle.R')
source('full.mle.R')
source('weight.mle.R')
source('unweight.mle.R')
source("Full_Wt_function.R")

n <- 8000        # the number of full cohort
M <- 1000        # repeat times
nc <- 3       # match number
beta.1 <- 0.1
beta.2 <- 0.1    # the odd parameter for second phase
log.lambda.1 <- -5   
log.lambda.2 <- -4   
beta.g <- -0.2
b1 <- 0.1
log.sigma.eps <- 0
log.sigma.b0 <- log(sqrt(2))

beta <- seq(0, 0.3, 0.01)

for(beta.1 in beta){
  #dir <- paste0("/Simulation Results/Full_Wt","/Full_wt_", nc,"_", beta.1, "_all","/Full_Wt_", nc, "_", beta.1, "_", beta.2, ".RData") 
  dir <- paste0("/Simulation Results/Full_Wt","/Full_wt_", nc,"_","all","_", beta.2, "/Full_Wt_", nc, "_", beta.1, "_", beta.2, ".RData") 
  load(file=paste0(dir0, "/Simulation Data/data_",nc, "_", beta.1, "_", beta.2, ".RData"))
  tru <- c(log.sigma.b0, b1, log.sigma.eps, beta.g, log.lambda.1, log.lambda.2, beta.1, beta.2)
  p.ini <- tru
  
  re.function <- function(re, tru, p.ini, m=20, x){
     data <- re[[x]]
     re <- full_wt(data, tru, p.ini, m=20)
    return(re)
  }
  
  dir.data <- paste0(dir0, dir) 
  if(file.exists(dir.data)){
    load(file=dir.data)
    id <- (length(res_full_wt)+1):(length(res_full_wt)+5)
  }else{
    res_full_wt <- NULL
    id <- 1:5
  }
   
  while(max(id)<=M){
    
    tryCatch({
      
      library(doParallel)
      cores <- detectCores()
      cl <- makeCluster(5)
      registerDoParallel(cl)
      res <- foreach(i = id) %dopar% {
        source('cohort.mle.R')
        source('full.mle.R')
        source('weight.mle.R')
        source('unweight.mle.R')
        source("Full_Wt_function.R")
        re.function(re, tru, p.ini, m=20, i)
      }
      stopCluster(cl) 
      
      for(i in 1:length(id)){
        j <- id[i]
        res_full_wt[[j]] <- res[[i]] 
      }    
      
      save(res_full_wt, file=dir.data)
      
    }, error = function(e) {
      
      for(j in id){
        res_full_wt[[j]] <- re.function(re, tru, p.ini, m=20, j)
        save(res_full_wt, file=dir.data)
        print(j)
      }
    })
    
    id <- id+5
  }

}

