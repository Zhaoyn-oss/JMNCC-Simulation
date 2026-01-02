dir0 <-"~/Study 3" 
setwd(dir0) 

library(SparseDOSSA2)
library(tidyr)
library(dplyr)
library(JM)
library(lmerTest)
library(future.apply)

#----Step1:SparseDOSSA2 to generate baseline observation dataset-------- 
num.subject <- 8000
num.feature <- 100
base.sim <- SparseDOSSA2::SparseDOSSA2(template = "Tool", 
                                  n_sample = num.subject, 
                                  new_features = TRUE, 
                                  n_feature = num.feature,
                                  spike_metadata = "none" ,
                                  verbose = FALSE) 
base.Xs <- base.sim$simulated_matrices$a_spiked # spiked-in absoulte abundance
base.Xs <- t(base.Xs) %>% as.data.frame()

#----Step2: generate longitudinal observation using zero-inflated logNormal-----
M <- 100
sample.time <- seq(0, 0.4, 0.1)
num.t <- length(sample.time)
num.sample <- num.subject*num.t
stat.data <- apply(base.Xs, 2, function(x){
  id <- which(x!=0)
  p.zero <- mean(x==0, na.rm=TRUE)
  x[id] <- log(x[id])
  mean.nonzero <- mean(x[id], na.rm=TRUE) 
  sd.nonzero <- sd(x[id], na.rm=TRUE) 
  res <- c(p.zero=p.zero,
           mean.nonzero=mean.nonzero,
           sd.nonzero=sd.nonzero)
  return(res)
})
stat.data <- t(stat.data) %>% as.data.frame() # statistical for each feature

Xs.list <- metadata.list <- list()
for(i in 1:M){
  set.seed(i)
  # for each feature, generate longitudinal observation
  data.template <- lapply(1:num.feature, function(j){
    zero.pre <- stat.data$p.zero[j] 
    mean.taxa <- stat.data$mean.nonzero[j]+0.8*rep(sample.time, times=num.subject)+
      rep(rnorm(num.subject, mean = 0, sd=sqrt(1.2)), each=num.t) +
      rnorm(num.sample, mean=0, sd=1)   # for each sample
    sd.taxa <- stat.data$sd.nonzero[j]
    
    res <- rep(0, num.sample)
    id <- which(runif(num.sample) >= zero.pre)
    if(length(id) > 0) res[id] <- exp(rnorm(length(id), mean = mean.taxa, sd=sd.taxa))
    return(res)
  })
  Xs.list[[i]] <- do.call(cbind, data.template)
  rownames(Xs.list[[i]]) <- paste0("sample", 1:num.sample)
  colnames(Xs.list[[i]]) <- rownames(stat.data) 
  
  metadata.list[[i]] <- data.frame(subject=rep(paste0("subject", 1:num.subject), each=num.t), 
                                   sample=paste0("sample", 1:num.sample), 
                                   sample.time=rep(sample.time, times=num.subject), 
                                   gender=rep(sample(c(0, 1), size=num.subject, replace = TRUE), each=num.t))
  
  print(i)
}

save(Xs.list, file = "Simulation_Results/Data/spiked_absolute_abundance.RData")
save(metadata.list, file = "Simulation_Results/Data/metadata.RData")

