beta1 <- 0
beta2 <- 0 
nc <- 1
M <- 1000

library(tidyr)
library(dplyr)
library(nlme)
library(survival)
library(JM)
library(statmod) 
library(mvQuad)
library(lme4)
library(stringr) 

dir0 <-"~/Study 2" 
setwd(dir0) 

# load data
obs.data <- readRDS(file = paste0("Simulation_Results/Data/", "Obs_Data", "_", beta1,"_", beta2, ".rds")) 
cc.data <- readRDS(file = paste0("Simulation_Results/Data/", "NCC_Data", "_", beta1,"_", beta2, ".rds"))

file <- paste0("Simulation_Results/", "CLR_", beta1, "_", beta2, "_", nc, ".rds")
if(file.exists(file)){
  results <- readRDS(file=file) 
  J <- length(results)
}else{
  results <- list()
  J <- 0
} 

process_one <- function(i){ 
  if(nc==1){
    full.obsdata <- obs.data[[i]][[1]] 
    cc.surdata <- cc.data[[i]][[1]] 
  }
  if(nc==3){
    full.obsdata <- obs.data[[i]][[2]] 
    cc.surdata <- cc.data[[i]][[2]] 
  }
  if(nc==5){
    full.obsdata <- obs.data[[i]][[3]] 
    cc.surdata <- cc.data[[i]][[3]] 
  }
   
  cc.obsdata <- full.obsdata[full.obsdata$subject %in% cc.surdata$subject, ]
  
  clr.obsdata <- merge(cc.obsdata, cc.surdata, by=c("subject","gender"), all=TRUE)
  clr.surdata <- clr.obsdata[, c("subject", "obs.value")] %>% 
    group_by(subject) %>%
    summarise(mean.value=mean(obs.value, na.rm=TRUE)) %>%
    ungroup()
  clr.surdata <- merge(clr.surdata, cc.surdata, by="subject", all=TRUE)
  # event 1 and 2 for CLR 
  clr.surdata1 <- clr.surdata[clr.surdata$event %in% c(1, 2), ]
  clr.surdata1$event[clr.surdata1$event==1] <- 0
  clr.surdata1$event[clr.surdata1$event==2] <- 1
  clr.cc1 <- summary(clogit(event ~ mean.value + strata(match_set), data = clr.surdata1))
  # event 1 and 3 for CLR 
  clr.surdata2 <- clr.surdata[clr.surdata$event %in% c(1, 3), ]
  clr.surdata2$event[clr.surdata2$event==1] <- 0
  clr.surdata2$event[clr.surdata2$event==3] <- 1
  clr.cc2 <- summary(clogit(event ~ mean.value + strata(match_set), data = clr.surdata2))
 
  res <- list(clr.cc1=clr.cc1, clr.cc2=clr.cc2)
  return(res)
}

######################
library(parallel)

BATCH_SIZE <- 2
N_CORES <- 2
ids_to_run <- (J+1):M
batch_list <- split(ids_to_run, ceiling(seq_along(ids_to_run)/BATCH_SIZE))

for(batch_ids in batch_list){
  batch_results <- mclapply(batch_ids, function(i) process_one(i), mc.cores = N_CORES) 
  print(batch_ids) 
  for(j in seq_along(batch_ids)){
    results[[batch_ids[j]]] <- batch_results[[j]]
  } 
}
save(results, file = file)



