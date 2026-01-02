rm(list=ls()); gc()
beta1 <- 0.1
beta2 <- 0.1
nc <- 1  # control to case ratio m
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
library(numDeriv)
library(mvtnorm)
library(JMNCC)

dir0 <-"~/Study 2" 
setwd(dir0) 
source("Piecewise.fit.R")
source("JM_NCC_piecewise.R")

# load dataset
obs.data <- readRDS(file = paste0("Simulation_Results/Data/", "Obs_Data", "_", beta1,"_", beta2, ".rds")) 
cc.data <- readRDS(file = paste0("Simulation_Results/Data/", "NCC_Data", "_", beta1,"_", beta2, ".rds"))

file <- paste0("Simulation_Results/", "wJM.ncc_", beta1, "_", beta2, "_", nc, ".rds")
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
  colnames(cc.surdata)[colnames(cc.surdata)=="sur.time"] <- "sample.time" 
  cc.surdata$event[!cc.surdata$event %in% c(2, 3)] <- 1
  cc.obsdata <- cc.obsdata[cc.obsdata$subject %in% cc.surdata$subject, ]

  cc.surdata$delta <- cc.surdata$event  
  cc.surdata$delta[cc.surdata$delta==1] <- 0
  cc.surdata$delta[cc.surdata$delta==2] <- 1
  cc.surdata$delta[cc.surdata$delta==3] <- 2 
  
  obsObject.cc <- lmer(obs.value~sample.time+(1+sample.time|subject), data=cc.obsdata)
  if(isSingular(obsObject.cc)) obsObject.cc <- lmer(obs.value~sample.time+(1|subject), data=cc.obsdata) 
  obsObject.cc <- get.obsObject(obsObject.cc, cc.obsdata)
  cc.surdata.long <- crLong(data = cc.surdata, statusVar="event", censLevel = 1, 
                            nameStrata = "CR", nameStatus = "comp.event")
  survObject.cc <- coxph(Surv(sample.time, comp.event) ~ gender+strata(CR), data = cc.surdata.long, x = TRUE)
  wJM.ncc <- tryCatch({
    JM.NCC(obsObject=obsObject.cc, survObject=survObject.cc, 
         timeVar = "sample.time", deltaVar="delta", weightsVar ="weights", 
         CompRisk=TRUE, interFact = list(value = ~ CR, data = cc.surdata.long))
  }, error = function(e) { 
    return(NA)  
  })
  
  return(wJM.ncc)
} 
 
############################### 
par <- (J+1):M
library(parallel)
library(future.apply)
BATCH_SIZE <- 2
N_CORES <- 2
ids_to_run <- par
batch_list <- split(ids_to_run, ceiling(seq_along(ids_to_run)/BATCH_SIZE))

for(batch_ids in batch_list){
  plan(multisession, workers = N_CORES) 
  options(future.globals.maxSize = 10 * 1024^3) 
  batch_results <- future_lapply(batch_ids, process_one) 
  print(batch_ids)
  
  for(j in seq_along(batch_ids)){
    results[[batch_ids[j]]] <- batch_results[[j]]
  }
}
saveRDS(results, file = file, compress = "xz")
 
