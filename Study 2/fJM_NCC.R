rm(list=ls()); gc()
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
library(numDeriv)
library(mvtnorm)
library(JMNCC)

dir0 <-"~/Study 2" 
setwd(dir0)  

source("Piecewise.fit.R")
source("JM_NCC_piecewise.R")
############################################################
obs.data <- readRDS(file = paste0("Simulation_Results/Data/", "Obs_Data", "_", beta1,"_", beta2, ".rds"))
sur.data <- readRDS(file = paste0("Simulation_Results/Data/", "Sur_Data", "_", beta1,"_", beta2, ".rds"))
cc.data <- readRDS(file = paste0("Simulation_Results/Data/", "NCC_Data", "_", beta1,"_", beta2, ".rds"))

file <- paste0("Simulation_Results/", "fJM.ncc_", beta1, "_", beta2, "_", nc, ".rds")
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
      full.surdata <- sur.data[[i]][[1]]
      cc.surdata <- cc.data[[i]][[1]] 
    }
    if(nc==3){
      full.obsdata <- obs.data[[i]][[2]] 
      full.surdata <- sur.data[[i]][[2]]
      cc.surdata <- cc.data[[i]][[2]] 
    }
    if(nc==5){
      full.obsdata <- obs.data[[i]][[3]] 
      full.surdata <- sur.data[[i]][[3]]
      cc.surdata <- cc.data[[i]][[3]] 
    }
    
    colnames(full.surdata)[colnames(full.surdata)=="sur.time"] <- "sample.time" 
    full.surdata$event[!full.surdata$event %in% c(2, 3)] <- 1  
    
    cc.obsdata <- full.obsdata[full.obsdata$subject %in% cc.surdata$subject, ]
    colnames(cc.surdata)[colnames(cc.surdata)=="sur.time"] <- "sample.time" 
    cc.surdata$event[!cc.surdata$event %in% c(2, 3)] <- 1
    
    full.surdata$weights <- 1 
    full.surdata$delta <- full.surdata$event
    full.surdata$delta[full.surdata$delta==1] <- 0
    full.surdata$delta[full.surdata$delta==2] <- 1
    full.surdata$delta[full.surdata$delta==3] <- 2
  
    cc.surdata$delta <- cc.surdata$event  
    cc.surdata$delta[cc.surdata$delta==1] <- 0
    cc.surdata$delta[cc.surdata$delta==2] <- 1
    cc.surdata$delta[cc.surdata$delta==3] <- 2
    
    #####################fJM.NCC################### 
    full.surdata[!full.surdata$subject %in% cc.surdata$subject, "event"] <- 1 # control for all non-NCC subjects
    full.surdata[!full.surdata$subject %in% cc.surdata$subject, "delta"]<- 0
    full.surdata.long <- crLong(data = full.surdata, statusVar="event", censLevel = 1, 
                                nameStrata = "CR", nameStatus = "comp.event") 
    full.obsdata[!full.obsdata$subject %in% cc.obsdata$subject, "obs.value"] <- NA
    
    obsObject.full <- lmer(obs.value~sample.time+(1+sample.time|subject), data=full.obsdata)
    if(isSingular(obsObject.full)) obsObject.full <- lmer(obs.value~sample.time+(1|subject), data=full.obsdata) 
    obsObject.full <- get.obsObject(obsObject.full, full.obsdata)
    survObject.full <- coxph(Surv(sample.time, comp.event) ~ gender+strata(CR), data = full.surdata.long, x = TRUE)
    
    fJM.ncc <- tryCatch({
      JM.NCC(obsObject=obsObject.full, survObject=survObject.full, 
                                timeVar = "sample.time", deltaVar="delta", weightsVar ="weights", 
                                CompRisk=TRUE, interFact = list(value = ~ CR, data = full.surdata.long)) 
    }, error=function(e){
      return(NA)  
    })
      
    return(fJM.ncc)
  } 
 
###############################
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
saveRDS(results, file = file, compress = "xz")

