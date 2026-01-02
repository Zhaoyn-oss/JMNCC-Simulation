rm(list=ls()); gc()
beta1 <- 0.1
beta2 <- 0.1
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
 

dir0 <-"~/Study 2" 
setwd(dir0) 

# load data
obs.data <- readRDS(file = paste0("Simulation_Results/Data/", "Obs_Data", "_", beta1,"_", beta2, ".rds")) 
cc.data <- readRDS(file = paste0("Simulation_Results/Data/", "NCC_Data", "_", beta1,"_", beta2, ".rds"))
############################################################
file <- paste0("Simulation_Results/", "JMncc_", beta1, "_", beta2, "_", nc, ".rds")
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
  
  lmeObject.cc <- tryCatch({
    lme(obs.value~sample.time, random = ~ 1+sample.time|subject, data=cc.obsdata)
  }, error = function(e) { 
    lme(obs.value~sample.time, random = ~ 1|subject, data=cc.obsdata)
  }) 
  cc.surdata.long <- crLong(data = cc.surdata, statusVar="event", censLevel = 1, 
                            nameStrata = "CR", nameStatus = "comp.event") 
  survObject.cc <- coxph(Surv(sample.time, comp.event) ~ gender+strata(CR), data = cc.surdata.long, x = TRUE) 
  
  JM.ncc <- tryCatch({ 
    jointModel(
      lmeObject = lmeObject.cc,
      survObject = survObject.cc,
      timeVar = "sample.time",
      method = "spline-PH-GH",
      CompRisk = TRUE,
      interFact = list(value = ~ CR, data = cc.surdata.long))}, error=function(e){
        return(NA)
      }) 
  
  if (is.na(JM.ncc)[1]) {
    result <- NA
  } else {
    summ.cc <- summary(JM.ncc) 
    var.cc  <- vcov(JM.ncc)
    
    est_main <- rbind(
      summ.cc$`CoefTable-Long`[, c(1, 2, 4)],
      summ.cc$`CoefTable-Event`[1:2, c(1, 2, 4)]
    )
    
    beta_sum  <- summ.cc$`CoefTable-Event`[2, 1] + summ.cc$`CoefTable-Event`[3, 1]
    beta_var  <- var.cc[5, 5] + var.cc[6, 6] + 2 * var.cc[5, 6]
    beta_se   <- sqrt(beta_var)
    beta_pval <- 1 - pchisq((beta_sum / beta_se)^2, 1) 
    beta2 <- c(beta_sum, beta_se, beta_pval)
    
    result <- rbind(est_main, beta2)
  } 
  return(result) 
  
}

###############################

library(parallel)
BATCH_SIZE <- 2
N_CORES <- 2
ids_to_run <- (J+1):M   #par 
batch_list <- split(ids_to_run, ceiling(seq_along(ids_to_run)/BATCH_SIZE))

for(batch_ids in batch_list){
  batch_results <- mclapply(batch_ids, function(i) process_one(i), mc.cores = N_CORES) 
  print(batch_ids)
  print(paste0("JMncc_", nc)) 
  for(j in seq_along(batch_ids)){
    results[[batch_ids[j]]] <- batch_results[[j]]
  } 
}
saveRDS(results, file = file, compress = "xz")

