M <-  100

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
library(JMNCC)

dir0 <-"~/Study 3" 
setwd(dir0) 
source("Piecewise.fit.R")
source("JM_NCC_piecewise.R")

# load data
load(file = "Simulation_Results/Data/spiked_absolute_abundance.RData")
load(file = "Simulation_Results/Data/metadata.RData")

# for m=1
load(file = "Simulation_Results/Data/SparseDOSSA2_1/SimulateData.RData") 
file <- paste0("Simulation_Results/SparseDOSSA2_1/", "fjm_SparseDOSSA2",".rds")
if(file.exists(file)){
  results <- readRDS(file=file) 
  J <- length(results)
}else{
  results <- list()
  J <- 0
}
data.list <- data
res.each <- function(i){
  Xs <- Xs.list[[i]]
  new.Xs <- apply(Xs, 2, function(x){
    x[x!=0] <- log(x[x!=0])
    return(x)
  })
  metadata <- metadata.list[[i]]
  data <- data.list[[i]]
  id <- which(colMeans(Xs!=0)>0.1)
  new.Xs <- new.Xs[, id]
   
  results <- lapply(1:ncol(new.Xs), function(j){
    obs.data <- metadata
    obs.data$obs.value <- new.Xs[, j]
    ##############################
    full.obsdata <- obs.data
    remove(obs.data); gc()
    full.surdata <- data$sur.data
    colnames(full.surdata)[colnames(full.surdata)=="sur.time"] <- "sample.time" 
    cc.surdata <- data$cc.data
    cc.obsdata <- full.obsdata[full.obsdata$subject %in% cc.surdata$subject, ]
    colnames(cc.surdata)[colnames(cc.surdata)=="sur.time"] <- "sample.time"
    full.surdata$event[!full.surdata$event %in% c(2, 3)] <- 1
    cc.surdata$event[!cc.surdata$event %in% c(2, 3)] <- 1
    full.obsdata[!full.obsdata$subject %in% cc.obsdata$subject, "obs.value"] <- NA
    
    full.surdata$weights <- 1
    full.surdata$delta <- full.surdata$event
    full.surdata$delta[full.surdata$delta==1] <- 0
    full.surdata$delta[full.surdata$delta==2] <- 1
    full.surdata$delta[full.surdata$delta==3] <- 2 
    
    cc.surdata$delta <- cc.surdata$event  
    cc.surdata$delta[cc.surdata$delta==1] <- 0
    cc.surdata$delta[cc.surdata$delta==2] <- 1
    cc.surdata$delta[cc.surdata$delta==3] <- 2
    ###############fJM#######################  
    full.surdata[!full.surdata$subject %in% cc.surdata$subject, "event"] <- 1 # control for all non-NCC subjects
    full.surdata[!full.surdata$subject %in% cc.surdata$subject, "delta"]<- 0
    full.surdata.long <- crLong(data = full.surdata, statusVar="event", censLevel = 1, 
                                nameStrata = "CR", nameStatus = "comp.event")  
    
    obsObject.full <- lmer(obs.value~sample.time+(1|subject), data=full.obsdata) 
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
  }) 
  
  return(results)
} # for each dataset

##############################################
library(parallel)
BATCH_SIZE <- 2
N_CORES <- 2
ids_to_run <- (J+1):M
batch_list <- split(ids_to_run, ceiling(seq_along(ids_to_run)/BATCH_SIZE))

for(batch_ids in batch_list){
  batch_results <- mclapply(batch_ids, function(i) res.each(i), mc.cores = N_CORES) 
  print(batch_ids)
  print("fjm_real")
  for(j in seq_along(batch_ids)){
    results[[batch_ids[j]]] <- batch_results[[j]]
  }  
}
saveRDS(results, file = file, compress = "xz")

