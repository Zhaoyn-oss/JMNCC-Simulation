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

dir0 <-"~/Study 3" 
setwd(dir0) 

# load data
load(file = "Simulation_Results/Data/spiked_absolute_abundance.RData")
load(file = "Simulation_Results/Data/metadata.RData")

# for m=1
load(file = "Simulation_Results/Data/SparseDOSSA2_1/SimulateData.RData") 
file <- paste0("Simulation_Results/SparseDOSSA2_1/", "JMncc_SparseDOSSA2",".rds")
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
   
  each.taxon <- function(j){
    # construct obs.data
    obs.data <- metadata
    obs.data$obs.value <- new.Xs[, j]
    ##############################
    full.obsdata <- obs.data
    remove(obs.data); gc()
    full.surdata <- data$sur.data 
    cc.surdata <- data$cc.data
    cc.obsdata <- full.obsdata[full.obsdata$subject %in% cc.surdata$subject, ]
    colnames(full.surdata)[colnames(full.surdata)=="sur.time"] <- "sample.time" 
    colnames(cc.surdata)[colnames(cc.surdata)=="sur.time"] <- "sample.time"
    cc.surdata$event[!cc.surdata$event %in% c(2, 3)] <- 1
    
    lmeObject.cc <- lme(obs.value~sample.time, random = ~ 1|subject, data=cc.obsdata, control = lmeControl(opt = "optim"))
    cc.surdata.long <- crLong(data = cc.surdata, statusVar="event", censLevel = 1, 
                              nameStrata = "CR", nameStatus = "comp.event") 
    survObject.cc <- coxph(Surv(sample.time, comp.event) ~ gender+strata(CR), data = cc.surdata.long, x = TRUE) 
    JM.cc <- tryCatch({
      jointModel(lmeObject=lmeObject.cc, survObject=survObject.cc, 
                 timeVar = "sample.time", method = "spline-PH-GH", CompRisk =TRUE, 
                 interFact = list(value = ~ CR, data = cc.surdata.long)) 
    }, error = function(e) { 
      return(NA)  
    })
    
    if (is.na(JM.cc)[1]) {
      result <- NA
    } else {
      summ.cc <- summary(JM.cc) 
      var.cc  <- vcov(JM.cc)
      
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
  
  results <- lapply(1:ncol(new.Xs),each.taxon) 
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
  print("jm_real")
  for(j in seq_along(batch_ids)){
    results[[batch_ids[j]]] <- batch_results[[j]]
  }  
}
saveRDS(results, file = file, compress = "xz")

