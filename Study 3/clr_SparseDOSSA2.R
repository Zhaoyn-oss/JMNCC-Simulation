M <-  100

library(tidyr)
library(dplyr)
library(nlme)
library(survival)
library(JM)
library(statmod) 
library(mvQuad)
library(lme4)
library(mvtnorm)

dir0 <-"~/Study 3" 
setwd(dir0) 

# load data
load(file = "Simulation_Results/Data/spiked_absolute_abundance.RData")
load(file = "Simulation_Results/Data/metadata.RData")

# for m = 1: SparseDOSSA2_1
load(file = "Simulation_Results/Data/SparseDOSSA2_1/SimulateData.RData") 
file <- paste0("Simulation_Results/SparseDOSSA2_1/", "clr_SparseDOSSA2",".rds") 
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
  ####################JM  NCC################################## 
  results <- lapply(1:ncol(new.Xs), function(j){ 
    obs.data <- metadata
    obs.data$obs.value <- new.Xs[, j]
    ##############################
    full.obsdata <- obs.data
    remove(obs.data); gc()
    cc.surdata <- data$cc.data
    cc.obsdata <- full.obsdata[full.obsdata$subject %in% cc.surdata$subject, ]
    
    #####################CLR with NCC data################### 
    clr.obsdata <- merge(cc.obsdata, cc.surdata, by="subject", all=TRUE)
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
    clr.cc1 <- clr.cc1$coefficients
    # event 1 and 3 for CLR 
    clr.surdata2 <- clr.surdata[clr.surdata$event %in% c(1, 3), ]
    clr.surdata2$event[clr.surdata2$event==1] <- 0
    clr.surdata2$event[clr.surdata2$event==3] <- 1
    clr.cc2 <- summary(clogit(event ~ mean.value + strata(match_set), data = clr.surdata2))
    clr.cc2 <- clr.cc2$coefficients
    res <- list(clr.cc1=clr.cc1, clr.cc2=clr.cc2)
    return(res) 
  }) 
  return(results)
} # for each dataset


library(parallel)
BATCH_SIZE <- 2
N_CORES <- 2
ids_to_run <- 1:M
batch_list <- split(ids_to_run, ceiling(seq_along(ids_to_run)/BATCH_SIZE))

for(batch_ids in batch_list){
  batch_results <- mclapply(batch_ids, function(i) res.each(i), mc.cores = N_CORES) 
  print(batch_ids)
  print("clr_real")
  for(j in seq_along(batch_ids)){
    results[[batch_ids[j]]] <- batch_results[[j]]
  }  
}
saveRDS(results, file = file, compress = "xz")
