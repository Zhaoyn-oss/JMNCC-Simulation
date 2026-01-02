M <- 237
B <- 10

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
library(parallel)

source("Piecewise.fit.R")
source("JM_NCC_piecewise.R")
source("summary.JM.NCC.R")

#####Longitudinal data 
load(file="TEDDY/data_long.Rdata") # longitudinal microbiome data
load(file="TEDDY/Finall_Full_data.Rdata") # survival data for full cohort data

file <- paste0("TEDDY/wjm_teddy_permutation",B, ".rds")
if(file.exists(file)){
  results <- readRDS(file=file) 
  J <- length(results)
}else{
  results <- list()
  J <- 0
} 

full.surdata <- Finall_Full_data[, c("MaskID", "Outcome", "TimeEvent","Sex", "Birth_Mode", "Birth_Weight","fdr", "weights")]
colnames(full.surdata)[colnames(full.surdata)=="TimeEvent"] <- "sample.time" 
full.surdata$delta <- full.surdata$Outcome
full.surdata$delta[full.surdata$delta==1] <- 0
full.surdata$delta[full.surdata$delta==2] <- 1
full.surdata$delta[full.surdata$delta==3] <- 2 
cc.surdata <- full.surdata[full.surdata$MaskID %in% data_long$MaskID, ] 
cc.surdata$MaskID <- as.factor(cc.surdata$MaskID) 
name_long <- read.table(file="TEDDY/Names_Measurement.txt", header = FALSE)$V1 %>% as.vector() # all the features

run.taxon <- function(i){
  taxon <- name_long[i]
  cc.obsdata <- data_long[, c("MaskID", "sample_id", "Age_in_years", taxon)] %>% as.data.frame()
  colnames(cc.obsdata) <- c("MaskID", "sample_id", "sample.time", "obs.value")
  cc.obsdata <- merge(cc.obsdata, cc.surdata[, c("MaskID", "Birth_Mode")], all=TRUE)
  cc.obsdata$MaskID <- factor(cc.obsdata$MaskID, levels = unique(cc.surdata$MaskID))
  cc.obsdata <- cc.obsdata %>%
    group_by(MaskID) %>%
    arrange(sample.time, .by_group = TRUE) %>%
    ungroup() 
  cc.obsdata <- cc.obsdata[!is.na(cc.obsdata$obs.value), ]
  cc.surdata <- cc.surdata[cc.surdata$MaskID %in% unique(cc.obsdata$MaskID), ]
  
  set.seed(B)
  idx <- sample(nrow(cc.surdata))
  cc.surdata.perm <- cc.surdata[idx, , drop = FALSE]
  cc.surdata.perm$MaskID <- cc.surdata$MaskID
  cc.surdata.long <- crLong(data = cc.surdata.perm, statusVar="Outcome", censLevel = 1,  nameStrata = "CR", nameStatus = "comp.event") 
  survObject.cc <- coxph(Surv(sample.time, comp.event) ~ Sex+Birth_Weight+fdr+strata(CR), data = cc.surdata.long, x = TRUE)
  ## fit baseline lmer once
  obsObject.cc <- try(lmer(obs.value ~ sample.time +Birth_Mode+ (1 + sample.time | MaskID), data = cc.obsdata), silent = TRUE)
  if (inherits(obsObject.cc, "try-error") || isSingular(obsObject.cc)) {
    obsObject.cc <- lmer(obs.value ~ sample.time+Birth_Mode+ (1 | MaskID), data = cc.obsdata)
  } 
  obsObject.cc <- get.obsObject(obsObject.cc, cc.obsdata)
  wJM.ncc <- tryCatch({
    JM.NCC(obsObject=obsObject.cc, survObject=survObject.cc, 
           timeVar = "sample.time", deltaVar="delta", weightsVar ="weights",  
           CompRisk=TRUE, interFact = list(value = ~ CR, data = cc.surdata.long), 
           control = list(Q=4)) 
  }, error=function(e) return(NA)) 
  
  if (inherits(wJM.ncc, "JM.NCC")) {
    summ <- tryCatch(summary.JM.NCC(wJM.ncc), error = function(e) NULL)
    if (is.null(summ)) {
      list(Est = rep(NA, 23), Se.hessian = rep(NA, 23), Se.sandwich = rep(NA, 23), 
           Zval.hessian = rep(NA, 23), Zval.sandwich = rep(NA, 23),
           Pval.hessian = rep(NA, 23), Pval.sandwich = rep(NA, 23) )
    } else summ
  } else {
    list(Est = rep(NA, 23), Se.hessian = rep(NA, 23), Se.sandwich = rep(NA, 23), 
         Zval.hessian = rep(NA, 23), Zval.sandwich = rep(NA, 23),
         Pval.hessian = rep(NA, 23), Pval.sandwich = rep(NA, 23) )
  } 
}

BATCH_SIZE <- 2
N_CORES <- 2
ids_to_run <- (J+1):M
batch_list <- split(ids_to_run, ceiling(seq_along(ids_to_run)/BATCH_SIZE))

for(batch_ids in batch_list){
  #plan(multisession, workers = N_CORES) 
  #options(future.globals.maxSize = 5* 1024^3) 
  #batch_results <- future_lapply(batch_ids, run.taxon) 
  batch_results <- mclapply(batch_ids, function(i) run.taxon(i), mc.cores = N_CORES) 
  print(batch_ids)
  print("wjm_perm")
  for(j in seq_along(batch_ids)){
    results[[batch_ids[j]]] <- batch_results[[j]]
  } 
}
saveRDS(results, file = file, compress = "xz")
