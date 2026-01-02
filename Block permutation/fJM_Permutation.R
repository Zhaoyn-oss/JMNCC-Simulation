M <- 237
B <- 10

dir0 <- "Block permutation" 
setwd(dir0)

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
library(JMNCC)
 
source("Piecewise.fit.R")
source("JM_NCC_piecewise.R")
source("summary.JM.NCC.R")

#####Longitudinal data 
load(file="TEDDY/data_long.Rdata") # longitudinal microbiome data
load(file="TEDDY/Finall_Full_data.Rdata") # survival data for full cohort data

file <-paste0("TEDDY/fjm_teddy_permutation", B,".rds")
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
full.surdata$weights <- 1
full.surdata$MaskID <- as.factor(full.surdata$MaskID)
name_long <- read.table(file="TEDDY/Names_Measurement.txt", header = FALSE)$V1 %>% as.vector() # all the features
cc.subject <- unique(data_long$MaskID)
cc.surdata <- full.surdata[full.surdata$MaskID %in% cc.subject, ]
uncc.surdata <- full.surdata[!full.surdata$MaskID %in% cc.subject, ]

run.taxon <- function(i){ 
  taxon <- name_long[i]
  cc.obsdata <- data_long[, c("MaskID", "sample_id", "Age_in_years", taxon)] %>% as.data.frame()
  colnames(cc.obsdata) <- c("MaskID", "sample_id", "sample.time", "obs.value") 
  full.obsdata <- merge(full.surdata[, c("MaskID", "Outcome", "Birth_Mode")], cc.obsdata, all=TRUE) 
  full.obsdata$MaskID <- factor(full.obsdata$MaskID, levels = unique(full.surdata$MaskID))
  full.obsdata <- full.obsdata %>%
    group_by(MaskID) %>%
    arrange(sample.time, .by_group = TRUE) %>%
    ungroup() 
  
  set.seed(B)
  idx <- sample(length(cc.subject))
  cc.surdata.perm <- cc.surdata[idx, ,drop=FALSE]
  cc.surdata.perm$MaskID <- cc.surdata$MaskID
  full.surdata.perm <- rbind(cc.surdata.perm, uncc.surdata)
  full.surdata.perm <- full.surdata.perm[match(unique(full.obsdata$MaskID), full.surdata.perm$MaskID), ]
  full.surdata.long <- crLong(data = full.surdata.perm, statusVar="Outcome", censLevel = 1,  nameStrata = "CR", nameStatus = "comp.event") 
  survObject.full <- coxph(Surv(sample.time, comp.event) ~ Sex+Birth_Weight+fdr+strata(CR), data = full.surdata.long, x = TRUE)
  ## fit baseline lmer once
  obsObject.full <- try(lmer(obs.value ~ sample.time +Birth_Mode + (1 + sample.time | MaskID), data = full.obsdata), silent = TRUE)
  if (inherits(obsObject.full, "try-error") || isSingular(obsObject.full)) {
    obsObject.full <- lmer(obs.value ~ sample.time+Birth_Mode+(1 | MaskID), data = full.obsdata)
  }
  obsObject.full <- get.obsObject(obsObject.full, full.obsdata)
  fJM.ncc <- tryCatch({
    JM.NCC(obsObject=obsObject.full, survObject=survObject.full, 
           timeVar = "sample.time", deltaVar="delta", weightsVar ="weights",  
           CompRisk=TRUE, interFact = list(value = ~ CR, data = full.surdata.long), 
           control = list(Q=4)) 
  }, error=function(e) return(NA)) 
  
  if (inherits(fJM.ncc, "JM.NCC")) {
    summ <- tryCatch(summary.JM.NCC(fJM.ncc), error = function(e) NULL)
    if (is.null(summ)) {
      list(Est = rep(NA, 23), Se.hessian = rep(NA, 23), Se.sandwich = rep(NA, 23), 
           Zval.hessian = rep(NA, 23), Zval.sandwich = rep(NA, 23),
           Pval.hessian = rep(NA, 23), Pval.sandwich = rep(NA, 23))
    } else summ
  } else {
    list(Est = rep(NA, 23), Se.hessian = rep(NA, 23), Se.sandwich = rep(NA, 23), 
         Zval.hessian = rep(NA, 23), Zval.sandwich = rep(NA, 23),
         Pval.hessian = rep(NA, 23), Pval.sandwich = rep(NA, 23))
  }
   
}

BATCH_SIZE <- 5
N_CORES <- 5
ids_to_run <- (J+1):M
batch_list <- split(ids_to_run, ceiling(seq_along(ids_to_run)/BATCH_SIZE))

for(batch_ids in batch_list){
  batch_results <- mclapply(batch_ids, function(i) run.taxon(i), mc.cores = N_CORES) 
  print(batch_ids)
  print("fjm_perm")
  for(j in seq_along(batch_ids)){
    results[[batch_ids[j]]] <- batch_results[[j]]
  } 
}
saveRDS(results, file = file, compress = "xz")
