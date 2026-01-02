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
 
#####Longitudinal data 
load(file="TEDDY/data_long.Rdata") # longitudinal microbiome data
load(file="TEDDY/Finall_Full_data.Rdata") # survival data for full cohort data

file <- paste0("TEDDY/JM_teddy_permutation",".rds")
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
  res.each <- function(m){
    idx <- sample(nrow(cc.surdata))
    cc.surdata.perm <- cc.surdata[idx, , drop = FALSE]
    cc.surdata.perm$MaskID <- cc.surdata$MaskID 
    cc.surdata.long <- crLong(data = cc.surdata.perm, statusVar="Outcome", censLevel = 1,  nameStrata = "CR", nameStatus = "comp.event") 
    survObject.cc <- coxph(Surv(sample.time, comp.event) ~ Sex+Birth_Weight+fdr+strata(CR), data = cc.surdata.long, x = TRUE)
    
    ## fit baseline lme once
    lmeObject.cc <- try(lme(obs.value~sample.time+Birth_Mode, random = ~ 1+sample.time|MaskID, data=cc.obsdata, control = lmeControl(opt = "optim")), silent = TRUE)
    if (inherits(lmeObject.cc, "try-error")) {
      lmeObject.cc <- lme(obs.value~sample.time+Birth_Mode, random = ~ 1|MaskID, data=cc.obsdata, control = lmeControl(opt = "optim"))
    }
    
    JM.ncc <- tryCatch({jointModel(lmeObject=lmeObject.cc, survObject=survObject.cc, 
                         timeVar = "sample.time", method = "spline-PH-aGH", CompRisk =TRUE, 
                         interFact = list(value = ~ CR, data = cc.surdata.long))
    }, error = function(e) { 
      return(NA)  
    })
    
    if (is.na(JM.ncc)[1]) {
      result <- NA
    } else {
      summ.cc <- summary(JM.ncc) 
      var.cc  <- vcov(JM.ncc)
      
      est_main <- rbind(
        summ.cc$`CoefTable-Long`[, c(1, 2, 4)],
        summ.cc$`CoefTable-Event`[1:4, c(1, 2, 4)]
      )
      
      beta_sum  <- summ.cc$`CoefTable-Event`[5, 1] + summ.cc$`CoefTable-Event`[4, 1]
      beta_var  <- var.cc[8, 8] + var.cc[9, 9] + 2 * var.cc[8, 9]
      beta_se   <- sqrt(beta_var)
      beta_pval <- 1 - pchisq((beta_sum / beta_se)^2, 1) 
      beta2 <- c(beta_sum, beta_se, beta_pval)
      
      result <- rbind(est_main, beta2)
    } 
    return(result) 
  } 
  # Permutation
  plan(cluster, workers = 5)
  options(future.globals.maxSize = 5 * 1024^3) 
  sum.perm <- future_lapply(1:B, res.each)
  return(sum.perm)
}
#--------------
BATCH_SIZE <- 5
N_CORES <- 5
ids_to_run <- (J+1):M
batch_list <- split(ids_to_run, ceiling(seq_along(ids_to_run)/BATCH_SIZE))

for(batch_ids in batch_list){
  batch_results <- mclapply(batch_ids, function(i) run.taxon(i), mc.cores = N_CORES) 
  print(batch_ids)
  print("jm_perm")
  for(j in seq_along(batch_ids)){
    results[[batch_ids[j]]] <- batch_results[[j]]
  } 
}

saveRDS(results, file = file, compress = "xz")
