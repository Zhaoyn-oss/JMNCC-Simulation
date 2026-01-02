rm(list = ls()); gc()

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
library(INLAjoint)

load(file="TEDDY/data_long.Rdata") # longitudinal microbiome data
load(file="TEDDY/Finall_Full_data.Rdata") # survival data for full cohort data
full.surdata <- Finall_Full_data[, c("MaskID", "Outcome", "TimeEvent","Sex", "Birth_Mode", "Birth_Weight","fdr", "weights")]
colnames(full.surdata)[colnames(full.surdata)=="TimeEvent"] <- "sample.time" 
full.surdata$MaskID <- as.factor(full.surdata$MaskID) 
name_long <- read.table(file="TEDDY/Names_Measurement.txt", header = FALSE)$V1 %>% as.vector() # all the features
ncc.subject <- unique(data_long$MaskID)
 
file <-paste0("TEDDY/inla_teddy_permutation", B, ".rds") 
if(file.exists(file)){
  results <- readRDS(file=file) 
  J <- length(results)
}else{
  results <- list()
  J <- 0
} 
 
run.taxon <- function(i){
  taxon <- name_long[i]
  cc.obsdata <- data_long[, c("MaskID", "sample_id", "Age_in_years", taxon)] %>% as.data.frame()
  colnames(cc.obsdata)[4] <- "obs.value"; colnames(cc.obsdata)[3] <- "sample.time"
  full.obsdata <- merge(full.surdata[, c("MaskID", "Outcome")], cc.obsdata, all=TRUE)
  full.obsdata <- merge(full.obsdata, full.surdata[, c("MaskID", "Birth_Mode")], all=TRUE)
  
  full.obsdata$MaskID <- factor(full.obsdata$MaskID, levels = full.surdata$MaskID)
  full.obsdata <- full.obsdata %>%
    group_by(MaskID) %>%
    arrange(sample.time, .by_group = TRUE) %>%
    ungroup() 
  full.surdata$Event1 <- full.surdata$Outcome
  full.surdata$Event1[full.surdata$Event1!=2] <- 0
  full.surdata$Event1[full.surdata$Event1==2] <- 1
  full.surdata$Event1 <- as.numeric(full.surdata$Event1)
  
  full.surdata$Event2 <- full.surdata$Outcome
  full.surdata$Event2[full.surdata$Event2!=3] <- 0
  full.surdata$Event2[full.surdata$Event2==3] <- 1
  full.surdata$Event2 <- as.numeric(full.surdata$Event2) 
  full.surdata <- as.data.frame(full.surdata)
  full.obsdata <- as.data.frame(full.obsdata)
   
  cc.surdata <- full.surdata[full.surdata$MaskID %in% ncc.subject, ]
  noncc.surdata <- full.surdata[!full.surdata$MaskID %in% ncc.subject, ]
  
  set.seed(B)
  idx <- sample(length(ncc.subject))
  cc.surdata.perm <- cc.surdata[idx, ]
  cc.surdata.perm$MaskID <- cc.surdata$MaskID
  full.surdata.perm <- rbind(cc.surdata.perm, noncc.surdata)
  
  full.surdata.perm$MaskID <- as.numeric(full.surdata.perm$MaskID)
  full.obsdata$MaskID <- as.numeric(full.obsdata$MaskID)
  t0 <- Sys.time()
  res <- tryCatch({
    joint(
    formLong = list(obs.value~sample.time+Birth_Mode+(1 | MaskID)), 
    formSurv = list(INLA::inla.surv(sample.time, Event1)~Sex+Birth_Weight+fdr, 
                    INLA::inla.surv(sample.time, Event2)~Sex+Birth_Weight+fdr), 
    dataLong = full.obsdata,
    dataSurv = full.surdata.perm,
    id = "MaskID",
    timeVar = "sample.time",
    corLong = FALSE,
    assoc=list(c("CV", "CV")),
    basRisk = c("rw2", "rw2")
  )}, error=function(e){
    return(NA)  
  })
  t1 <- Sys.time()
  sum <- summary(res)
  tim.res <- as.numeric(t1 - t0, units = "mins")
  
  return(list(sum=sum, time=tim.res))
}
  
#--------permutation--------
library(future.apply)
plan(multisession, workers = 2) 
options(future.globals.maxSize = 2 * 1024^3)
res <- future_lapply((J+1):M, run.taxon)

for(k in 1:length(res)){ 
  results[[(J+k)]] <- res[[k]]
  print((J+k))
  saveRDS(results, file = file, compress = "xz")
}



