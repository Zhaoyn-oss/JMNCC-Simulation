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
library(future.apply)
library(parallel)
 
load(file="TEDDY/data_long.Rdata") # longitudinal microbiome data
load(file="TEDDY/Finall_Full_data.Rdata") # survival data for full cohort data

file <- paste0("TEDDY/CLR_teddy_permutation", ".rds")
if(file.exists(file)){
  results <- readRDS(file=file) 
  J <- length(results)
}else{
  results <- list()
  J <- 0
} 

match_data <- read.csv(file = "TEDDY/Full_Cohort_Data.csv")[, c("MaskID", "IA_casecontrol_ind")] %>%
  group_by(MaskID) %>% fill(IA_casecontrol_ind,.direction = "downup") %>%
  distinct()
data_long <- merge(match_data, data_long, all.y = TRUE)
 
name_long <- read.table(file="TEDDY/Names_Measurement.txt", header = FALSE)$V1 %>% as.vector() # all the features
cc.surdata <- data_long[, c("MaskID","Sex")] %>% distinct()

run.taxon <- function(i){
  taxon <- name_long[i]
  cc.obsdata <- data_long[, c("MaskID", "Outcome", "TimeEvent","Sex", "Birth_Mode", "Birth_Weight","fdr", "IA_casecontrol_ind", taxon)] %>% as.data.frame()
  colnames(cc.obsdata)[colnames(cc.obsdata)=="TimeEvent"] <- "sample.time" 
  colnames(cc.obsdata)[colnames(cc.obsdata)==taxon] <- "obs.value"
  cc.obsdata$event <- cc.obsdata$Outcome  
  clr.surdata <- cc.obsdata[, c("MaskID", "obs.value", "Sex", "Birth_Mode", "Birth_Weight","fdr", "IA_casecontrol_ind","event")] %>% 
    group_by(MaskID) %>%
    summarise(
      mean.value = mean(obs.value, na.rm = TRUE),
      Sex = first(Sex),
      Birth_Mode = first(Birth_Mode),
      Birth_Weight = first(Birth_Weight),
      fdr = first(fdr),
      IA_casecontrol_ind = first(IA_casecontrol_ind),
      event=first(event),
      .groups = "drop"
    ) %>%
    ungroup() 
  
  # permutation mean.value 
  res.each <- function(m){
    clr.surdata.perm <- clr.surdata
    clr.surdata.perm$mean.value <- sample(clr.surdata$mean.value)
    
    # event 1 and 2 for CLR 
    clr.surdata1 <- clr.surdata.perm[clr.surdata.perm$event %in% c(1, 2), ]
    clr.surdata1$event[clr.surdata1$event==1] <- 0
    clr.surdata1$event[clr.surdata1$event==2] <- 1
    clr.surdata1$event <- as.numeric(clr.surdata1$event) 
    clr.surdata1$Birth_Mode <- as.factor(clr.surdata1$Birth_Mode)
    clr.cc1 <- summary(clogit(event ~ mean.value + Birth_Weight+Birth_Mode+strata(IA_casecontrol_ind), data = clr.surdata1))
    
    # event 1 and 3 for CLR 
    clr.surdata2 <- clr.surdata.perm[clr.surdata.perm$event %in% c(1, 3), ]
    clr.surdata2$event[clr.surdata2$event==1] <- 0
    clr.surdata2$event[clr.surdata2$event==3] <- 1
    clr.surdata2$event <- as.numeric(clr.surdata2$event) 
    clr.surdata2$Birth_Mode <- as.factor(clr.surdata2$Birth_Mode)
    clr.cc2 <- summary(clogit(event ~ mean.value + Birth_Weight+Birth_Mode+strata(IA_casecontrol_ind), data = clr.surdata2))
    
    res <- list(clr.cc1=clr.cc1, clr.cc2=clr.cc2)
    return(res)
  }
  
  # Permutation
  plan(cluster, workers = 2)
  options(future.globals.maxSize = 5 * 1024^3) 
  sum.perm <- future_lapply(1:B, res.each, future.seed = TRUE)
  return(sum.perm)
}

BATCH_SIZE <- 5
N_CORES <- 5
ids_to_run <- (J+1):M
batch_list <- split(ids_to_run, ceiling(seq_along(ids_to_run)/BATCH_SIZE))

for(batch_ids in batch_list){
  batch_results <- mclapply(batch_ids, function(i) run.taxon(i), mc.cores = N_CORES) 
  print(batch_ids)
  print("clr_perm")
  for(j in seq_along(batch_ids)){
    results[[batch_ids[j]]] <- batch_results[[j]]
  } 
}
saveRDS(results, file = file, compress = "xz")

