# JM_CLR function

JM <- function(data, tru){
   
  full.data <- data$full.data
  cc.data <- data$cc.data
  
  # JM estimate
  #the counting process long format to LMM 
  full.data.long1 <- pivot_longer(full.data, cols = starts_with("X"), names_to = "obsTime", values_to = "obsValue")
  cc.data.long1 <- pivot_longer(cc.data[, -ncol(cc.data)], cols = starts_with("X"), names_to = "obsTime", values_to = "obsValue")
  colnames(full.data.long1)[c(5, 6)] <- colnames(cc.data.long1)[c(5, 6)] <- c("event", "eventTime")
  full.data.long1$obsTime <- replace(full.data.long1$obsTime, which(full.data.long1$obsTime=="X1"), 0)
  full.data.long1$obsTime <- replace(full.data.long1$obsTime, which(full.data.long1$obsTime=="X2"), 0.1)
  full.data.long1$obsTime <- replace(full.data.long1$obsTime, which(full.data.long1$obsTime=="X3"), 0.2)
  full.data.long1$obsTime <- replace(full.data.long1$obsTime, which(full.data.long1$obsTime=="X4"), 0.3)
  full.data.long1$obsTime <- replace(full.data.long1$obsTime, which(full.data.long1$obsTime=="X5"), 0.4)
  
  cc.data.long1$obsTime <- replace(cc.data.long1$obsTime, which(cc.data.long1$obsTime=="X1"), 0)
  cc.data.long1$obsTime <- replace(cc.data.long1$obsTime, which(cc.data.long1$obsTime=="X2"), 0.1)
  cc.data.long1$obsTime <- replace(cc.data.long1$obsTime, which(cc.data.long1$obsTime=="X3"), 0.2)
  cc.data.long1$obsTime <- replace(cc.data.long1$obsTime, which(cc.data.long1$obsTime=="X4"), 0.3)
  cc.data.long1$obsTime <- replace(cc.data.long1$obsTime, which(cc.data.long1$obsTime=="X5"), 0.4)
  
  full.data.long1$obsTime <- as.numeric(full.data.long1$obsTime)
  cc.data.long1$obsTime <- as.numeric(cc.data.long1$obsTime)
  full.data.long1 <- na.omit(full.data.long1[, c("id", "gender", "event", "eventTime", "obsTime","obsValue")])
  cc.data.long1 <- na.omit(cc.data.long1[, c("id", "gender", "event", "eventTime", "obsTime","obsValue")])
  
  lmeFit.full <- lme(obsValue~obsTime, random = ~ 1| id, data = full.data.long1, control = lmeControl(opt = "optim", maxIter = 1000))
  lmeFit.cc <- lme(obsValue~obsTime, random = ~ 1| id, data = cc.data.long1, control = lmeControl(opt = "optim", maxIter = 1000))
  #the competing risk long format to JM
  full.data.long2 <- crLong(data = full.data, statusVar="y", censLevel = 0, nameStrata = "CR", nameStatus = "event2") # 0 is control
  cc.data.long2 <- crLong(data = cc.data, statusVar="y", censLevel = 1, nameStrata = "CR", nameStatus = "event2") # 1 is control
  colnames(full.data.long2)[c(5, 6)] <- colnames(cc.data.long2)[c(5, 6)] <- c("event", "eventTime")
  full.data.long2 <- na.omit(full.data.long2[, c("id","gender", "event","eventTime","CR", "event2")])
  cc.data.long2 <- na.omit(cc.data.long2[, c("id","gender", "event","eventTime","CR", "event2")])
  
  coxFit.full <- coxph(Surv(eventTime, event2) ~ gender+strata(CR), data = full.data.long2, x = TRUE)
  coxFit.cc <- coxph(Surv(eventTime, event2) ~ gender +strata(CR), data = cc.data.long2, x = TRUE)
  
  jointFit.full <- tryCatch({
    jointModel(lmeFit.full, coxFit.full, timeVar = "obsTime", method = "spline-PH-GH",  CompRisk = TRUE,
               interFact = list(value = ~ CR, data = full.data.long2))
  }, error=function(e){
    list(NA)
  }
  )
  
  jointFit.cc <- tryCatch({
    jointModel(lmeFit.cc, coxFit.cc, timeVar = "obsTime", method = "spline-PH-GH", CompRisk =TRUE,
               interFact = list(value = ~ CR, data = cc.data.long2))
  }, error=function(e){
    list(NA)
  })
  
  z <- qnorm(0.025, lower.tail = F)
  
  if(all(is.na(jointFit.full))){
    JM.full.est <- NA
  }else{
    summ.full <- summary(jointFit.full)
    var.full <- vcov(jointFit.full)
    # the parameters in longitudinal model: log(sigma.b0); b1; log(sigma.epsi)
    # parameter log(sigma.b0)
    logb0.full.est <- log(sqrt(summ.full$D[1, 1]))
    b1.full.est <- summ.full$`CoefTable-Long`[2, c(1, 2, 4)] 
    logepsi.full.est <- log(summ.full$sigma)
    gender.full.est <- summ.full$`CoefTable-Event`[1,c(1, 2, 4)] 
    beta1.full.est <- summ.full$`CoefTable-Event`[2,c(1, 2, 4)] 
    bets2.full1 <- summ.full$`CoefTable-Event`[3,1]+beta1.full.est[1]; 
    bets2.full2 <- sqrt(var.full[5, 5]+var.full[6, 6]+2*var.full[5, 6]); 
    bets2.full3 <- 1-pchisq((bets2.full1/bets2.full2)^2, 1) 
    beta2.full.est <- c(bets2.full1, bets2.full2, bets2.full3)
    
    #spline_basis <- bs(x = c(0.1, 0.2, 0.3, 0.4), df=3)
    #log.lambda.1.full.est <- mean(t(as.matrix(spline_basis[1:4, ])) %*% as.vector(summ.full$`CoefTable-Event`[c(4:7), 1]))
    #log.lambda.2.full.est <- mean(t(as.matrix(spline_basis[1:4, ])) %*% as.vector(summ.full$`CoefTable-Event`[c(8:11), 1]))
    
    JM.full.est <- rbind(logb0.full.est, b1.full.est, logepsi.full.est, gender.full.est, beta1.full.est, beta2.full.est)
    JM.full.est[c(1, 3), c(2, 3)] <- NA
    JM.full.est <- as.data.frame(JM.full.est); 
    JM.full.est$bias <- JM.full.est[, 1]-tru[-c(5,6)]
    JM.full.est$mse <- JM.full.est$bias^2
    JM.full.est$cp <- ifelse((JM.full.est[,1]-z*JM.full.est[, 2]) <= tru[-c(5,6)] & tru[-c(5,6)] <= (JM.full.est[,1]+z*JM.full.est[, 2]), 1, 0)
  }
  
  if(all(is.na(jointFit.cc))){
    JM.cc.est <- NA
  }else{
    summ.cc <- summary(jointFit.cc) 
    var.cc <- vcov(jointFit.cc)
    logb0.cc.est <- log(sqrt(summ.cc$D[1, 1]))
    b1.cc.est <- summ.cc$`CoefTable-Long`[2,c(1, 2, 4)] 
    logepsi.cc.est <- log(summ.cc$sigma)
    # the parameters in survival model: beta.gender, beta1, beta2
    # parameter beta.gender
    gender.cc.est <- summ.cc$`CoefTable-Event`[1,c(1, 2, 4)] 
    beta1.cc.est <- summ.cc$`CoefTable-Event`[2,c(1, 2, 4)] 
    
    bets2.cc1 <- summ.cc$`CoefTable-Event`[3,1]+beta1.cc.est[1]; 
    bets2.cc2 <- sqrt(var.cc[5, 5]+var.cc[6, 6]+2*var.cc[5, 6]); 
    bets2.cc3 <- 1-pchisq((bets2.cc1/bets2.cc2)^2, 1) 
    beta2.cc.est <- c(bets2.cc1, bets2.cc2, bets2.cc3)
    
    JM.cc.est <- rbind(logb0.cc.est, b1.cc.est, logepsi.cc.est, gender.cc.est, beta1.cc.est, beta2.cc.est)
    JM.cc.est[c(1, 3), c(2, 3)] <- NA
    JM.cc.est <- as.data.frame(JM.cc.est)
    JM.cc.est$bias <- JM.cc.est[, 1]-tru[-c(5,6)]
    JM.cc.est$mse <- JM.cc.est$bias^2
    JM.cc.est$cp <- ifelse((JM.cc.est[,1]-z*JM.cc.est[, 2]) <= tru[-c(5,6)] & tru[-c(5,6)] <= (JM.cc.est[,1]+z*JM.cc.est[, 2]), 1, 0)
    
  }
 
  res <- list(JM.full=JM.full.est, JM.cc=JM.cc.est) 
  
  return(res)
}
