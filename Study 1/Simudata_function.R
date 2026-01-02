simudata <- function(para){
  
  # n: the number of subjects in full cohort
  # nc: matching parameter in NCC
  # log.sigma.eps: log(sigma.eps) and sigma.eps is the sd of random error in longitudinal submodel
  # log.sigma.b0: log(sigma.b0) and sigma.b0 is the sd of specific-subject random effect in longitudinal sumodel
  # b1: the fix effect of time in longitudinal submodel
  # log.lambda.1/log.lambda.2: the initial risk rate in survival submodel
  # beta.g : the fixed effect of gender in survival submodel
  n <- para$n     
  nc <- para$nc
  log.sigma.eps <- para$log.sigma.eps
  log.sigma.b0 <- para$log.sigma.b0
  b1 <- para$b1
  beta.1 <- para$beta.1
  beta.2 <- para$beta.2
  log.lambda.1 <- para$log.lambda.1
  log.lambda.2 <- para$log.lambda.2
  beta.g <- para$beta.g
  
  gender <- sample(0:1,size=n,replace=T)
  b0i.all <- rnorm(n, 0, exp(log.sigma.b0)) # generate random intercept for all individuals
  u.1 <- runif(n) # generate random unif number needed to generate time to events.
  u.2 <- runif(n)
  # generate time to events using Cox'PH model with constant baseline hazards
  log.form_1 <- 1 - (beta.1*b1*log(1-u.1))/exp(log.lambda.1+beta.1*b0i.all+beta.g*gender)
  log.form_2 <- 1 - (beta.2*b1*log(1-u.2))/exp(log.lambda.2+beta.2*b0i.all+beta.g*gender)
 
  t.1 <- (1 / (beta.1*b1)) * log(log.form_1) ## Time to event one
  t.2 <- (1 / (beta.2*b1)) * log(log.form_2) ## Time to event two
  data <- data.frame(id=1:n, gender, t.1, t.2)
  
  # determine end of follow-up so that nevents = no of diab events in twingene
  time.stop <- sort(pmin(t.1, t.2))[400]  ## Deadline for following up
  # event indicator variable
  y <- c()
  for (i in 1:n){
    a.1 <- ifelse(data$t.1[i]<= time.stop, 2, 0)
    a.2 <- ifelse(data$t.2[i]<= time.stop, 3, 0)
    if (a.1 == a.2){
      y <- c(y, 0)
    } else if (a.1*a.2>0){
      y <- c(y, ifelse(data$t.1[i]>data$t.2[i], 3, 2))
    } else {
      y <- c(y, ifelse(a.1==0, a.2, a.1))
    }
    
  }
 
  data$y <- y
  data$t2 <- pmin(t.1, t.2, time.stop)
  
  ##- Generate longitudinal data using trajectory function -##
 
  time.long <- c(0, 0.1, 0.2, 0.3, 0.4)
  eps.long <- matrix(rnorm(n*length(time.long), 0, exp(log.sigma.eps)), n, length(time.long))
  long.meas <- matrix(NA, n, 5)
  for (i in 1:n){
    for (j in 1:5){
      if (time.long[j] <= data$t2[i]){
        long.meas[i,j] <- b0i.all[i] + time.long[j]*b1 + eps.long[i,j]
      }
    }
  }
  full.data <- data.frame(cbind(data, long.meas))
  
  ##- Choosing control for each case -##
  ##-------------------------------------------##
  data <- data.frame(full.data[,c("id", "gender", "t.1", "t.2", "y", "t2")])
  data$min_t <- pmin(data$t.1, data$t.2)
  data$max_t <- pmax(data$t.1, data$t.2)
  id <- 1:n
  case <- data$id[data$y %in% c(2, 3)]
  
  ncase <- length(case)
  slct.id <- array(0,dim=c(ncase,nc+1))
  
  for(i in 1:ncase) {
    candi <- id[data$min_t>data$t2[case[i]] & data$gender==data$gender[case[i]]]
    if(length(candi)>1) {
      slct.id[i,1:(min(length(candi),nc)+1)] = c(case[i],sample(candi,size=min(length(candi),nc)))
    }
    if(length(candi)==1) {
      slct.id[i,1:2] = c(case[i],candi)
    }
    if(length(candi)==0) {
      slct.id[i,1] = case[i]
    }
  }
  
  # Selected subjects' ID
  study.id <- c(c(t(slct.id[,1:(nc+1)])))
  study.id = study.id[study.id>0]
  # get rid of duplicates
  study.id = na.omit(study.id[!duplicated(study.id)])
  cc.data = full.data[full.data$id %in% study.id,]
  cc.data[cc.data[, "y"]==0, "y"]=1
  
  cc.data$match_set <- NA
  for(i in 1:nrow(slct.id)){
    cc.data$match_set[which(cc.data$id %in% slct.id[i, ])] <- i
  }
  
  unslct.data = full.data[-c(study.id),c(1:6)]
  
  weight.data=as.data.frame(rbind(cc.data[, 1:6], unslct.data))
  weight.data$event_indicator=as.numeric(weight.data$y %in% c(2, 3))
  weight.data$start.time=0
  weight.data$weights <- 1/KMprob(weight.data$t2, weight.data$y, m=nc,
                                  left.time = weight.data$start.time, 
                                  match.var = weight.data$gender,
                                  match.int = c(0, 0))
  cc.data = cbind(cc.data, weight.data$weights[1:nrow(cc.data)])
  
  re <- list(full.data=full.data, cc.data=cc.data, unslct.data=unslct.data, weight.data=weight.data)
  return(re)
  
}