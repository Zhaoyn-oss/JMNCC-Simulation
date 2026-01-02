#R function of the Weighted MLE for simulation studies
####=======================####
#### The weighted MLE method ####
####=======================#### 
########################################################################
#- Likelihood function for optim -#
#-----------------------------------------#
# m: number of quadrature points
 
require(statmod)
weight.mle = function(p, cc.data, m){
  quad.weights = gauss.quad.prob(m, dist='normal', sigma=exp(p[1]))$weights
  quad.nodes = gauss.quad.prob(m, dist='normal', sigma=exp(p[1]))$nodes
  long.meas = cc.data[,c("X1", "X2", "X3", "X4", "X5")]
  time.long = c(0, 0.1, 0.2, 0.3, 0.4)
  surv.cov = cc.data[, "gender"]
   
  Ti = cc.data$t2   # event to time 
  wt = cc.data$`weight.data$weights[1:nrow(cc.data)]`
  quad.sum = 0
  for (k in 1:m){
    b.rand = quad.nodes[k]
    ## Trajectory component for selected cases and controls
    # normal density for longitudinal measurements
    traj.dist1 = dnorm(long.meas[,1], b.rand + p[2]*time.long[1], exp(p[3]))
    traj.dist2 = dnorm(long.meas[,2], b.rand + p[2]*time.long[2], exp(p[3]))
    traj.dist3 = dnorm(long.meas[,3], b.rand + p[2]*time.long[3], exp(p[3]))
    traj.dist4 = dnorm(long.meas[,4], b.rand + p[2]*time.long[4], exp(p[3]))
    traj.dist5 = dnorm(long.meas[,5], b.rand + p[2]*time.long[5], exp(p[3]))
    # replace NA values to be 1 for cumulative product to be calculated
    traj.dist2 = replace(traj.dist2, which(is.na(traj.dist2)), 1)
    traj.dist3 = replace(traj.dist3, which(is.na(traj.dist3)), 1)
    traj.dist4 = replace(traj.dist4, which(is.na(traj.dist4)), 1)
    traj.dist5 = replace(traj.dist5, which(is.na(traj.dist5)), 1)
    # Cumulative product of normal density for each indiv
    traj.comp = traj.dist1 * traj.dist2 * traj.dist3 * traj.dist4 * traj.dist5
    ## Survival component for selected cases and controls
    # Set up parameters for coefficients for survival covariates
    beta.x = t(as.matrix(c(p[4])))
    #surv.func = (exp(p[5])/(p[6]*p[2]))*exp(p[6]*b.rand + beta.x%*%t(surv.cov))*
    #  (exp(p[6]*p[2]*Ti) - 1)
    
    surv.func = (exp(p[5])/(p[7]*p[2]))*exp(p[7]*b.rand + beta.x%*%t(surv.cov))*
                         (exp(p[7]*p[2]*Ti) - 1)+
                (exp(p[6])/(p[8]*p[2]))*exp(p[8]*b.rand + beta.x%*%t(surv.cov))*
                         (exp(p[8]*p[2]*Ti) - 1)
    
    haz.func2 = (exp(p[5])*exp(p[7]*(b.rand + p[2]*Ti) + beta.x%*%t(surv.cov)))
    haz.func3 = (exp(p[6])*exp(p[8]*(b.rand + p[2]*Ti) + beta.x%*%t(surv.cov)))
    
    surv.comp = ((haz.func2)^(cc.data$y ==2)) * ((haz.func3)^(cc.data$y == 3)) * exp(-surv.func)
    ## Evaluate integral at k-th quadrature points and summing up
    int.like = traj.comp * surv.comp * quad.weights[k]
    quad.sum = quad.sum + int.like
  }
  logl.mat = log(quad.sum) * wt
  -sum(logl.mat)
} # end of function

## R codes of the score functions of weighted MLE 
weight.score = function(p, cc.data, m){
  quad.weights = gauss.quad.prob(m,dist='normal',sigma=exp(p[1]))$weights
  quad.nodes = gauss.quad.prob(m,dist='normal',sigma=exp(p[1]))$nodes
  long.meas = cc.data[,c("X1", "X2", "X3", "X4", "X5")]
  time.long = c(0, 0.1, 0.2, 0.3, 0.4)
  surv.cov = cc.data[, 2]
  #event = as.numeric(cc.data$y %in% c(2, 3))
  Ti = cc.data$t2
  wt = cc.data$`weight.data$weights[1:nrow(cc.data)]`
  quad.sum = 0
  for (k in 1:m){
    b.rand = quad.nodes[k]
    ## Trajectory component for selected cases and controls
    # normal density for longitudinal measurements
    traj.dist1 = dnorm(long.meas[,1], b.rand + p[2]*time.long[1], exp(p[3]))
    traj.dist2 = dnorm(long.meas[,2], b.rand + p[2]*time.long[2], exp(p[3]))
    traj.dist3 = dnorm(long.meas[,3], b.rand + p[2]*time.long[3], exp(p[3]))
    traj.dist4 = dnorm(long.meas[,4], b.rand + p[2]*time.long[4], exp(p[3]))
    traj.dist5 = dnorm(long.meas[,5], b.rand + p[2]*time.long[5], exp(p[3]))
    # replace NA values to be 1 for cumulative product to be calculated
    traj.dist2 = replace(traj.dist2, which(is.na(traj.dist2)), 1)
    traj.dist3 = replace(traj.dist3, which(is.na(traj.dist3)), 1)
    traj.dist4 = replace(traj.dist4, which(is.na(traj.dist4)), 1)
    traj.dist5 = replace(traj.dist5, which(is.na(traj.dist5)), 1)
    # Cumulative product of normal density for each indiv
    traj.comp = traj.dist1 * traj.dist2 * traj.dist3 * traj.dist4 * traj.dist5
    ## Survival component for selected cases and controls
    # Set up parameters for coefficients for survival covariates
    beta.x = t(as.matrix(c(p[4])))
    #surv.func = (exp(p[5])/(p[6]*p[2]))*exp(p[6]*b.rand + beta.x%*%t(surv.cov))*
    #  (exp(p[6]*p[2]*Ti) - 1)
    
    surv.func = (exp(p[5])/(p[7]*p[2]))*exp(p[7]*b.rand + beta.x%*%t(surv.cov))*
      (exp(p[7]*p[2]*Ti) - 1)+
      (exp(p[6])/(p[8]*p[2]))*exp(p[8]*b.rand + beta.x%*%t(surv.cov))*
      (exp(p[8]*p[2]*Ti) - 1)
    
    haz.func2 = (exp(p[5])*exp(p[7]*(b.rand + p[2]*Ti) + beta.x%*%t(surv.cov)))
    haz.func3 = (exp(p[6])*exp(p[8]*(b.rand + p[2]*Ti) + beta.x%*%t(surv.cov)))
    
    surv.comp = ((haz.func2)^(cc.data$y ==2)) * ((haz.func3)^(cc.data$y == 3)) * exp(-surv.func)
    ## Evaluate integral at k-th quadrature points and summing up
    int.like = traj.comp * surv.comp * quad.weights[k]
    quad.sum = quad.sum + int.like
  }
  logl.mat = log(quad.sum) * wt
} # end of function



# R code for the estimate of the covariance matrix 
####=============================####
#Caculate the score function


weight.cov <- function(est, cc.data, m){
  
  f1 <- weight.score(est, cc.data, m)
  score <- matrix(0, length(f1), length(est))
  for(i in 1:length(est)){
    est.prime <- est
    est.prime[i] <- est.prime[i]+(1e-04*est[i])
    f2 <- weight.score(est.prime, cc.data, m)
    score[, i] <- (f2-f1)/(1e-04*est[i]) 
  }
 res <- t(score) %*% score
  return(res)
}# end of function

 