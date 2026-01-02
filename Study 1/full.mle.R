#R function of the Full MLE for simulation studies
####==================================####
#### Full MLE method from Tseng & Liu (2009) ####
####==================================####
#################################################################
#### Using simplest scenario #########################################
 #
#################################################################
#- Likelihood function for optim -#
#-----------------------------------------#
 
require(statmod)
full.mle = function(p, unslct.data, cc.data, m){
  quad.weights = gauss.quad.prob(m,dist='normal',sigma=exp(p[1]))$weights
  quad.nodes = gauss.quad.prob(m,dist='normal',sigma=exp(p[1]))$nodes
  long.meas = cc.data[,c("X1", "X2", "X3", "X4", "X5")]
  time.long = c(0, 0.1, 0.2, 0.3, 0.4)
  surv.cov1 = cc.data$gender
  surv.cov2 = unslct.data$gender
  #event1 = as.numeric(cc.data$y %in% c(2, 3))
  #event2 = as.numeric(unslct.data$y %in% c(2, 3))
  Ti.1 = cc.data$t2
  Ti.2 = unslct.data$t2
  quad.sum1 = 0
  quad.sum2 = 0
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
    surv.func1 = (exp(p[5])/(p[7]*p[2]))*exp(p[7]*b.rand + beta.x%*%t(surv.cov1))*
                         (exp(p[7]*p[2]*Ti.1) - 1)+
                  (exp(p[6])/(p[8]*p[2]))*exp(p[8]*b.rand + beta.x%*%t(surv.cov1))*
                         (exp(p[8]*p[2]*Ti.1) - 1)
    haz.func1.2 = (exp(p[5])*exp(p[7]*(b.rand + p[2]*Ti.1) + beta.x%*%t(surv.cov1))) 
    haz.func1.3 = (exp(p[6])*exp(p[8]*(b.rand + p[2]*Ti.1) + beta.x%*%t(surv.cov1)))
    surv.comp1 = ((haz.func1.2)^(cc.data$y == 2))*((haz.func1.3)^(cc.data$y == 3)) * exp(-surv.func1)
    ## Evaluate integral at k-th quadrature points and summing up
    int.like1 = traj.comp * surv.comp1 * quad.weights[k]
    quad.sum1 = quad.sum1 + int.like1
    ## Survival component for unselected individuals
    surv.func2 = (exp(p[5])/(p[7]*p[2]))*exp(p[7]*b.rand + beta.x%*%t(surv.cov2))*
                         (exp(p[7]*p[2]*Ti.2) - 1)+
                       (exp(p[6])/(p[8]*p[2]))*exp(p[8]*b.rand + beta.x%*%t(surv.cov2))*
                         (exp(p[8]*p[2]*Ti.2) - 1)
    haz.func2.2 = (exp(p[5])*exp(p[7]*(b.rand + p[2]*Ti.2) + beta.x%*%t(surv.cov2)))
    haz.func2.3 = (exp(p[6])*exp(p[8]*(b.rand + p[2]*Ti.2) + beta.x%*%t(surv.cov2)))
    surv.comp2 = ((haz.func2.2)^(unslct.data$y == 2))*((haz.func2.3)^(unslct.data$y == 3)) *exp(-surv.func2)
    ## Evaluate integral at k-th quadrature points and summing up
    int.like2 = surv.comp2 * quad.weights[k]
    quad.sum2 = quad.sum2 + int.like2
  }
  quad.sum1 = log(quad.sum1)
  quad.sum2 = log(quad.sum2)
  logl.mat = c(quad.sum1, quad.sum2)
  -sum(logl.mat)
} # end of function
