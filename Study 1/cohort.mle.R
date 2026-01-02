#R function of the MLE on full cohort data
####=============####
#### Full cohort MLE ####
####=============####
########################################################################
#### On full cohort data ####################################################
 
########################################################################
#- Likelihood function for optim -#
 
require(statmod)
cohort.mle = function(p, full.data, m){
quad.weights = gauss.quad.prob(m,dist='normal',sigma=exp(p[1]))$weights
quad.nodes = gauss.quad.prob(m,dist='normal',sigma=exp(p[1]))$nodes
long.meas = full.data[,c("X1", "X2", "X3", "X4", "X5")]
time.long = c(0, 0.1, 0.2, 0.3, 0.4)
surv.cov = full.data$gender
#event = as.numeric(full.data$y %in% c(2, 3))
Ti = full.data$t2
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
#beta.x = t(as.matrix(c(p[4])))
beta.x = p[4]
# surv.func = ifelse(full.data$id<4001, (exp(p[5])/(p[7]*p[2]))*exp(p[7]*b.rand + beta.x%*%t(surv.cov))*
#   (exp(p[7]*p[2]*Ti) - 1), (exp(p[6])/(p[7]*p[2]))*exp(p[7]*b.rand + beta.x%*%t(surv.cov))*
#     (exp(p[7]*p[2]*Ti) - 1))
surv.func = ((exp(p[5])/(p[7]*p[2]))*exp(p[7]*b.rand + beta.x*surv.cov)*
                     (exp(p[7]*p[2]*Ti) - 1))+
            ((exp(p[6])/(p[8]*p[2]))*exp(p[8]*b.rand + beta.x*surv.cov)*
                     (exp(p[8]*p[2]*Ti) - 1))

# haz.func = ifelse(full.data$id<4001, (exp(p[5])*exp(p[7]*(b.rand + p[2]*Ti) + beta.x%*%t(surv.cov))), 
#                   (exp(p[6])*exp(p[7]*(b.rand + p[2]*Ti) + beta.x%*%t(surv.cov))))
haz.func2 = (exp(p[5])*exp(p[7]*(b.rand + p[2]*Ti) + beta.x*surv.cov))
haz.func3 = (exp(p[6])*exp(p[8]*(b.rand + p[2]*Ti) + beta.x*surv.cov))

surv.comp = ((haz.func2)^(full.data$y==2))*((haz.func3)^(full.data$y==3)) * exp(-surv.func)
## Evaluate integral at k-th quadrature points and summing up
int.like = traj.comp * surv.comp * quad.weights[k]
quad.sum = quad.sum + int.like
}
logl.mat = log(quad.sum)
-sum(logl.mat)
} # end of function
