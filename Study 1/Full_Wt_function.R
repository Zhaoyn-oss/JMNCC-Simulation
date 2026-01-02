# Estimate for Oracle, Full NCC, and weighted NCC
full_wt <- function(data, tru, p.ini, m=20){
   
  full.data <- data$full.data
  cc.data <- data$cc.data
  unslct.data <- data$unslct.data
  z <- qnorm(0.025, lower.tail = F)
  
  # full cohort
  out.c <- optim(par=p.ini, fn=cohort.mle, full.data=full.data, m=20, hessian=T, method="BFGS")
  cohort.est <- out.c$p
  cohort.se <- (diag(solve(out.c$hess))^0.5) 
  cohort.bias <- cohort.est-tru
  cohort.pval <- 1-pchisq((cohort.est /cohort.se)^2, 1) 
  cohort.mse <- (cohort.est-tru)^2
  cohort.cp <-  ifelse((cohort.est-z*cohort.se) <= tru & tru <= (cohort.est+z*cohort.se), 1, 0)
  full.cohort <- cbind(cohort.est, cohort.se, cohort.pval, cohort.bias, cohort.mse, cohort.cp)
  
  # Full MLE function
  out.f <- optim(par=cohort.est, fn=full.mle, unslct.data=unslct.data, cc.data=cc.data, m=20, hessian=T,method="BFGS")
  full.est <- out.f$p
  full.bias <- full.est-tru
  full.se <- (diag(solve(out.f$hess))^0.5)
  full.pval <- 1-pchisq((full.est/full.se)^2, 1) 
  full.mse <- (full.est-tru)^2
  full.cp <-  ifelse((full.est-z*full.se) <= tru & tru <= (full.est+z*full.se), 1, 0)
  full.mle <- cbind(full.est, full.se, full.pval, full.bias, full.mse, full.cp)
  
  # Weighted MLE function
  out.w <- optim(par=full.est, fn=weight.mle, cc.data=cc.data, m=20, hessian=T, method="BFGS")
  wt.est <- out.w$p
  wt.bias <- wt.est-tru
  wt.mse <- (wt.est-tru)^2
  
  # covariance matrix based on the general sandwich method
  wt.var1 <- solve(out.w$hess) %*% weight.cov(wt.est, cc.data=cc.data, m=20) %*% t(solve(out.w$hess)) 
  wt.se1 <- sqrt(diag(wt.var1))
  # covariance matrix based on the paper of Master
  wt.var2 <- solve(out.w$hess)+solve(out.w$hess) %*% unweight.cov(wt.est, cc.data=cc.data, m=20) %*% t(solve(out.w$hess)) 
  wt.se2 <- sqrt(diag(wt.var2))
  # covariance matrix based on the Fisher's information matrix
  wt.se3 <- (diag(solve(out.w$hess))^0.5) 
 
  wt.pval1 <- 1-pchisq((wt.est/wt.se1)^2, 1)
  wt.cp1 <-  ifelse((wt.est-z*wt.se1) <= tru & tru <= (wt.est+z*wt.se1), 1, 0)
 
  wt.pval2 <- 1-pchisq((wt.est/wt.se2)^2, 1) 
  wt.cp2 <- ifelse((wt.est-z*wt.se2) <= tru & tru <= (wt.est+z*wt.se2), 1, 0)
  
  wt.pval3 <- 1-pchisq((wt.est/wt.se3)^2, 1) 
  wt.cp3 <-  ifelse((wt.est-z*wt.se3) <= tru & tru <= (wt.est+z*wt.se3), 1, 0)
  
  wt.mle <- cbind(wt.est, wt.bias, wt.mse, wt.se1, wt.pval1, wt.cp1, wt.se2, wt.pval2, wt.cp2, wt.se3, wt.pval3, wt.cp3)
    
  re <- list(full.cohort=full.cohort, full.mle=full.mle, wt.mle=wt.mle)
  return(re)
}