# Get estimated sd, statistic, and p-value 
summary.JM.NCC <- function(object){
  if(class(object)!="JM.NCC") 
    stop("'Object' should be 'JM.NCC' class.")
  
  thetas <- object$coefficients 
  betas <- thetas$betas
  log.sigma <- log(thetas$sigma)
  gammas <- thetas$gammas
  alphas <- thetas$alpha 
  log.xi <- thetas$xi 
  D <- object$D
  dim.D <- length(D)
  log.D <- if(dim.D==1) log(as.numeric(D)) else attr(object$D, "L") 
   
  coeff <- c(gammas, log.sigma, alphas, betas, log.xi, log.D)
  num.par <- length(coeff) 
  out <- try(solve(object$Hessian), silent = TRUE)
  vmat <- if (!inherits(out, "try-error")){
    structure(out, dimnames = dimnames(object$Hessian))
  }else{
    structure(ginv(object$Hessian), dimnames = dimnames(object$Hessian))
  } 
  H.inverse <- (vmat + t(vmat)) / 2 
  #H.inverse <- solve(object$Hessian)
  sd.hessian <- sqrt(diag(H.inverse))
  Score.mat <- object$Score.mat  
  Score.mat[is.na(Score.mat)] <- 0
  S <- crossprod(Score.mat)    
  Cov.sand <- H.inverse %*% S %*% H.inverse 
  Cov.sand <- (Cov.sand +t(Cov.sand))/2
  n <- nrow(Score.mat)
  p <- ncol(Score.mat)
  sd.sand <- sqrt(diag(Cov.sand))*sqrt(n/(n-p))
  
  Zval.hessian <- abs(coeff/sd.hessian)
  Zval.sand <- abs(coeff/sd.sand)
  
  pval.hessian <- 2*(1-pnorm(Zval.hessian))
  pval.sand <- 2*(1-pnorm(Zval.sand))
   
  res <- list(Est=coeff, Se.hessian=sd.hessian, Zval.hessian=Zval.hessian, Pval.hessian=pval.hessian, 
              Se.sandwich=sd.sand, Zval.sandwich=Zval.sand, Pval.sandwich=pval.sand)
  return(res)
}


