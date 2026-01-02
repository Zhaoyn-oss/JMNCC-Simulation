piecewisePHGH.fit <- 
  function (obsdata, surdata, id, initial.values, control) {
    #####response vectors #####
    y <- as.vector(obsdata$y)  # 20000, existing NA 
    obs.id <- which(!is.na(y))
    ind.D <- surdata$ind.D     # 4000
    ## design matrices ###
    X <- obsdata$X
    Z <- obsdata$Z 
    WW <- surdata$split.W 
    ##WW <- as.data.frame(WW)
    weights <- surdata$weights
    delta <- surdata$delta
    Xtime <- surdata$Xtime
    Ztime <- surdata$Ztime
    Xs <- obsdata$Xs
    Zs <- obsdata$Zs 
    
    X <- dropAttr(X); Z <- dropAttr(Z); Xtime <- dropAttr(Xtime);Ztime <- dropAttr(Ztime);
    Xtime <- dropAttr(Xtime);Ztime <- dropAttr(Ztime)
    
    ## sample size settings##
    ncx <- ncol(X)
    ncz <- ncol(Z)
    ni <- as.vector(tapply(id, id, length))
    n <- length(ni)   # the size of subjects
    nRisks <- surdata$nRisks 
    CompRisk <- nRisks>1
    Q <- obsdata$Q    # the number of piecewise-constant
    # crossproducts and others 
    ZtZ <- lapply(split(seq_along(y), id),function(idx){
      obs_idx <- idx[!is.na(y[idx])]
      if(length(obs_idx)==0){
        Zi <- matrix(0, ncz, ncz)
      }else{
        Zi <- matrix(Z[obs_idx, ], ncol=ncz)
        Zi <- crossprod(Zi)
      }
      return(Zi)  
    }) 
    names(ZtZ) <- NULL
    ZtZ <- matrix(unlist(ZtZ), n, ncz * ncz, TRUE)  # nsubject x 4  
    sub.id <- lapply(split(seq_along(y), id),function(idx){
      obs_idx <- idx[!is.na(y[idx])]
      if(length(obs_idx)==0) sub.id <- unique(id[idx])
    })
    sub.id <- unlist(sub.id)
    ### Gauss-Hermite quadrature rule components### 
    GH <- statmod::gauss.quad(control$GHk, kind = "hermite")   
    b <- as.matrix(expand.grid(rep(list(GH$nodes), ncz)))   
    k <- nrow(b)
    wGH <- as.matrix(expand.grid(rep(list(GH$weights), ncz)))    
    wGH <- 2^(ncz/2) * apply(wGH, 1, prod) * exp(rowSums(b * b))
    b <- sqrt(2) * t(control$inv.chol.VC %*% t(b))   
    wGH <- wGH * control$det.inv.chol.VC   
    dimnames(b) <- NULL  
    b2 <- if (ncz == 1) b * b else t(apply(b, 1, function (x) x %o% x))
    Ztb <- Z %*% t(b)   
    Ztime.b <- Ztime %*% t(b)   
    Zsb <- Zs %*% t(b)   
    ###Gauss-Kronrod rule### 
    nk <- control$GKk
    id.GK <- obsdata$id.GK    
    P <- as.vector(obsdata$P)  
    st <- obsdata$st 
    ind.K <- rep(unlist(lapply(ind.D, seq_len)), each = nk)
    wk <- unlist(lapply(ind.D, function (n) rep(obsdata$wk, n)))
    wkP <- wk * rep(P, each = nk)
    ###########
    # initial values
    betas <- as.vector(initial.values$betas) # longitudinal sub-model
    sigma <- initial.values$sigma     # SD for error
    gammas <- if (!is.null(WW)) initial.values$gammas else NULL  
    alpha <- as.vector(initial.values$alpha) # survival sub-model 
    xi <- initial.values$xi
    D <- initial.values$D
    diag.D <- !is.matrix(D)
    if (!diag.D) dimnames(D) <- NULL else names(D) <- NULL  
    if(!CompRisk) log.xi <- log(xi) else log.xi <- lapply(xi, log)
    # fix environments for functions
    environment(LogLik.piecewiseGH) <- environment(Score.piecewiseGH) <- environment(Score.mat.piecewiseGH) <- environment()
    old <- options(warn = (-1))
    on.exit(options(old)) 
    list.thetas <- list(betas = betas, log.sigma = log(sigma), gammas = gammas, 
                        alpha = alpha, log.xi = log.xi, 
                        D = if (diag.D) log(D) else chol.transf(D)) 
    list.thetas <- list.thetas[!sapply(list.thetas, is.null)]
    thetas <- unlist(as.relistable(list.thetas))  # initial values
    #grad <- grad(LogLik.piecewiseGH, unlist(thetas))
    #Score <- Score.piecewiseGH(unlist(thetas)) # score
    #Score.mat <- Score.mat.piecewiseGH(unlist(thetas))
    lgLik <- -LogLik.piecewiseGH(thetas)
    ###############quasi-Newton iterations###################
    if (is.null(control$parscale)){
      parscale <- c(rep(0.01, length(betas)), rep(0.001, length(sigma)), rep(0.01, length(unlist(gammas))+length(alpha)), 
                        rep(0.01, length(unlist(xi))), rep(0.001, ifelse(diag.D, 1, length(chol.transf(D)))))
    }else if(length(control$parscale)==1){
      parscale <- rep(control$parscale, length(thetas))
    }else{
      parscale <- control$parscale
    }
    if (control$verbose)  cat("\n\nquasi-Newton iterations start.\n\n")
    
    if(control$gr.function){
      out <- optim(thetas, LogLik.piecewiseGH, Score.piecewiseGH, method = "BFGS",
                   control = list(maxit = control$iter.qN, parscale = parscale, 
                                  trace = 10 * control$verbose))
    }else{
      out <- optim(thetas, LogLik.piecewiseGH, method = "BFGS",
                   control = list(maxit = control$iter.qN, parscale = parscale, 
                                  trace = 10 * control$verbose))
    }
    thetas <- relist(out$par, skeleton = list.thetas)
    betas <- thetas$betas
    sigma <- exp(thetas$log.sigma)
    gammas <- thetas$gammas 
    xi <- thetas$log.xi
    alpha <- thetas$alpha 
    D <- thetas$D
    D <- if (diag.D) exp(D) else chol.transf(D)
    conv <- out$convergence
    #grad <- grad(LogLik.piecewiseGH, unlist(thetas))
    Score <- Score.piecewiseGH(unlist(thetas)) # score
    Score.mat <- Score.mat.piecewiseGH(unlist(thetas)) 
    #Hessian <- out$hessian  # calculate Hessian matrix 
    Hessian <- fd.vec(out$par, Score.piecewiseGH, eps = control$eps.Hes)
    names(betas) <- names(initial.values$betas)
    if (!diag.D) dimnames(D) <- dimnames(initial.values$D) else names(D) <- names(initial.values$D)
    gammas <- unlist(gammas)
    #if (!is.null(WW)) names(gammas) <- colnames(surdata$split.W)
    names(gammas) <- if(!CompRisk) colnames(surdata$split.W) else{unlist(lapply(1:length(surdata$split.W), function(i) paste0(colnames(surdata$split.W[[i]]), "(", i, ")")))}
     
    xi <- unlist(xi)
    names(xi) <- if (!CompRisk) paste("xi", 1:Q, sep = "") else { 
      paste("xi", sapply(Q, seq_len), "(", rep(1:nRisks, each=Q), ")", sep = "")
    }
    
    nm.alph <- colnames(surdata$WintF.vl)
    nm.alph <- if (!is.null(nm.alph)) {
      if (nm.alph[1] == "(Intercept)")
        c("", nm.alph[-1])
      else
        nm.alph
    } else {
      "alpha"
    }
    
    gg <- nm.alph
    names(alpha) <- nm.alph  
    
    nams <- c(paste("Y.", c(names(betas), "sigma"), sep = ""), 
              paste("T.", c(names(gammas), gg, names(xi)), sep = ""),
              paste("B.", paste("D", seq(1, ncz * (ncz + 1) / 2), sep = ""), sep = ""))
    dimnames(Hessian) <- list(nams, nams)
    colnames(Score.mat) <- nams
    
    coefficients <- list(gammas = betas, sigma = sigma, alphas = gammas, betas = alpha, xi = xi) 
    
    res <- list(coefficients =coefficients,D = as.matrix(D), Score=Score, 
                Hessian = Hessian, Score.mat=Score.mat, logLik = lgLik, 
                convergence = conv)
    return(res)
  }

LogLik.piecewiseGH <- 
  function (thetas) {
    thetas <- relist(thetas, skeleton = list.thetas)
    betas <- thetas$betas
    sigma <- exp(thetas$log.sigma)
    gammas <- thetas$gammas
    alpha <- thetas$alpha 
    xi <- if(!CompRisk) exp(thetas$log.xi) else lapply(thetas$log.xi, exp) 
    D <- thetas$D
    D <- if (diag.D) exp(D) else chol.transf(D)
    
    eta.yx <- drop(X %*% betas)
    Y <- drop(Xtime %*% betas) + Ztime.b
    Ys <- drop(Xs %*% betas) + Zsb
    
    eta.tw <- lapply(seq_len(nRisks), function(k) if (!is.null(WW[[k]])) drop(WW[[k]] %*% gammas[[k]]) else 0) 
    exp.eta.tw <- lapply(eta.tw, exp)
    eta.s <- lapply(seq_len(nRisks), function(k) alpha[k] * Ys)
    exp.eta.s <- lapply(eta.s, exp)
    log.hazard <- lapply(seq_len(nRisks), function(k) (delta == k) * (log(xi[[k]][ind.D]) + eta.tw[[k]] + alpha[k] * Y) )
    xi.wkP.s <- lapply(seq_len(nRisks), function(k) xi[[k]][ind.K] * wkP * exp.eta.s[[k]]) 
    log.survival <- lapply(seq_len(nRisks), function(k) -exp.eta.tw[[k]]*rowsum(xi.wkP.s[[k]], id.GK, reorder = FALSE)) 
    log.p.tb <- Reduce(`+`, log.hazard)+Reduce(`+`, log.survival)
    
    ## longitudinal part (only for subjects with obsdata)
    mu.y <- eta.yx + Ztb
    logNorm <- dnorm(y, mu.y, sigma, TRUE)
    logNorm[is.na(logNorm)] <- 0 
    full.log.p.yb <- rowsum(logNorm, id, reorder = FALSE); dimnames(full.log.p.yb) <- NULL
    
    rr <- dmvnorm(b, rep(0, ncz), as.matrix(D), TRUE)
    log.p.b <- rep(rr, each = n)
    
    p.ytb <- exp(full.log.p.yb+log.p.tb+log.p.b); dimnames(p.ytb) <- NULL
    p.yt <- c(p.ytb %*% wGH)
    log.p.yt <- log(p.yt)*weights
    #res <- - sum(log.p.yt, na.rm = TRUE)
    res <- - sum(log.p.yt[is.finite(log.p.yt)], na.rm = TRUE) 
    return(res) 
  }

Score.piecewiseGH <- 
  function (thetas) {
    thetas <- relist(thetas, skeleton = list.thetas)
    betas <- thetas$betas
    sigma <- exp(thetas$log.sigma)
    gammas <- thetas$gammas
    alpha <- thetas$alpha 
    xi <- if(!CompRisk) exp(thetas$log.xi) else lapply(thetas$log.xi, exp) 
    D <- thetas$D
    D <- if (diag.D) exp(D) else chol.transf(D)
    
    eta.yx <- drop(X %*% betas)
    Y <- drop(Xtime %*% betas) + Ztime.b
    Ys <- drop(Xs %*% betas) + Zsb
    
    eta.tw <- lapply(seq_len(nRisks), function(k) if (!is.null(WW[[k]])) drop(WW[[k]] %*% gammas[[k]]) else 0) 
    exp.eta.tw <- lapply(eta.tw, exp)
    eta.t <- lapply(seq_len(nRisks), function(k) log(xi[[k]][ind.D]) + eta.tw[[k]] + alpha[k] * Y)  
    exp.eta.t <- lapply(eta.t, exp)
    eta.s <- lapply(seq_len(nRisks), function(k) alpha[k] * Ys)
    exp.eta.s <- lapply(eta.s, exp)
    log.hazard <- lapply(seq_len(nRisks), function(k) (delta == k) * eta.t[[k]] )
    xi.wkP.s <- lapply(seq_len(nRisks), function(k) xi[[k]][ind.K] * wkP * exp.eta.s[[k]]) 
    log.survival <- lapply(seq_len(nRisks), function(k) -exp.eta.tw[[k]]*rowsum(xi.wkP.s[[k]], id.GK, reorder = FALSE)) 
    log.p.tb <- Reduce(`+`, log.hazard)+Reduce(`+`, log.survival)
    
    mu.y <- eta.yx + Ztb 
    logNorm <- dnorm(y, mu.y, sigma, TRUE)
    logNorm[is.na(logNorm)] <- 0 
    full.log.p.yb <- rowsum(logNorm, id, reorder = FALSE)
    dimnames(full.log.p.yb) <- NULL
    
    rr <- dmvnorm(b, rep(0, ncz), as.matrix(D), TRUE)
    log.p.b <- rep(rr, each = n)
    
    p.ytb <- exp(full.log.p.yb + log.p.tb + log.p.b) 
    p.yt <- drop(p.ytb %*% wGH) 
    p.byt <- p.ytb / p.yt
    
    post.b <- p.byt %*% (b * wGH)  
    post.vb <- if (ncz == 1) {     
      drop(p.byt %*% (b2 * wGH)) - drop(post.b^2) 
    } else {
      (p.byt %*% (b2 * wGH)) - t(apply(post.b, 1, function(x) x %o% x))
    }
    Zb <- if (ncz == 1) post.b[id] else rowSums(Z * post.b[id, , drop = FALSE], na.rm = TRUE)  
    
    mu <- y - eta.yx
    # score function for parameters in longtudinal sub-model
    #sc1 <- - crossprod((weights[id]*X)[obs.id, ], (y - eta.yx - Zb)[obs.id]) / sigma^2
    sc1 <- -X*(mu-Zb)/sigma^2
    sc1[is.na(sc1)] <- 0
    sc1 <- rowsum(sc1, id, reorder = FALSE)*weights
    sc1 <- colSums(sc1, na.rm = TRUE)
    
    ki.survival <- ki.hazard <- 0
    for(k in 1:nRisks){ 
      ki.hazard <- ki.hazard+(alpha[k] * Xtime)*(delta==k) 
      ki.survival <- ki.survival+exp.eta.tw[[k]]* apply(Xs, 2, function(x) rowsum(xi.wkP.s[[k]]*alpha[k]*x, id.GK, reorder = FALSE) ) 
    } 
    kii <- apply(ki.survival, 2, function(x) c((p.byt * x) %*% wGH)) 
    sc2 <- -weights*(ki.hazard- kii)
    sc2 <- colSums(sc2, na.rm = TRUE)
    
    tr.tZZvarb <- rowSums(ZtZ*post.vb, na.rm = TRUE)
    weights.obs <- weights[id]
    weights.obs[-obs.id] <- 0
    scsigma1 <- rowsum(weights.obs, id, reorder = FALSE)
    resid <- (mu-Zb)^2; resid[is.na(resid)] <- 0
    resid.subject <- rowsum(resid, id, reorder = FALSE)
    resid.subject[sub.id] <- NA
    scsigma2 <- weights*(resid.subject+tr.tZZvarb)/sigma^2
    scsigma <- sum(scsigma1-scsigma2, na.rm=TRUE) 
    score.y <- c(sc1 + sc2, scsigma)# end
    
    scalpha <- lapply(seq_len(nRisks), function(k){
      ki <- (delta==k)*Y- exp.eta.tw[[k]]*rowsum(xi.wkP.s[[k]]* Ys, id.GK, reorder = FALSE)
      res <- -weights*((p.byt*ki)%*% wGH)
      return(res)
    }) 
    scalpha <- unlist(lapply(scalpha, sum, na.rm=TRUE))
    
    scxi <- lapply(seq_len(nRisks), function(k){ 
      scxi <- matrix(0, nrow=n, ncol=Q) 
      for(i in 1:Q){
        i1 <- ind.D == i
        i2 <- ind.K == i
        i3 <- ind.D >= i
        ki <- c((p.byt[i3, ] * (exp.eta.tw[[k]][i3] * rowsum((wkP*exp.eta.s[[k]])[i2, ], id.GK[i2], reorder = FALSE))) %*% wGH)
        kk <- numeric(n); kk[i3] <- ki 
        par1 <- numeric(n); par1[i1] <- (weights*(delta == k))[i1]
        scxi[, i] <- - xi[[k]][i] *(par1/xi[[k]][i]-weights*kk) 
      }
      return(scxi)
    })
    
    scxi <- lapply(scxi, function(x){
      res <- if(is.null(dim(x))) sum(x, na.rm = TRUE) else colSums(x, na.rm = TRUE)
      return(res)
    }) 
    
    scgammas <- lapply(seq_len(nRisks), function(k) {
      if (!is.null(WW[[k]])) -colSums(weights*WW[[k]]*((delta==k)-c((p.byt * (exp.eta.tw[[k]] * rowsum(xi.wkP.s[[k]], id.GK, reorder = FALSE))) %*% wGH)), na.rm = TRUE) else NULL
    })
    #scgammas <- Reduce("+", scgammas) 
    scgammas <- unlist(scgammas)
    
    score.t <- c(unlist(scgammas), scalpha, unlist(scxi))
    
    score.b <- if (diag.D) {
      svD <- 1 / D
      svD2 <- svD^2
      weights.post.vb <- as.matrix(post.vb)*weights
      cS.postVB <- colSums(as.matrix(weights.post.vb), na.rm = TRUE)
      dim(cS.postVB) <- c(ncz, ncz)
      weights.post.b2 <- as.matrix(post.b^2)*weights
      D * 0.5 * (sum(weights) * svD - diag(cS.postVB) * svD2 - colSums(weights.post.b2, na.rm = TRUE) * svD2)
    } else {
      svD <- solve(D)
      dD <- deriv.D(D)
      ndD <- length(dD)
      D1 <- sapply(dD, function (x) sum(svD * x))
      D2 <- t(sapply(dD, function (x) c(svD %*% x %*% svD)))
      weights.post.vb <- as.matrix(post.vb)*weights
      cS.postVB <- colSums(weights.post.vb, na.rm = TRUE)
      out <- numeric(ndD)
      for (i in seq_along(dD)) {
        D.mat <- D2[i, ]
        dim(D.mat) <- c(ncz, ncz)
        out[i] <- sum(D2[i, ] * cS.postVB, na.rm = TRUE) + sum(weights*(post.b %*% D.mat) * post.b, na.rm = TRUE)   
      }
      J <- jacobian2(attr(D, "L"), ncz)
      drop(0.5 * (sum(weights) * D1 - out) %*% J)
    }
    c(score.y, score.t, score.b)
  }

Score.mat.piecewiseGH <- 
  function (thetas) {
    thetas <- relist(thetas, skeleton = list.thetas)
    betas <- thetas$betas
    sigma <- exp(thetas$log.sigma)
    gammas <- thetas$gammas
    alpha <- thetas$alpha 
    xi <- if(!CompRisk) exp(thetas$log.xi) else lapply(thetas$log.xi, exp) 
    D <- thetas$D
    D <- if (diag.D) exp(D) else chol.transf(D)
    
    eta.yx <- drop(X %*% betas)
    Y <- drop(Xtime %*% betas) + Ztime.b
    Ys <- drop(Xs %*% betas) + Zsb
    
    eta.tw <- lapply(seq_len(nRisks), function(k) if (!is.null(WW[[k]])) drop(WW[[k]] %*% gammas[[k]]) else 0) 
    exp.eta.tw <- lapply(eta.tw, exp)
    eta.t <- lapply(seq_len(nRisks), function(k) log(xi[[k]][ind.D]) + eta.tw[[k]] + alpha[k] * Y)  
    exp.eta.t <- lapply(eta.t, exp)
    eta.s <- lapply(seq_len(nRisks), function(k) alpha[k] * Ys)
    exp.eta.s <- lapply(eta.s, exp)
    log.hazard <- lapply(seq_len(nRisks), function(k) (delta == k) * eta.t[[k]] )
    xi.wkP.s <- lapply(seq_len(nRisks), function(k) xi[[k]][ind.K] * wkP * exp.eta.s[[k]]) 
    log.survival <- lapply(seq_len(nRisks), function(k) -exp.eta.tw[[k]]*rowsum(xi.wkP.s[[k]], id.GK, reorder = FALSE)) 
    log.p.tb <- Reduce(`+`, log.hazard)+Reduce(`+`, log.survival)
    
    mu.y <- eta.yx + Ztb
    logNorm <- dnorm(y, mu.y, sigma, TRUE)
    logNorm[is.na(logNorm)] <- 0 
    full.log.p.yb <- rowsum(logNorm, id, reorder = FALSE); dimnames(full.log.p.yb) <- NULL
    
    rr <- dmvnorm(b, rep(0, ncz), as.matrix(D), TRUE)
    log.p.b <- rep(rr, each = n)
    
    p.ytb <- exp(full.log.p.yb + log.p.tb + log.p.b) 
    p.yt <- drop(p.ytb %*% wGH) 
    p.byt <- p.ytb / p.yt
    
    post.b <- p.byt %*% (b * wGH)  
    post.vb <- if (ncz == 1) {     
      drop(p.byt %*% (b2 * wGH)) - drop(post.b^2) 
    } else {
      (p.byt %*% (b2 * wGH)) - t(apply(post.b, 1, function(x) x %o% x))
    }
    Zb <- if (ncz == 1) post.b[id] else rowSums(Z * post.b[id, , drop = FALSE], na.rm = TRUE)  #20000
    
    mu <- y - eta.yx 
    sc1 <- -X*(mu-Zb)/sigma^2
    sc1[is.na(sc1)] <- 0
    sc1 <- rowsum(sc1, id, reorder = FALSE)*weights
    sc1 <- apply(sc1, 2, function(x) replace(x, is.na(x), 0))
    
    ki.survival <- ki.hazard <- 0
    for(k in 1:nRisks){ 
      ki.hazard <- ki.hazard+(alpha[k] * Xtime)*(delta==k) 
      ki.survival <- ki.survival+exp.eta.tw[[k]] * apply(Xs, 2, function(x) rowsum(xi.wkP.s[[k]]*alpha[k]*x, id.GK, reorder = FALSE) ) 
    } 
    kii <- apply(ki.survival, 2, function(x) c((p.byt * x) %*% wGH)) 
    sc2 <- -weights*(ki.hazard- kii)
    
    tr.tZZvarb <- rowSums(ZtZ*post.vb, na.rm = TRUE)
    weights.obs <- weights[id]
    weights.obs[-obs.id] <- 0
    scsigma1 <- rowsum(weights.obs, id, reorder = FALSE)
    resid <- (mu-Zb)^2; resid[is.na(resid)] <- 0
    resid.subject <- rowsum(resid, id, reorder = FALSE)
    resid.subject[sub.id] <- NA
    scsigma2 <- weights*(resid.subject+tr.tZZvarb)/sigma^2
    scsigma <- scsigma1-scsigma2 
    scsigma[is.na(scsigma)] <- 0
    score.y <- cbind(sc1 + sc2, scsigma)
    
    #tr.tZZvarb <- weights*rowSums(ZtZ*post.vb, na.rm = TRUE)
    #scsigma1 <- rowsum(weights[id], id, reorder = FALSE)
    #scsigma2 <- (weights*rowsum((mu - Zb)^2, id, reorder = FALSE)+tr.tZZvarb)/sigma^2
    #scsigma <- scsigma1-scsigma2
    #scsigma[is.na(scsigma)] <- 0
    #score.y <- cbind(sc1 + sc2, scsigma)
    
    scalpha <- lapply(seq_len(nRisks), function(k){
      ki <- (delta==k)*Y- exp.eta.tw[[k]]*rowsum(xi.wkP.s[[k]]* Ys, id.GK, reorder = FALSE)
      res <- -weights*((p.byt*ki)%*% wGH)
      return(res)
    }) 
    scalpha <- do.call(cbind, scalpha)
    
    scxi <- lapply(seq_len(nRisks), function(k){ 
      scxi <- matrix(0, nrow=n, ncol=Q) 
      for(i in 1:Q){
        i1 <- ind.D == i
        i2 <- ind.K == i
        i3 <- ind.D >= i
        ki <- c((p.byt[i3, ] * (exp.eta.tw[[k]][i3] * rowsum((wkP*exp.eta.s[[k]])[i2, ], id.GK[i2], reorder = FALSE))) %*% wGH)
        kk <- numeric(n); kk[i3] <- ki 
        par1 <- numeric(n); par1[i1] <- (weights*(delta == k))[i1]
        scxi[, i] <- - xi[[k]][i] *(par1/xi[[k]][i]-weights*kk) 
      }
      return(scxi)
    })
    
    scxi <- do.call(cbind, scxi)
    
    scgammas <- lapply(seq_len(nRisks), function(k) {
      if (!is.null(WW[[k]])){ 
        res <- -weights*WW[[k]]*((delta==k)-c((p.byt * (exp.eta.tw[[k]] * rowsum(xi.wkP.s[[k]], id.GK, reorder = FALSE))) %*% wGH)) 
        return(res)
      } else NULL
    }) 
    
    scgammas <- do.call(cbind, scgammas)
    #scgammas <- Reduce("+", scgammas)
    
    score.t <- cbind(scgammas, scalpha, scxi)
    
    if (diag.D) {
      svD <- 1 / D
      svD2 <- svD^2
      weights.post.vb <- as.matrix(post.vb)*weights 
      weights.post.b2 <- as.matrix(post.b^2)*weights
      score.b <- D * 0.5 * (weights * svD - weights.post.vb * svD2 - weights.post.b2 * svD2)
    } else {
      svD <- solve(D)
      dD <- deriv.D(D)
      ndD <- length(dD)
      D1 <- sapply(dD, function (x) sum(svD * x))
      D2 <- t(sapply(dD, function (x) c(svD %*% x %*% svD)))
      weights.post.vb <- as.matrix(post.vb)*weights
      weights.post.b2 <- as.matrix(post.b^2) * weights
      out <- matrix(0, nrow=n ,ncol = ndD) 
      for (i in seq_along(dD)) {
        D.mat <- D2[i, ]
        dim(D.mat) <- c(ncz, ncz)
        out[, i] <- rowSums(t(D2[i, ] * t(weights.post.vb)), na.rm = TRUE) + 
          rowSums(weights*(post.b %*% D.mat) * post.b , na.rm = TRUE)  
      }
      J <- jacobian2(attr(D, "L"), ncz)
      score.b <- drop(0.5 * (weights * t(replicate(n, D1)) - out) %*% J) 
    }
    
    res <- cbind(score.y, score.t, score.b) 
    return(res)
  }



gaussKronrod <- function (k = 15) {
  sk <- c(-0.949107912342758524526189684047851, -0.741531185599394439863864773280788, -0.405845151377397166906606412076961, 0,
          0.405845151377397166906606412076961, 0.741531185599394439863864773280788, 0.949107912342758524526189684047851, -0.991455371120812639206854697526329,
          -0.864864423359769072789712788640926, -0.586087235467691130294144838258730, -0.207784955007898467600689403773245, 0.207784955007898467600689403773245,
          0.586087235467691130294144838258730, 0.864864423359769072789712788640926, 0.991455371120812639206854697526329)
  wk15 <- c(0.063092092629978553290700663189204, 0.140653259715525918745189590510238, 0.190350578064785409913256402421014,
            0.209482141084727828012999174891714, 0.190350578064785409913256402421014, 0.140653259715525918745189590510238, 0.063092092629978553290700663189204,
            0.022935322010529224963732008058970, 0.104790010322250183839876322541518, 0.169004726639267902826583426598550, 0.204432940075298892414161999234649,
            0.204432940075298892414161999234649, 0.169004726639267902826583426598550, 0.104790010322250183839876322541518, 0.022935322010529224963732008058970)
  wk7 <- c(0.129484966168869693270611432679082, 0.279705391489276667901467771423780, 0.381830050505118944950369775488975, 
           0.417959183673469387755102040816327, 0.381830050505118944950369775488975, 0.279705391489276667901467771423780, 0.129484966168869693270611432679082)
  if (k == 7) 
    list(sk = sk[1:7], wk = wk7)
  else
    list(sk = sk, wk = wk15)
}


initial.surv <-
  function (Time, d, W, WintF.vl, id, times, long = NULL, extra = NULL, LongFormat) {
    old <- options(warn = (-1))
    on.exit(options(old))
    if (!is.null(long)) {
      long.id <- tapply(long, id, tail, 1)
      longD.id <- NULL
    }
    idT <- extra$ii
    WW <- if (!LongFormat) {
      cbind(W, long.id, longD.id)
    } else {
      cbind(W, long.id[idT], longD.id[idT])
    }
    if (!LongFormat) {
      DD <- data.frame(id = id, Time = Time[id], d = d[id], times = times)
      if (!is.null(long)) {
        DD$long <- long * WintF.vl[id, , drop = FALSE]
        k <- ncol(DD$long)
      }
      dW <- as.data.frame(W[id, , drop = FALSE], row.names = row.names(DD))
      if (ncol(dW)) {
        names(dW) <- paste("W", seq_along(dW), sep = "")
        DD <- cbind(DD, dW)
      }
    } else {
      DD <- data.frame(Time = Time, d = d)
      if (!is.null(long)) {
        DD$long <- as.vector(long.id[idT]) * WintF.vl
        k <- ncol(DD$long)
      }
      dW <- as.data.frame(W, row.names = row.names(DD))
      if (ncol(dW)) {
        names(dW) <- paste("W", seq_along(dW), sep = "")
        DD <- cbind(DD, dW)
      }
      DD$strata <- extra$strata
    }
    if (!LongFormat) {
      DD$start <- DD$times
      DD$stop <- unlist(lapply(split(DD[c("id", "start", "Time")], DD$id), 
                               function (d) c(d$start[-1], d$Time[1])))
      DD$event <- ave(DD$d, DD$id, FUN = function(x) {
        if (length(x) == 1) {
          x
        } else {
          x[seq(length(x) - 1)] <- 0
          x
        }
      })
    }
    baseCovs <- if (ncol(dW)) {
      paste("+", paste(names(dW), collapse = " + "))
    } else 
      NULL
    form <- if (!LongFormat) {
      paste("Surv(start, stop, event) ~", "long", baseCovs) 
    } else {
      paste("Surv(Time, d) ~", "long", baseCovs)
    }
    if (!is.null(DD$strata))
      form <- paste(form, "+ strata(strata)")
    
    form <- as.formula(form)
    cph <- coxph(form, data = DD)
    coefs <- cph$coefficients
    out <- list(alpha = coefs[1:k], gammas = coefs[-(1:k)])
    dat <- data.frame(Time = Time, d = d)
    cph. <- coxph(Surv(Time, d) ~ WW, data = dat, x = TRUE)
    init.fit <- piecewiseExp.ph(cph., knots = extra$control$knots)
    coefs <- init.fit$coefficients
    out$xi <- exp(coefs[grep("xi", names(coefs))])
    
    out
  }

dropAttr <-
  function (mat) {
    d <- dim(mat)
    mat <- as.vector(mat)
    dim(mat) <- d
    mat
  }


chol.transf <-
  function (x) {
    if (any(is.na(x) | !is.finite(x)))
      stop("NA or infinite values in 'x'.\n")
    if (is.matrix(x)) {
      k <- nrow(x)
      U <- chol(x)
      U[cbind(1:k, 1:k)] <- log(U[cbind(1:k, 1:k)])
      U[upper.tri(U, TRUE)]
    } else {
      nx <- length(x)
      k <- round((- 1 + sqrt(1 + 8 * nx)) / 2)
      mat <- matrix(0, k, k)
      mat[upper.tri(mat, TRUE)] <- x
      mat[cbind(1:k, 1:k)] <- exp(mat[cbind(1:k, 1:k)])
      res <- crossprod(mat)
      attr(res, "L") <- t(mat)[lower.tri(mat, TRUE)]
      res
    }
  }


deriv.D <-
  function (D) {
    ncz <- nrow(D)
    ind <- which(lower.tri(D, TRUE), arr.ind = TRUE)
    dimnames(ind) <- NULL
    nind <- nrow(ind)
    svD <- solve(D)
    lapply(1:nind, function (x, ind) {
      mat <- matrix(0, ncz, ncz)
      ii <- ind[x, , drop = FALSE]
      mat[ii[1], ii[2]] <- mat[ii[2], ii[1]] <- 1
      mat
    },  ind = ind[, 2:1])
  }


jacobian2 <-
  function (L, ncz) {
    ind <- which(lower.tri(matrix(0, ncz, ncz), TRUE), arr.ind = TRUE)
    dimnames(ind) <- NULL
    nind <- nrow(ind)
    id <- 1:nind
    rind <- which(ind[, 1] == ind[, 2])
    lind <- vector("list", length(rind))
    for (i in seq_along(rind)) {
      tt <- matrix(0, ncz - i + 1, ncz - i + 1)
      tt[lower.tri(tt, TRUE)] <- seq(rind[i], nind)
      tt <- tt + t(tt)
      diag(tt) <- diag(tt) / 2
      lind[[i]] <- tt
    }
    out <- matrix(0, nind, nind)
    for (g in 1:ncz) {
      gind <- id[g == ind[, 2]]
      vals <- L[gind]
      for (j in gind) {
        k <- which(j == gind)
        out[cbind(lind[[g]][k, ], j)] <- if (j %in% rind) vals[1] * vals else vals
      }
    }
    out[rind, ] <- 2 * out[rind, ]
    col.ind <- matrix(0, ncz, ncz)
    col.ind[lower.tri(col.ind, TRUE)] <- seq(1, length(L))
    col.ind <- t(col.ind)
    out[, col.ind[upper.tri(col.ind, TRUE)]]
  }

safe.solve <- function(M, eps = 1e-6) {
  if (rcond(M) < 1e-10) {
    M <- M + diag(eps, nrow(M))
  }
  solve(M)
}

ensure.posdef <- function(M, eps = 1e-6) {
  if (rcond(M) < 1e-10) {
    M <- M + diag(eps, nrow(M))
  }
  M
}

get.obsObject <- function(object, obsdata){
  cl <- match.call()
  if (!inherits(object, "lmerMod"))
    stop("\n'obsObject' must inherit from class lmerMod.")
  if (length(getME(object, "flist")) > 1)
    stop("\nnested random-effects are not allowed in lme().")  
  object@call$data <- obsdata
  
  return(object)
}


fd.vec <-
  function (x, f, ..., eps = 1e-05) {
    n <- length(x)
    res <- matrix(0, n, n)
    ex <- pmax(abs(x), 1)
    f0 <- f(x, ...)
    for (i in 1:n) {
      x1 <- x
      x1[i] <- x[i] + eps * ex[i]
      diff.f <- c(f(x1, ...) - f0)
      diff.x <- x1[i] - x[i]
      res[, i] <- diff.f / diff.x
    }
    0.5 * (res + t(res))
  } 
