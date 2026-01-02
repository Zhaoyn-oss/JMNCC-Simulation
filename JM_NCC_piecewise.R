# JM NCC method 
JM.NCC <- function(obsObject, survObject, timeVar = "sample.time", weightsVar="weights", deltaVar="delta",
                   CompRisk=TRUE, interFact = list(value = ~ CR, data = sur.data.long), control = list()){
  #####################################
  cl <- match.call()
  if (!inherits(obsObject, "lmerMod"))
    stop("\n'obsObject' must inherit from class lmerMod.")
  if (length(getME(obsObject, "flist")) > 1)
    stop("\nnested random-effects are not allowed in lme().")       
  if (!inherits(survObject, "coxph") && !inherits(survObject, "survreg"))
    stop("\n'survObject' must inherit from class coxph or class survreg.")
  if (!is.matrix(survObject$x))
    stop("\nuse argument 'x = TRUE' in ", 
         if (inherits(survObject, "coxph")) "'coxph()'." else "'survreg()'.")
  if (length(timeVar) != 1 || !is.character(timeVar))
    stop("\n'timeVar' must be a character string.") 
  if (length(weightsVar) != 1 || !is.character(weightsVar))
    stop("\n'weightsVar' must be a character string.") 
  if (!weightsVar %in% names(interFact$data))
    stop("\n'weightsVar' does not correspond to one of the columns in the 'interFact:data'.")
  if (length(deltaVar) != 1 || !is.character(deltaVar))
    stop("\n'deltaVar' must be a character string.")
  if (!deltaVar %in% names(interFact$data))
    stop("\n'deltaVar' does not correspond to one of the columns in the 'interFact:data'.")
  
  ##################survival process############################
  formT <- formula(survObject)
  if (inherits(survObject, "coxph")) {
    W <- survObject$x                    # design matrix in survival sub-model
    keepW <- suppressWarnings(!is.na(survObject$coefficients))
    W <- W[, keepW, drop = FALSE]
    if (CompRisk) {
      nRisks <- length(unique(survObject$strata))  
    } else {
      nRisks <- 1
    }
    surv <- survObject$y
    if (attr(surv, "type") == "right") {
      LongFormat <- FALSE
      Time <- survObject$y[, 1]             # survival time for each subject in all strata
      d <- survObject$y[, 2]                # event indicator: 1 experience any type competing risk, 0 control
    } else if (attr(surv, "type") == "counting") {
      LongFormat <- TRUE
      if (is.null(survObject$model))
        stop("\nplease refit the Cox model including in the ", 
             "call to coxph() the argument 'model = TRUE'.")
      Time <- survObject$y[, 2]
      d <- survObject$y[, 3]
    }
    idT <- if (!is.null(survObject$model$`(cluster)`)) {
      as.vector(unclass(survObject$model$`(cluster)`))
    } else {
      if (!CompRisk) seq_along(Time)
      else rep(seq_len(length(Time)/nRisks), each = nRisks)
    }
    idT <- match(idT, unique(idT))  # 
  } else {
    W <- survObject$x[, -1, drop = FALSE]    # baseline covariates associated with competing event in survival sub-model 
    Time <- exp(survObject$y[, 1])
    d <- survObject$y[, 2]
    idT <- seq_along(Time)
    LongFormat <- FALSE
    nRisks <- 1
  }
  
  nT <- length(unique(idT))                       # the number of subjects in survival sub-model
  if (LongFormat && is.null(survObject$model$`(cluster)`))
    stop("\nuse argument 'model = TRUE' and cluster() in coxph().")
  if (!length(W)) W <- NULL
  if (sum(d) < 5) warning("\nmore than 5 events are required.")
  WintF.vl <- as.matrix(rep(1, length(Time))) # design matrix for competing event (strata)
  if (!is.null(interFact)) {
    if (!is.null(interFact$value)){
      WintF.vl <- if (is.null(survObject$model)) {
        model.matrix(interFact$value, data = interFact$data)
      } else {
        model.matrix(interFact$value, data = survObject$model)
      }  
    } 
  } 
  
  weights <- interFact$data[[weightsVar]] # weights
  weights <- weights[!duplicated(idT)]  # weights for each subjects in survival data
  weights <- as.numeric(weights)
  delta <- interFact$data[[deltaVar]] 
  delta <- delta[!duplicated(idT)]
  delta <- as.numeric(delta)
  ##########longitudinal sub-model############## 
  data <- eval(getCall(obsObject)$data, envir = environment(obsObject))
  #data <- model.frame(obsObject)
  #data <- data[complete.cases(data), ] # all data in longitudinal sub-model
  groupVar <- names(getME(obsObject, "flist"))[[1]]
  group.factor <- factor(data[[groupVar]])                  # subject id
  id <- match(group.factor, unique(group.factor)) 
  nY <- length(unique(id))  # the number of subject in longitudinal sub-model 
  
  # fixed effect part
  TermsX <- terms(obsObject)
  formYx <- lme4::nobars(formula(obsObject)) # fixed coefficient formula
  formYz <- as.formula(paste0("~", deparse(lme4::findbars(formula(obsObject))[[1]][[2]]))) 
  mfX <- model.frame(TermsX, data=data, na.action=na.pass) # design matrix for longitudinal sub-model
  X <- model.matrix(formYx, mfX, na.action=na.pass) 
  mfZ <- model.frame(terms(formYz), data = data, na.action=na.pass)
  TermsZ <- attr(mfZ, "terms")
  Z <- model.matrix(formYz, mfZ)
  y.long <- model.response(mfX, "numeric")
   
  # random effect part for each subject
  b_list <- ranef(obsObject)  # random effects 
  b <- do.call(rbind, lapply(names(b_list), function(grp) b_list[[grp]]))
  fitted.subject.lel <- rownames(b)
  subject.unique <- group.factor[!duplicated(group.factor)]
  match_index <- match(subject.unique, fitted.subject.lel)
  b <- b[match_index, , drop = FALSE]
  b <- data.matrix(b)
  dimnames(b) <- NULL
  long <- c(X %*% fixef(obsObject)) + rowSums(Z * b[id, ]) # longitudinal sub-model: t*beta+Z*b
   
  if (!timeVar %in% names(data))
    stop("\n'timeVar' does not correspond to one of the columns in the model.frame of 'obsObject'.")
  
  # longitudinal sub-model
  obsdata <- list(y=y.long, X=X, Z=Z)
  strt <- if (is.null(survObject$strata)) gl(1, length(Time)) else survObject$strata
  split.W <- if(!CompRisk) W else lapply(split(seq_len(nrow(W)), strt), function(idx) W[idx, , drop = FALSE])
  
  # survival sub-model
  surdata <- list(split.W=split.W, weights=weights, delta=delta, nRisks=nRisks, WintF.vl=WintF.vl)
   
  # control values
  con <- list(iter.qN = 350, iter.EM=300, optimizer = "optim", gr.function=TRUE, tol1 = 1e-03, tol2 = 1e-04, 
              tol3 = if (!CompRisk) sqrt(.Machine$double.eps) else 1e-09, numeriDeriv = "fd", eps.Hes = 1e-06, 
              parscale = NULL, knots = NULL, ObsTimes.knots = TRUE,
              Q = 3, GHk = if (ncol(Z) < 3 && nrow(Z) < 2000) 15 else 9, 
              GKk = 7, verbose = FALSE)
  con[(namc <- names(control))] <- control
  
  ######### initial values#####################
  VC_list <- VarCorr(obsObject)
  VC1 <- VC_list[[1]]
  sd <- attr(VC1, "stddev")        
  cor <- attr(VC1, "correlation")
  VC <- diag(sd, nrow = length(sd), ncol = length(sd)) %*% cor %*% diag(sd, nrow = length(sd), ncol = length(sd)) 
  
  con$inv.chol.VC <- solve(chol(solve(VC))) 
  con$det.inv.chol.VC <- det(con$inv.chol.VC)
  con$ranef <- b
  if (all(VC[upper.tri(VC)] == 0))
    VC <- diag(VC)
 
  wk <- gaussKronrod(con$GKk)$wk
  sk <- gaussKronrod(con$GKk)$sk
  nk <- con$GKk 
  
  # for each risk
  data.id <- data[!duplicated(id), ]
  event.time <- Time[!duplicated(idT)] 
  data.id[[timeVar]] <- pmax(event.time, 0)
  mfX.id <- model.frame(TermsX, data = data.id, na.action=na.pass)
  mfZ.id <- model.frame(TermsZ, data = data.id, na.action=na.pass)
  Xtime <- model.matrix(formYx, mfX.id)
  Ztime <- model.matrix(formYz, mfZ.id) 
  surdata <- c(surdata, list(Xtime=Xtime, Ztime=Ztime))
  #################piecewise-constant###############
  ###generate split of time scale qs: 0=v0<v1<v2<..<vQ###
  if (is.null(con$knots) || !is.numeric(con$knots)) {
    Q <- con$Q
    qs <- if (con$ObsTimes.knots) {
      unique(quantile(unique(event.time), seq(0, 1, len = Q + 1), names = FALSE)[-c(1, Q + 1)])
    } else {
      unique(quantile(unique(Time[d == 1]), seq(0, 1, len = Q - 1), names = FALSE))                
    }
    qs <- qs + 1e-06
    if (max(qs) > max(event.time)) qs[which.max(qs)] <- max(event.time) - 1e-06
    con$knots <- qs
    qs <- c(0, qs, max(event.time))  # 
    Q <- length(qs) - 1
  } else {
    qs <- c(0, sort(con$knots) + 1e-06, max(event.time))
    Q <- length(qs) - 1
  }
  ind <- findInterval(event.time, qs, rightmost.closed = TRUE) # the belongs interval for each survival time
  Tiq <- outer(event.time, qs, pmin)
  Lo <- Tiq[, 1:Q]
  Up <- Tiq[, 2:(Q+1)]
  P <- (Up - Lo) / 2 
  P[P < con$tol3] <- as.numeric(NA)
  P1 <- (Up + Lo) / 2
  
  st <- matrix(0, nrow(P), nk*Q) # All the integral point positions of each individual
  skQ <- rep(sk, Q)
  for (i in seq_along(event.time)) {
    st[i, ] <- rep(P[i, ], each = nk) * skQ + rep(P1[i, ], each = nk)
  }
  
  id.GK <- rep(seq_along(event.time), rowSums(!is.na(st)))
  P <- c(t(P))
  data.id2 <- data.id[rep(seq_along(event.time), each = nk*Q), ]
  data.id2[[timeVar]] <- pmax(c(t(st)), 0) 
  data.id2 <- data.id2[!is.na(data.id2[[timeVar]]), ]
  surdata <- c(surdata, list(ind.D = ind))
  mfX <- model.frame(TermsX, data = data.id2, na.action=na.pass)
  mfZ <- model.frame(TermsZ, data = data.id2, na.action=na.pass)
  Xs <- model.matrix(formYx, mfX)
  Zs <- model.matrix(formYz, mfZ) 
   
  obsdata <- c(obsdata, list(P = P[!is.na(P)], st = st[!is.na(st)], wk = wk, id.GK = id.GK, Q = Q, Xs = Xs, Zs = Zs))
   
  init.surv <- initial.surv(Time=Time, d=d, W=W, WintF.vl=WintF.vl, id=id, 
                            times = data[[timeVar]], long = long, 
                            extra = list(ii = idT, strata = survObject$strata, control=con),
                            LongFormat = CompRisk | length(Time) > nT) 
  initial.values <- c(list(betas = fixef(obsObject), sigma = sigma(obsObject), D = VC), init.surv)
  initial.values$alpha <- c(initial.values$alpha[1], initial.values$alpha[2:nRisks]+initial.values$alpha[1])
  initial.values$xi <- replicate(nRisks, initial.values$xi, simplify = FALSE)
  initial.values$gammas <- replicate(nRisks, initial.values$gammas, simplify = FALSE) 
  #######################remove objects#####################
  rmObjs <- c("X","Z","P", "st","wk", "id.GK","Q","Xs","Zs", "y.long", "mfX", "mfZ", "data.id2",
              "split.W","weights","delta","nRisks", "WintF.vl", "Xtime" , "Ztime")
  rm(list = rmObjs); gc()
  
  # joint model fit
  out <- piecewisePHGH.fit(obsdata=obsdata, surdata = surdata, id=id, 
                           initial.values=initial.values, control=con)
  # check for problems with the Hessian at convergence
  H <- out$Hessian
  if (any(is.na(H) | !is.finite(H))) {
    warning("infinite or missing values in Hessian at convergence.\n")
  } else {
    eig <- eigen(H, symmetric = TRUE) 
    if (!all(eig$values >= 0)){
      warning("Hessian matrix at convergence is not positive definite.\n")
      vals <- pmax(eig$values, 1e-06)
      #out$Hessian <- eig$vectors %*% diag(vals) %*% t(eig$vectors)
    } 
  } 
  out$coefficients <- out$coefficients[!sapply(out$coefficients, is.null)]
  #out$obsdata <- obsdata
  #out$surdata <- surdata
  #out$times <- data[[timeVar]]
  #out$data <- data
  #out$data.id <- data.id 
  #out$termsYx <- TermsX
  #out$termsYz <- TermsZ 
  #out$termsT <- survObject$terms
  #out$formYx <- formYx
  #out$formYz <- formYz
  #out$formT <- formT
  #out$timeVar <- timeVar
  #out$control <- con 
  #out$interFact <- interFact
  #out$CompRisk <- CompRisk
  #out$LongFormat <- LongFormat
  #out$assignY <- attr(model.matrix(obsObject), "assign")
  #out$assignT <- survObject$assign
  #out$call <- cl
  class(out) <- "JM.NCC"
  out 
}
