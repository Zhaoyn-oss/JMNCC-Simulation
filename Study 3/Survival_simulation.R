##########survival time generation function##########################
simulate_surv_time <- function(sample_times, obs_matrix, X2_vec, lambda0_vec, 
                               time_cut, beta, alpha) {
  # defensive checks
  if(length(lambda0_vec) != (length(time_cut) - 1)) stop("lambda0_vec length must be length(time_cut)-1")
  if(!is.numeric(sample_times)) sample_times <- as.numeric(sample_times)
  # ensure sorted
  ord <- order(sample_times)
  sample_times <- sample_times[ord]
  if(!is.null(dim(obs_matrix))) obs_matrix <- as.matrix(obs_matrix)[ord, , drop = FALSE]
  # X2_vec: if single value, replicate; if vector ensure order
  if(length(X2_vec) == 1) X2_vec <- rep(as.numeric(X2_vec), length(sample_times)) else X2_vec <- as.numeric(X2_vec)[ord]
  
  # draw target cumulative hazard
  U <- runif(1)
  H_target <- -log(U)
  cum_hazard <- 0
  tcur <- time_cut[1] 
  for(i in seq_along(lambda0_vec)){
    t_start <- time_cut[i]
    t_end <- time_cut[i+1]
    delta_t <- t_end - t_start
    # choose most recent observed longitudinal vector at or before t_start
    idxs <- which(sample_times <= t_start)
    if(length(idxs) == 0) idx <- 1 else idx <- max(idxs)
    # get obs vector (numeric). If only one feature, ensure it's numeric
    if(is.null(dim(obs_matrix)))  obs_val <- as.numeric(obs_matrix[idx]) else obs_val <- as.numeric(obs_matrix[idx, ])
    # X2 value to use (most recent)
    X2.i <- as.numeric(X2_vec[idx])
    # compute subject-specific hazard on this intervals 
    linpred <- sum(beta * obs_val, na.rm = TRUE) + alpha * X2.i
    lambda_i <- lambda0_vec[i] * exp(linpred)
    # if lambda_i is NA or zero, treat carefully
    if(is.na(lambda_i)) lambda_i <- 0
    if(lambda_i < .Machine$double.eps) {
      H_increment <- 0
    } else {
      H_increment <- lambda_i * delta_t
    }
    # if delta_t is infinite (last interval), we can always solve dt = (H_target - cum_hazard)/lambda_i
    if(is.infinite(delta_t)) {
      if(lambda_i <= 0) {
        # never reach target, return a large time
        return(Inf)
      } else {
        if(cum_hazard >= H_target) return(tcur)  # already reached
        dt <- (H_target - cum_hazard) / lambda_i
        return(t_start + dt)
      }
    }
    # check if event happens in this interval
    if(cum_hazard + H_increment >= H_target && lambda_i > 0) {
      dt <- (H_target - cum_hazard) / lambda_i
      return(t_start + dt)
    } else {
      cum_hazard <- cum_hazard + H_increment
      tcur <- t_end
    }
  }
  # if not reached after all intervals (shouldn't happen with Inf last seg), return last cut
  return(Inf) 
}
  
###########generate survival data######################################
Data_synthetic <- function(par, metadata, biodata, nsub.stop){
  metadata <- as.data.frame(metadata) 
  biodata <- as.data.frame(biodata) 
  
  if(!("sample" %in% colnames(biodata))) {
    # try using rownames as sample id
    if(!is.null(rownames(biodata))) {
      biodata$sample <- rownames(biodata)
    } else stop("biodata must have a 'sample' column or rownames")
  }
  biodata <- biodata[ , c("sample", setdiff(colnames(biodata), "sample"))]
  biodata <- merge(biodata, metadata[, c("sample", "subject", "sample.time")], by = "sample", all.x = TRUE)
 
  # determine feature columns (exclude sample, subject, sample.time)
  feature.cols <- setdiff(colnames(biodata), c("sample", "subject", "sample.time"))
 
  # survival sub-model parameters
  beta <- list(par$beta1, par$beta2) 
  log.lambda <- par$log.lambda
  alpha <- par$alpha
  time_cut <- c(0, 0.2, 0.4, Inf) 
  #time_cut <- c(0, 0.1, 0.2, Inf)
  subjects <- unique(metadata$subject)
  n.subject <- length(subjects)
  sur.time <- matrix(NA, nrow = n.subject, ncol = 2)
  rownames(sur.time) <- subjects
   
  # loop subjects and two event types
  for(k in 1:2){
    lambda0_vec <- exp(log.lambda[[k]]) 
    plan(multisession, workers = 10)
    res.time <- future_lapply(seq_along(subjects), function(i){
      subj <- subjects[i]
      sb <- biodata[biodata$subject == subj, ]
      if(nrow(sb) == 0){
        sample_times <- c(0)
        obs_matrix <- matrix(0, nrow=1, ncol=length(beta[[k]]))
      }else{
        # order by sample.time
        ord <- order(as.numeric(sb$sample.time))
        sample_times <- as.numeric(sb$sample.time[ord])
        obs_matrix <- as.matrix(sb[ord, feature.cols, drop = FALSE])
      }
      X2_vec <- metadata$gender[metadata$subject == subj]
      if(length(X2_vec) == 0) X2_vec <- 0
      res <- simulate_surv_time(
        sample_times = sample_times,
        obs_matrix = obs_matrix,
        X2_vec = X2_vec,
        lambda0_vec = lambda0_vec,
        time_cut = time_cut,
        beta = beta[[k]],
        alpha = alpha) 
      return(res) 
    }, future.seed = TRUE) 
    sur.time[, k] <- unlist(res.time)
  }
  sur.data <- data.frame(subject = subjects,
                         gender = sapply(subjects, function(s) unique(metadata$gender[metadata$subject == s])[1]),
                         sur.time1 = sur.time[,1],
                         sur.time2 = sur.time[,2],
                         stringsAsFactors = FALSE)
   
  # Step 1: generate censoring time first
  sur.data$censor.time <- runif(n.subject, 0, max(pmin(sur.data$sur.time1, 
                                                       sur.data$sur.time2, na.rm = TRUE), na.rm = TRUE))
  # Step 2: preliminary observed time (without time.stop)
  sur.data$sur.time0 <- pmin(sur.data$sur.time1, sur.data$sur.time2, sur.data$censor.time, na.rm = TRUE)
  sur.data$event0 <- ifelse(!is.na(sur.data$sur.time1) & sur.data$sur.time0 == sur.data$sur.time1, 2,
                            ifelse(!is.na(sur.data$sur.time2) & sur.data$sur.time0 == sur.data$sur.time2, 3, 1))
  
  # Step 3: determine administrative censoring time.stop based on cases
  case_times <- sur.data$sur.time0[sur.data$event0 %in% c(2,3)]
  time.stop <- sort(case_times)[nsub.stop] 
  sur.data$time.stop <- time.stop
  
  # Step 4: final observed time and event
  sur.data$sur.time <- pmin(sur.data$sur.time1, 
                            sur.data$sur.time2, 
                            sur.data$censor.time, 
                            sur.data$time.stop, na.rm = TRUE)
  sur.data$event <- ifelse(!is.na(sur.data$sur.time1) & sur.data$sur.time == sur.data$sur.time1, 2,
                           ifelse(!is.na(sur.data$sur.time2) & sur.data$sur.time == sur.data$sur.time2, 3, 1))
  ##- choosing controls for each case (NCC)
  case.id <- sur.data$subject[sur.data$event %in% c(2,3)]
  ncase <- length(case.id)
  nc <- par$num.ncc
  if(ncase == 0) {
    slct.id <- matrix(NA, nrow = 0, ncol = nc+1)
  } else {
    slct.id <- array(NA, dim = c(ncase, nc+1))
    subject.id <- sur.data$subject
    for(i in 1:ncase) {
      this_case <- case.id[i]
      this_time <- sur.data$sur.time[sur.data$subject == this_case]
      this_gender <- sur.data$gender[sur.data$subject == this_case]
      candi <- subject.id[sur.data$sur.time > this_time & sur.data$gender == this_gender]
      if(length(candi) > 0) {
        nsel <- min(length(candi), nc)
        draws <- sample(candi, size = nsel)
        slct.id[i, 1:(nsel+1)] <- c(this_case, draws)
      } else {
        slct.id[i, 1] <- this_case
      }
    }
  } 
  study.id <- unique(na.omit(as.vector(t(slct.id))))
  cc.data <- sur.data[sur.data$subject %in% study.id, , drop = FALSE]
  cc.data$match_set <- NA
  if(nrow(slct.id) > 0){
    for(i in 1:nrow(slct.id)){
      cc.data$match_set[cc.data$subject %in% slct.id[i, ]] <- i
    }
  }
  unslct.data <- sur.data[!sur.data$subject %in% study.id,  ]
  cc.data$event_indicator <- as.numeric(cc.data$event %in% c(2,3))
  cc.data$start.time <- 0
  # weights: if you have multipleNCC::KMprob, keep; else set 1 for simplicity
  if(requireNamespace("multipleNCC", quietly = TRUE)) {
    cc.data$weights <- 1 / multipleNCC::KMprob(cc.data$sur.time, cc.data$event, m = nc,
                                               left.time = cc.data$start.time,
                                               match.var = cc.data$gender,
                                               match.int = c(0, 0))
  } else {
    cc.data$weights <- 1
  }
  
  re <- list(cc.data = cc.data, unslct.data = unslct.data, sur.data = sur.data)
  return(re) 
  
}
