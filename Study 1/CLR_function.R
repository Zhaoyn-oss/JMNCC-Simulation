
# Conditional logistic regression

CLR <- function(data){
   
  full.data <- data$full.data
  
  if("match_set" %in% colnames(data$cc.data)){
    cc.data <- data$cc.data
  }else{
    ##- Choosing control for each case -##
    ##-------------------------------------------##
    res <- data.frame(full.data[,c("id", "gender", "t.1", "t.2", "y", "t2")])
    res$min_t <- pmin(res$t.1, res$t.2)
    res$max_t <- pmax(res$t.1, res$t.2)
    
    case <- res$id[res$y %in% c(2, 3)]
    ncase <- length(case)
    slct.id <- array(0,dim=c(ncase,nc+1))
    
    for(i in 1:ncase) {
      candi <- res$id[res$min_t>res$t2[res$id==case[i]] & res$gender==res$gender[res$id==case[i]]]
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
    study.id <- study.id[study.id>0]
    # get rid of duplicates
    study.id <- na.omit(study.id[!duplicated(study.id)])
    cc.data = full.data[full.data$id %in% study.id,]
    cc.data[cc.data[, "y"]==0, "y"]=1
    cc.data$match_set <- NA
    for(i in 1:nrow(slct.id)){
      cc.data$match_set[which(cc.data$id %in% slct.id[i, ])] <- i
    }
    
  }
  
  measure <- paste0("X", 1:5)
  res.full <- cbind(full.data[, c("id", "y", "gender")], rowMeans(full.data[, measure], na.rm = TRUE))
  res.cc <- cbind(cc.data[, c("id", "y", "gender", "match_set")], rowMeans(cc.data[, measure], na.rm = TRUE))
  colnames(res.full)[4] <- colnames(res.cc)[5] <- "measure"
   
  res1.cc <- res.cc[res.cc$y %in% c(1, 2), ]
  res1.cc$y <- replace(res1.cc$y, which(res1.cc$y==1), 0); res1.cc$y <- replace(res1.cc$y, which(res1.cc$y==2), 1)
  Fit.clm.cc1 <- clogit(y ~ measure+strata(match_set), data = res1.cc)
  
  res2.cc <- res.cc[res.cc$y %in% c(1, 3), ]
  res2.cc$y <- replace(res2.cc$y, which(res2.cc$y==1), 0); res2.cc$y <- replace(res2.cc$y, which(res2.cc$y==3), 1)
  Fit.clm.cc2 <- clogit(y ~ measure+strata(match_set), data = res2.cc)
   
  res <- list(Fit1=Fit.clm.cc1, Fit2=Fit.clm.cc2)
  return(res)
}

